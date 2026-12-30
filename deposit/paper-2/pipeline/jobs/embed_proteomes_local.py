#!/usr/bin/env python3
"""Stage 06, run on your own machine — ESM-C embeddings for the 64 bacterial proteomes.

This is the same computation as jobs/embed_proteomes.py, with the Hugging Face Jobs
plumbing removed: it reads nothing from the Hub except the model weights and writes its
output to a local folder. The vectors it produces are byte-for-byte the input stages 07
and 08 expect, so nothing downstream knows or cares where it ran.

    python embed_proteomes_local.py --assemblies assemblies.json --out embeddings

Options
    --device cuda|cpu|auto   default auto
    --only GCF_000011065.1   embed just these assemblies (repeatable); use this to get
                             the three reference genomes first, which is all the
                             protein-level benchmark needs, before committing a night
                             to the other 61
    --max-tokens 16384       lower it if the GPU runs out of memory

It is resumable. An assembly whose .npz is already in --out is skipped, so you can stop
it with Ctrl-C and start it again; nothing is recomputed.

What it does, and why each choice matters downstream:
  * One vector per protein = the mean of ESM-C's last hidden state over real residue
    positions, with BOS and EOS excluded. Not CLS pooling: ESM-C's BOS token is not
    trained as a sequence summary.
  * Proteins longer than 2046 residues are TRUNCATED, not dropped (the model's position
    limit is 2048, two of which are the special tokens). The count of truncated proteins
    goes into DONE so the manuscript can state it.
  * Identical amino-acid sequences are embedded once and reused. Exact, not an
    approximation, and it saves real time here: several panel strains share a genome.
  * float16 on disk, float32 in the encoder.

Expect roughly 1-3 hours on a GPU and most of a day on CPU. It prints a running estimate
after the first assembly, so you will know within a few minutes which you are in for.
"""
import argparse, gzip, hashlib, json, os, subprocess, sys, time

import numpy as np
import torch
from transformers import AutoModel, AutoTokenizer

MODEL = "biohub/ESMC-300M"
MAX_LEN = 2046

ap = argparse.ArgumentParser()
ap.add_argument("--assemblies", default="assemblies.json")
ap.add_argument("--out", default="embeddings")
ap.add_argument("--cache", default="proteomes")
ap.add_argument("--device", default="auto", choices=["auto", "cuda", "cpu"])
ap.add_argument("--only", action="append", default=[])
ap.add_argument("--max-tokens", type=int, default=16384)
ap.add_argument("--model", default=MODEL)
ap.add_argument("--limit", type=int, default=0,
                help="smoke test only: embed just the first N proteins of each "
                     "assembly. A run with --limit writes PARTIAL instead of DONE, so a "
                     "truncated set can never be mistaken for a finished one.")
a = ap.parse_args()

dev = a.device
if dev == "auto":
    dev = "cuda" if torch.cuda.is_available() else "cpu"
print(f"device: {dev}   torch {torch.__version__}")
if dev == "cpu":
    print("NOTE: no GPU in use. This will take many hours. It is resumable, so you can "
          "stop it and restart it, and --only lets you do the three reference genomes "
          "first.")

os.makedirs(a.out, exist_ok=True)
os.makedirs(a.cache, exist_ok=True)

with open(a.assemblies) as fh:
    recs = json.load(fh)
if a.only:
    recs = {k: v for k, v in recs.items() if k in set(a.only)}
    missing = sorted(set(a.only) - set(recs))
    if missing:
        sys.exit(f"FAIL: --only names assemblies that are not in {a.assemblies}: {missing}")
print(f"assemblies to embed: {len(recs)}")

# NOT trust_remote_code=True. On biohub/ESMC-* that flag does not give a transformers
# model at all: config.json's auto_map points at modeling_esmc_remote.py, whose
# from_pretrained hands off to the `esm` package and returns an esm.models.esmc.EsmcModel.
# That object has no .config (so model.config.hidden_size raises) and its forward takes
# sequence_tokens, returning ESMCOutput.embeddings rather than last_hidden_state — none of
# which is the interface the pooling below is written against. Transformers has shipped its
# own ESMC port since 5.x; it reads the very same model.safetensors from this repo and
# gives EsmcModel with .config.hidden_size == 960 and a BaseModelOutput carrying
# last_hidden_state. Verified on this machine: a 22-residue sequence tokenises to 24
# tokens, BOS id 0 first and EOS last, which is what the mask below assumes.
tok = AutoTokenizer.from_pretrained(a.model)
model = AutoModel.from_pretrained(a.model).to(dev).eval()
hidden = model.config.hidden_size
print(f"model: {a.model}  hidden size {hidden}")


def read_fasta(acc, ftp):
    base = ftp.rstrip("/").split("/")[-1]
    url = f"{ftp.rstrip('/')}/{base}_protein.faa.gz"
    dst = os.path.join(a.cache, f"{acc}_protein.faa.gz")
    if not (os.path.exists(dst) and os.path.getsize(dst) > 1000):
        try:
            r = subprocess.run(["curl", "-sS", "--max-time", "600", "-o", dst,
                                "-w", "%{http_code}", url],
                               capture_output=True, text=True)
            code = (r.stdout or "").strip()[-3:]
        except FileNotFoundError:                       # no curl, e.g. a bare Windows box
            import urllib.request
            with urllib.request.urlopen(url, timeout=600) as src, open(dst, "wb") as out:
                out.write(src.read())
            code = "200"
        if code != "200" or not os.path.exists(dst) or os.path.getsize(dst) < 1000:
            raise SystemExit(f"FAIL: {acc} proteome download returned {code}")
    out, ident, buf = [], None, []
    with gzip.open(dst, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if ident is not None:
                    out.append((ident, "".join(buf)))
                ident, buf = line[1:].split(None, 1)[0], []
            else:
                buf.append(line.strip())
    if ident is not None:
        out.append((ident, "".join(buf)))
    return out


@torch.no_grad()
def embed(seqs):
    order = sorted(range(len(seqs)), key=lambda i: len(seqs[i]))
    out = np.zeros((len(seqs), hidden), dtype=np.float32)
    i = 0
    # Progress reporting only -- touches no value this function returns. Without it a
    # single genome is one silent multi-hour block on a CPU box, with no way to see the
    # rate or tell a slow run from a hung one.
    _t, _done, _res, _last = time.time(), 0, 0, 0.0
    while i < len(order):
        j, longest = i, len(seqs[order[i]]) + 2
        while j < len(order):
            cand = max(longest, len(seqs[order[j]]) + 2)
            if (j - i + 1) * cand > a.max_tokens and j > i:
                break
            longest, j = cand, j + 1
        idx = order[i:j]
        enc = tok([seqs[k] for k in idx], return_tensors="pt", padding=True,
                  truncation=True, max_length=MAX_LEN + 2)
        enc = {k: v.to(dev) for k, v in enc.items()}
        h = model(**enc).last_hidden_state.float()
        m = enc["attention_mask"].clone()
        m[:, 0] = 0
        lens = enc["attention_mask"].sum(1) - 1
        m[torch.arange(m.shape[0], device=dev), lens] = 0
        m = m.unsqueeze(-1).float()
        pooled = (h * m).sum(1) / m.sum(1).clamp(min=1)
        out[idx] = pooled.cpu().numpy()
        i = j
        _done += len(idx)
        _res += sum(len(seqs[k]) for k in idx)
        el = time.time() - _t
        if el - _last > 60 or _done == len(order):
            rate = _done / el if el else 0.0
            eta = (len(order) - _done) / rate / 60 if rate else 0.0
            print(f"    {_done}/{len(order)} unique seqs  {rate:.2f} prot/s  "
                  f"{_res/el:,.0f} res/s  ~{eta:.0f} min left in this genome", flush=True)
            _last = el
    return out


cache, per_assembly = {}, {}
totals = {"proteins": 0, "truncated": 0, "unique_sequences": 0}
t0 = time.time()
todo = sorted(recs.items())

for n, (acc, ftp) in enumerate(todo, 1):
    dst = os.path.join(a.out, f"{acc}.npz")
    if os.path.exists(dst) and os.path.getsize(dst) > 1000:
        with np.load(dst) as z:
            per_assembly[acc] = int(z["ids"].shape[0])
        totals["proteins"] += per_assembly[acc]
        print(f"[{n}/{len(todo)}] {acc}: already done ({per_assembly[acc]} proteins)")
        continue

    prots = read_fasta(acc, ftp)
    if a.limit:
        prots = prots[:a.limit]
    ids = [p[0] for p in prots]
    seqs = [p[1] for p in prots]
    totals["truncated"] += sum(1 for s in seqs if len(s) > MAX_LEN)
    seqs = [s[:MAX_LEN] for s in seqs]

    keys = [hashlib.sha1(s.encode()).hexdigest() for s in seqs]
    new = sorted({k: s for k, s in zip(keys, seqs) if k not in cache}.items())
    if new:
        for (k, _), v in zip(new, embed([s for _, s in new])):
            cache[k] = v

    emb = np.stack([cache[k] for k in keys]).astype(np.float16)
    assert emb.shape == (len(ids), hidden), (emb.shape, len(ids), hidden)
    np.savez_compressed(dst, ids=np.array(ids), emb=emb)

    per_assembly[acc] = len(ids)
    totals["proteins"] += len(ids)
    el = time.time() - t0
    print(f"[{n}/{len(todo)}] {acc}: {len(ids)} proteins, {el/60:.1f} min elapsed, "
          f"about {el/n*(len(todo)-n)/60:.0f} min left", flush=True)

totals["unique_sequences"] = len(cache)
done = {"stage": "06_embeddings", "where": "local machine", "model": a.model,
        "hidden_size": hidden, "device": dev,
        "pooling": "mean over residue positions, BOS and EOS excluded",
        "max_len_residues": MAX_LEN, "dtype": "float16",
        "n_assemblies": len(per_assembly), "per_assembly": per_assembly,
        "seconds": round(time.time() - t0, 1), **totals}
marker = "PARTIAL" if a.limit else "DONE"
done["limit_per_assembly"] = a.limit or None
with open(os.path.join(a.out, marker), "w") as fh:
    json.dump(done, fh, indent=1)
print(json.dumps({k: v for k, v in done.items() if k != "per_assembly"}, indent=1))
print(f"wrote {len(per_assembly)} .npz files and {marker} into {a.out}")
