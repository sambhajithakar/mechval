# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "torch==2.9.1",
#   "transformers==4.57.1",
#   "huggingface_hub>=0.35",
#   "numpy>=2.0",
# ]
# ///
"""Stage 06 of the Paper 2 build — ESM-C embeddings for every mapped proteome.

Runs on Hugging Face Jobs, on one GPU. It does NOT run in the project container:
huggingface.co is not on that container's network allowlist and 226,635 sequences
through a 300M-parameter encoder will not finish on a few shared CPU cores.

Inputs, all pulled by this script itself so the job is self-contained:
  - inputs/assemblies.json           assembly accession -> RefSeq ftp_path, derived by
                                     step 06 from STRAIN-ASSEMBLY-MAP.json (step 02)
  - <assembly>_protein.faa.gz        from ftp.ncbi.nlm.nih.gov, at the ftp_path the
                                     map records, so the sequences are the same bytes
                                     the local steps 03/04 counted and resolved against.

Output, written back to the same dataset repo:
  - embeddings/<assembly>.npz        ids (U, protein accession) + emb (float16, 960-d)
  - embeddings/DONE                  JSON: counts, model commit, truncation count

Declared choices, because each one changes a number downstream:
  * Model is ESM-C 300M (biohub/ESMC-300M, the HuggingFace-compatible release).
    Park et al. 2026 (doi:10.1093/bib/bbag578) used ESM-C, so the protein modality is
    comparable to theirs. It is NOT the same checkpoint release and is not claimed to be.
  * One vector per protein = mean of the last hidden state over real residue positions,
    special tokens excluded. No CLS pooling: ESM-C's BOS token is not trained as a
    sequence summary.
  * MAX_LEN = 2046 residues. config.json gives max_position_embeddings 2048, two of
    which are BOS and EOS. Longer proteins are TRUNCATED, not dropped, and the count of
    truncated proteins is written into DONE so the manuscript can state it.
  * Identical amino-acid sequences are embedded once and the vector is reused. This is
    exact, not an approximation, and it matters here: four B. fragilis panel strains
    resolve to one assembly, so duplicate sequences are common.
  * float16 storage. 226,635 x 960 float32 is 870 MB; the encoder itself runs in float32.
"""
import gzip, hashlib, io, json, os, subprocess, sys, time

import numpy as np
import torch
from huggingface_hub import HfApi, hf_hub_download
from transformers import AutoModel, AutoTokenizer

REPO = os.environ.get("P2_DATASET_REPO", "Sambhajithakar/microtox-xai-paper2")
MODEL = os.environ.get("P2_ESM_MODEL", "biohub/ESMC-300M")
MAX_LEN = 2046
MAX_TOKENS_PER_BATCH = int(os.environ.get("P2_MAX_TOKENS", "16384"))

api = HfApi()
dev = "cuda" if torch.cuda.is_available() else "cpu"
print(f"device={dev} torch={torch.__version__}", flush=True)
if dev != "cuda":
    sys.exit("FAIL: no GPU visible. This job is submitted to a GPU flavour on purpose; "
             "running it on CPU would take days and silently cost the same money.")

# --- inputs ------------------------------------------------------------------
map_path = hf_hub_download(REPO, "inputs/assemblies.json", repo_type="dataset")
with open(map_path) as fh:
    recs = json.load(fh)
print(f"assemblies to embed: {len(recs)}", flush=True)

# --- model -------------------------------------------------------------------
# NOT trust_remote_code=True. On biohub/ESMC-* that flag does not give a transformers
# model at all: config.json's auto_map points at modeling_esmc_remote.py, which hands off
# to the `esm` package and returns an esm.models.esmc.EsmcModel with no .config and a
# forward taking sequence_tokens, returning ESMCOutput.embeddings rather than
# last_hidden_state. Transformers' own ESMC port reads the same model.safetensors and
# gives .config.hidden_size == 960 and a BaseModelOutput. This cost a failed run on
# 17 Dec; the local script hit it first and the fix is the same here.
tok = AutoTokenizer.from_pretrained(MODEL)
model = AutoModel.from_pretrained(MODEL).to(dev).eval()
model_commit = api.model_info(MODEL).sha
hidden = model.config.hidden_size
print(f"model={MODEL} commit={model_commit} hidden={hidden}", flush=True)


def read_fasta(acc, ftp):
    base = ftp.rstrip("/").split("/")[-1]
    url = f"{ftp.rstrip('/')}/{base}_protein.faa.gz"
    dst = f"/tmp/{acc}_protein.faa.gz"
    if not (os.path.exists(dst) and os.path.getsize(dst) > 1000):
        r = subprocess.run(["curl", "-sS", "--max-time", "300", "-o", dst,
                            "-w", "%{http_code}", url], capture_output=True, text=True)
        if (r.stdout or "").strip()[-3:] != "200":
            raise SystemExit(f"FAIL: {acc} proteome download returned {r.stdout!r}")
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
    """seqs: list of plain sequences. Returns float32 array (len(seqs), hidden)."""
    order = sorted(range(len(seqs)), key=lambda i: len(seqs[i]))
    out = np.zeros((len(seqs), hidden), dtype=np.float32)
    i = 0
    while i < len(order):
        j, longest = i, len(seqs[order[i]]) + 2
        while j < len(order):
            cand = max(longest, len(seqs[order[j]]) + 2)
            if (j - i + 1) * cand > MAX_TOKENS_PER_BATCH and j > i:
                break
            longest, j = cand, j + 1
        idx = order[i:j]
        enc = tok([seqs[k] for k in idx], return_tensors="pt", padding=True,
                  truncation=True, max_length=MAX_LEN + 2)
        enc = {k: v.to(dev) for k, v in enc.items()}
        h = model(**enc).last_hidden_state.float()
        m = enc["attention_mask"].clone()
        m[:, 0] = 0                                   # BOS
        lens = enc["attention_mask"].sum(1) - 1
        m[torch.arange(m.shape[0], device=dev), lens] = 0   # EOS
        m = m.unsqueeze(-1).float()
        pooled = (h * m).sum(1) / m.sum(1).clamp(min=1)
        out[idx] = pooled.cpu().numpy()
        i = j
    return out


cache = {}            # sha1(sequence) -> vector, shared across assemblies
totals = {"proteins": 0, "truncated": 0, "unique_sequences": 0}
per_assembly = {}
t0 = time.time()

for n, (acc, ftp) in enumerate(sorted(recs.items()), 1):
    prots = read_fasta(acc, ftp)
    ids = [p[0] for p in prots]
    seqs = [p[1] for p in prots]
    totals["truncated"] += sum(1 for s in seqs if len(s) > MAX_LEN)
    seqs = [s[:MAX_LEN] for s in seqs]

    keys = [hashlib.sha1(s.encode()).hexdigest() for s in seqs]
    todo = sorted({k: s for k, s in zip(keys, seqs) if k not in cache}.items())
    if todo:
        vecs = embed([s for _, s in todo])
        for (k, _), v in zip(todo, vecs):
            cache[k] = v

    emb = np.stack([cache[k] for k in keys]).astype(np.float16)
    assert emb.shape == (len(ids), hidden), (emb.shape, len(ids), hidden)

    buf = io.BytesIO()
    np.savez_compressed(buf, ids=np.array(ids), emb=emb)
    buf.seek(0)
    api.upload_file(path_or_fileobj=buf, path_in_repo=f"embeddings/{acc}.npz",
                    repo_id=REPO, repo_type="dataset")

    per_assembly[acc] = len(ids)
    totals["proteins"] += len(ids)
    print(f"[{n}/{len(recs)}] {acc}: {len(ids)} proteins, cache {len(cache)}, "
          f"{time.time()-t0:.0f}s", flush=True)

totals["unique_sequences"] = len(cache)
done = {
    "stage": "06_embeddings",
    "model": MODEL,
    "model_commit": model_commit,
    "hidden_size": hidden,
    "pooling": "mean over residue positions, BOS and EOS excluded",
    "max_len_residues": MAX_LEN,
    "dtype": "float16",
    "n_assemblies": len(per_assembly),
    "per_assembly": per_assembly,
    "seconds": round(time.time() - t0, 1),
    **totals,
}
api.upload_file(path_or_fileobj=json.dumps(done, indent=1).encode(),
                path_in_repo="embeddings/DONE", repo_id=REPO, repo_type="dataset")
print(json.dumps(done, indent=1)[:2000], flush=True)
print("stage 06 complete", flush=True)
