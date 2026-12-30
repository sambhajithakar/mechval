#!/usr/bin/env python3
"""Step 03 — fetch protein FASTAs and feature tables for every mapped assembly.

Reads STRAIN-ASSEMBLY-MAP.json from step 02 and pulls, for each distinct assembly:
  <asm>_protein.faa.gz        the proteome
  <asm>_feature_table.txt.gz  needed to resolve historical locus tags and
                              obsolete protein accessions to current ones

Both come from ftp.ncbi.nlm.nih.gov/genomes/all/..., which is reachable here;
api.ncbi.nlm.nih.gov is not (403), which is why nothing uses the datasets API.

Idempotent: a file already present and non-trivial in size is left alone.
Writes PROTEOME-COUNTS.json with a protein count per assembly, counted from the file.

Run: python3 -I 03_fetch_proteomes.py
"""
import gzip, json, os, subprocess, sys

P2_ROOT = os.environ["P2_ROOT"]
PROJ_DATA = os.environ["PROJ_DATA"]
MAP = os.path.join(P2_ROOT, "STRAIN-ASSEMBLY-MAP.json")
OUTDIR = os.path.join(PROJ_DATA, "proteomes")
FTDIR = os.path.join(PROJ_DATA, "feature_tables")

os.makedirs(OUTDIR, exist_ok=True)
os.makedirs(FTDIR, exist_ok=True)

d = json.load(open(MAP))
# species_fallback rows point at a DIFFERENT isolate; they are fetched, but the flag
# travels with them in the map and must be carried into any table that reports them.
recs = {}
for x in d["matched"] + d.get("species_fallback", []):
    if x.get("ftp_path") and x["ftp_path"] != "na":
        recs.setdefault(x["accession"], x["ftp_path"])

print(f"distinct assemblies to fetch: {len(recs)}")


def fetch(url, dst, min_bytes=1000):
    if os.path.exists(dst) and os.path.getsize(dst) > min_bytes:
        return "cached"
    r = subprocess.run(["curl", "-sS", "--max-time", "120", "-o", dst,
                        "-w", "%{http_code}", url], capture_output=True, text=True)
    code = (r.stdout or "").strip()[-3:]
    if code == "200" and os.path.exists(dst) and os.path.getsize(dst) > min_bytes:
        return "ok"
    if os.path.exists(dst):
        os.remove(dst)
    return f"http {code or 'error'}"


failures = []
for acc, ftp in sorted(recs.items()):
    base = ftp.rstrip("/").split("/")[-1]
    for suffix, folder in (("_protein.faa.gz", OUTDIR),
                           ("_feature_table.txt.gz", FTDIR)):
        dst = os.path.join(folder, f"{acc}{suffix}")
        status = fetch(f"{ftp.rstrip('/')}/{base}{suffix}", dst)
        if status not in ("ok", "cached"):
            failures.append((acc, suffix, status))

if failures:
    for f in failures:
        print(f"  FAIL {f[0]}{f[1]}: {f[2]}")
    sys.exit(f"FAIL: {len(failures)} downloads did not succeed. Nothing downstream may "
             f"run on a partial proteome set, because a missing proteome silently "
             f"shrinks every candidate set that uses it.")

per, total = {}, 0
for acc in sorted(recs):
    path = os.path.join(OUTDIR, f"{acc}_protein.faa.gz")
    n = 0
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    per[acc] = n
    total += n

counts = {"n_assemblies": len(per), "total_proteins": total, "per_assembly": per}
with open(os.path.join(P2_ROOT, "PROTEOME-COUNTS.json"), "w") as fh:
    json.dump(counts, fh, indent=1)

vals = sorted(per.values())
print(f"proteins: {total} across {len(per)} assemblies; "
      f"median {vals[len(vals)//2]}, range {vals[0]}-{vals[-1]}")
print("wrote PROTEOME-COUNTS.json")
