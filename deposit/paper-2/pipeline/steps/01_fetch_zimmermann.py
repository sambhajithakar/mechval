#!/usr/bin/env python3
"""Step 01 — fetch and unpack the Zimmermann 2019 deposit. Idempotent.

Downloads the authors' figshare archive to SCRATCH (not the shared project mount),
checks its byte count against the pinned value, extracts the five tables this project
uses into PROJ_DATA/zimmermann2019/, and writes a checksum line for each.

Fails loudly rather than continuing on a short or altered download, because every
count downstream is computed from these files.

Run: python3 -I 01_fetch_zimmermann.py     (reads env from config.sh)
"""
import hashlib, json, os, subprocess, sys, zipfile

SCRATCH = os.environ.get("SCRATCH", "/tmp/paper2-scratch")
PROJ_DATA = os.environ["PROJ_DATA"]
URL = os.environ["ZIMM_URL"]
EXPECT_BYTES = int(os.environ["ZIMM_BYTES"])
DOI = os.environ["ZIMM_DOI"]

WANT = [
    "Data_drug_bacteria_gene_mapping/Input/TableS1_AssayedSingleSpecies.csv",
    "Data_drug_bacteria_gene_mapping/Input/TableS2_DrugScreenInfo.csv",
    "Data_drug_bacteria_gene_mapping/Input/TableS13_gene_drug_matrix.csv",
    "Data_drug_bacteria_gene_mapping/Output/TableS3_drug_fold_changes.csv",
    "Data_drug_bacteria_gene_mapping/readme.txt",
]

dest_dir = os.path.join(PROJ_DATA, "zimmermann2019")
os.makedirs(SCRATCH, exist_ok=True)
os.makedirs(dest_dir, exist_ok=True)
archive = os.path.join(SCRATCH, "zimmermann2019_figshare_15469247.zip")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


if os.path.exists(archive) and os.path.getsize(archive) == EXPECT_BYTES:
    print(f"archive already present and the right size: {archive}")
else:
    print(f"downloading {URL}")
    r = subprocess.run(["curl", "-sSL", "--max-time", "900", "-o", archive,
                        "-w", "%{http_code}", URL], capture_output=True, text=True)
    code = (r.stdout or "").strip()[-3:]
    if code != "200":
        sys.exit(f"FAIL: download returned HTTP {code!r} ({r.stderr[:200]})")

size = os.path.getsize(archive)
if size != EXPECT_BYTES:
    sys.exit(f"FAIL: archive is {size} bytes, expected {EXPECT_BYTES}. The deposit may "
             f"have been revised; check the figshare record ({DOI}) before changing "
             f"ZIMM_BYTES, and re-run every count if it really did change.")
print(f"archive verified: {size} bytes")

written = {}
with zipfile.ZipFile(archive) as z:
    names = set(z.namelist())
    missing = [w for w in WANT if w not in names]
    if missing:
        sys.exit("FAIL: archive does not contain " + ", ".join(missing))
    for w in WANT:
        out = os.path.join(dest_dir, os.path.basename(w))
        with z.open(w) as src, open(out, "wb") as dst:
            dst.write(src.read())
        written[os.path.basename(w)] = {"bytes": os.path.getsize(out),
                                        "sha256": sha256(out)}
        print(f"  extracted {os.path.basename(w)} ({written[os.path.basename(w)]['bytes']} bytes)")

meta = {
    "source_doi": DOI,
    "source_url": URL,
    "licence": "CC BY 4.0",
    "archive_bytes": size,
    "archive_sha256": sha256(archive),
    "files": written,
    "note": "Nature's Data availability section points to this figshare deposit. "
            "figshare's item endpoint (/articles/<id>) returns 401; the file endpoint "
            "used here is open and its host is allowlisted.",
}
with open(os.path.join(dest_dir, "PROVENANCE.json"), "w") as fh:
    json.dump(meta, fh, indent=1)
print(f"wrote {dest_dir}/PROVENANCE.json")
