#!/usr/bin/env python3
"""Step 06 — prepare and record the ESM-C embedding job.

This step cannot run the embedding itself, and does not pretend to. Two hard limits:
  1. huggingface.co is NOT on this container's network allowlist (verified 17 Dec 2026:
     connect_rejected, HTTP 403 at the proxy). So this machine can neither push inputs
     to the Hub nor pull embeddings back.
  2. 226,635 sequences through a 300M-parameter protein encoder will not finish on this
     container's few shared CPU cores.

So the embedding runs on Hugging Face Jobs, on a GPU, under the project owner's own
account. What this step does instead:
  * verifies every input the job needs, locally, before anything is submitted;
  * writes work/hf_job/INVOCATION.json — the EXACT tool call that launches the job, so
    the manual step is a recorded command and not something somebody did once by hand;
  * --record <job_id> stores the returned job id and state in work/hf_job/JOB.json.

The transfers themselves (inputs up, results read back) go through the Hugging Face
MCP tools, which do not use this container's network path. Stages 07 and 08 run on the
Hub for the same reason: a 435 MB embedding matrix cannot be brought here.

Run:
    python3 -I steps/06_submit_embeddings.py            # verify and emit the invocation
    python3 -I steps/06_submit_embeddings.py --record JOB_ID
"""
import hashlib, json, os, sys

P2_ROOT = os.environ["P2_ROOT"]
PIPE = os.environ["PIPE"]
WORK = os.environ["WORK"]

REPO = "Sambhajithakar/microtox-xai-paper2"
MODEL = "biohub/ESMC-300M"
FLAVOR = "a10g-small"
TIMEOUT = "6h"
JOB_SCRIPT = os.path.join(PIPE, "jobs", "embed_proteomes.py")
JOB_DIR = os.path.join(WORK, "hf_job")

os.makedirs(JOB_DIR, exist_ok=True)


def fail(msg):
    sys.exit(f"FAIL: {msg}")


# --- verify the inputs, here, before any money is spent ----------------------
smap_path = os.path.join(P2_ROOT, "STRAIN-ASSEMBLY-MAP.json")
if not os.path.exists(smap_path):
    fail("STRAIN-ASSEMBLY-MAP.json is missing — run step 02 first.")
with open(smap_path) as fh:
    smap = json.load(fh)

recs = {}
for x in smap["matched"] + smap.get("species_fallback", []):
    if x.get("ftp_path") and x["ftp_path"] != "na":
        recs.setdefault(x["accession"], x["ftp_path"])
if not recs:
    fail("the strain map resolves no assembly with an ftp_path.")

counts_path = os.path.join(P2_ROOT, "PROTEOME-COUNTS.json")
if not os.path.exists(counts_path):
    fail("PROTEOME-COUNTS.json is missing — run step 03 first.")
with open(counts_path) as fh:
    counts = json.load(fh)

if set(counts["per_assembly"]) != set(recs):
    missing = sorted(set(recs) - set(counts["per_assembly"]))
    extra = sorted(set(counts["per_assembly"]) - set(recs))
    fail(f"the strain map and the local proteome counts disagree. "
         f"missing locally: {missing}; counted but unmapped: {extra}. "
         f"The job reads the SAME ftp_paths, so a disagreement here means the "
         f"embeddings would not line up with the proteins steps 03/04 resolved.")

# The job needs only accession -> ftp_path. Derive that here, so the thing uploaded is
# small, is exactly what the job reads, and carries its own checksum.
asm_path = os.path.join(JOB_DIR, "assemblies.json")
with open(asm_path, "w") as fh:
    json.dump(dict(sorted(recs.items())), fh, indent=1)
    fh.write("\n")                      # the uploaded blob ends in a newline; keep the
                                        # local bytes identical so the sha below is true
with open(asm_path, "rb") as fh:
    asm_sha = hashlib.sha256(fh.read()).hexdigest()

if not os.path.exists(JOB_SCRIPT):
    fail(f"{JOB_SCRIPT} is missing.")
with open(JOB_SCRIPT, "rb") as fh:
    job_sha = hashlib.sha256(fh.read()).hexdigest()

# --- the exact invocation ----------------------------------------------------
invocation = {
    "tool": "mcp__Hugging_Face__hf_jobs",
    "operation": "uv",
    "args": {
        "script": f"hf://datasets/{REPO}/jobs/embed_proteomes.py",
        "flavor": FLAVOR,
        "timeout": TIMEOUT,
        "secrets": {"HF_TOKEN": "$HF_TOKEN"},
        "env": {"P2_DATASET_REPO": REPO, "P2_ESM_MODEL": MODEL},
    },
    "uploads_required_first": [
        {"to": f"hf://datasets/{REPO}/inputs/assemblies.json",
         "from": "pipeline/work/hf_job/assemblies.json",
         "sha256": asm_sha},
        {"to": f"hf://datasets/{REPO}/jobs/embed_proteomes.py",
         "from": "pipeline/jobs/embed_proteomes.py",
         "sha256": job_sha},
    ],
    "expected_outputs": [
        f"hf://datasets/{REPO}/embeddings/<assembly>.npz  ({len(recs)} files)",
        f"hf://datasets/{REPO}/embeddings/DONE",
    ],
    "verified_before_submission": {
        "n_assemblies": len(recs),
        "n_proteins_counted_locally": counts["total_proteins"],
        "job_script_sha256": job_sha,
        "assemblies_json_sha256": asm_sha,
    },
    "note": ("The dataset repo is PRIVATE. Nothing here is published. The job runs on "
             "the owner's own Hugging Face account and is billed to it."),
}

with open(os.path.join(JOB_DIR, "INVOCATION.json"), "w") as fh:
    json.dump(invocation, fh, indent=1)

print(f"inputs verified: {len(recs)} assemblies, "
      f"{counts['total_proteins']} proteins counted locally")
print(f"job script sha256:     {job_sha}")
print(f"assemblies.json sha256: {asm_sha}")
print(f"wrote {os.path.join(JOB_DIR, 'INVOCATION.json')}")

if len(sys.argv) > 2 and sys.argv[1] == "--record":
    rec = {"job_id": sys.argv[2], "repo": REPO, "model": MODEL, "flavor": FLAVOR,
           "job_script_sha256": job_sha, "n_assemblies": len(recs),
           "n_proteins_expected": counts["total_proteins"]}
    with open(os.path.join(JOB_DIR, "JOB.json"), "w") as fh:
        json.dump(rec, fh, indent=1)
    print(f"recorded job {sys.argv[2]}")
