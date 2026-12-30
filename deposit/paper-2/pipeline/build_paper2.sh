#!/usr/bin/env bash
# Paper 2 — the whole build, from the raw deposit to scored outputs.
#
#   bash build_paper2.sh            run every stage that can run here
#   bash build_paper2.sh --data     stop after the data stages (01-05)
#   bash build_paper2.sh --test     run the tests only
#
# Every stage is idempotent: a file already fetched and the right size is left alone,
# so a re-run is cheap and the build can be resumed after a failure.
#
# The build STOPS on the first failure. A step that cannot verify its own output exits
# non-zero rather than writing a partial artefact, because every count in the manuscript
# is read out of these files.
#
# Stage 06 (protein embeddings) runs on Hugging Face Jobs, not here: 226,635 sequences
# through ESM-C will not finish on a few CPU cores. Its script is in steps/ and its
# exact invocation is recorded in steps/06_submit_embeddings.py, so the manual step is
# a recorded command and not a thing somebody did once by hand.

set -euo pipefail
cd "$(dirname "$0")"
source ./config.sh

PY="python3 -I"                 # steps 01-05 and the tests: no third-party imports
PYML="$VENV/bin/python"         # steps 07-08: torch and rdkit
started=$(date -u +%Y-%m-%dT%H:%M:%SZ)

banner () { printf '\n=== %s ===\n' "$1"; }

check_scorer () {
  local got
  got=$(sha256sum "$LIB/mechval_score.py" | cut -d' ' -f1)
  if [ "$got" != "$SCORER_SHA256" ]; then
    echo "FAIL: lib/mechval_score.py has changed." >&2
    echo "  expected $SCORER_SHA256" >&2
    echo "  got      $got" >&2
    echo "  This is Paper 1's frozen metric. If it really must change, change" >&2
    echo "  SCORER_SHA256 in config.sh in the same commit and re-run every score," >&2
    echo "  because a silent change here invalidates every number downstream." >&2
    exit 1
  fi
  echo "scorer hash verified"
}

run_tests () {
  banner "tests"
  $PY tests/test_pipeline.py
}

case "${1:-}" in
  --test) check_scorer; run_tests; exit 0 ;;
esac

banner "preflight"
check_scorer
mkdir -p "$WORK" "$OUT" "$SCRATCH"

ensure_venv () {
  if [ -x "$PYML" ] && "$PYML" -c "import torch, rdkit" 2>/dev/null; then
    echo "venv ready: $("$PYML" -c 'import torch,rdkit;print(torch.__version__, rdkit.__version__)')"
    return
  fi
  echo "building the model venv (torch + rdkit, several minutes, one time)"
  python3 -m venv "$VENV"
  "$VENV/bin/pip" install -q torch rdkit numpy
  "$PYML" -c "import torch, rdkit; print('venv ready:', torch.__version__, rdkit.__version__)"
}

banner "01 fetch the Zimmermann deposit"
$PY steps/01_fetch_zimmermann.py

banner "01b count the depletion matrix"
$PY steps/01b_count_zimmermann.py \
    "$PROJ_DATA/zimmermann2019/TableS3_drug_fold_changes.csv" \
    "$P2_ROOT/DATA-COUNTS.json"

banner "02 map strains to RefSeq assemblies"
if [ ! -s "$WORK/asm_filtered.tsv" ]; then
  echo "fetching and filtering the RefSeq assembly summary (large, one time)"
  curl -sS --max-time 900 "$REFSEQ_SUMMARY" \
    | grep -E 'Akkermansia|Alistipes|Anaerococcus|Anaerostipes|Anaerotruncus|Bacteroides|Phocaeicola|Bifidobacterium|Blautia|Clostridium|Clostridioides|Thomasclavelia|Enterocloster|Hungatella|Lacrimispora|Collinsella|Coprococcus|Dorea|Edwardsiella|Eggerthella|Enterobacter|Enterococcus|Escherichia|Eubacterium|Agathobacter|Anaerobutyricum|Amedibacillus|Lactobacillus|Limosilactobacillus|Marvinbryantia|Odoribacter|Parabacteroides|Prevotella|Segatella|Proteus|Providencia|Roseburia|Ruminococcus|Mediterraneibacter|Salmonella|Subdoligranulum|Victivallis' \
    > "$WORK/asm_filtered.tsv"
fi
wc -l < "$WORK/asm_filtered.tsv" | xargs echo "candidate assemblies:"
$PY steps/02_map_strains.py \
    "$PROJ_DATA/zimmermann2019/TableS1_AssayedSingleSpecies.csv" \
    "$WORK/asm_filtered.tsv" \
    "$P2_ROOT/STRAIN-ASSEMBLY-MAP.json"

banner "03 fetch proteomes and feature tables"
$PY steps/03_fetch_proteomes.py

banner "04 resolve the gain-of-function reference set"
$PY steps/04_resolve_reference.py

banner "04b recover rows from the retired assemblies"
$PY steps/04b_resolve_legacy.py

banner "05 nulls for both endpoints"
$PY steps/05_nulls.py

if [ "${1:-}" = "--data" ]; then
  run_tests
  banner "manifest"
  bash make_manifest.sh
  echo "data stages complete (started $started, finished $(date -u +%Y-%m-%dT%H:%M:%SZ))"
  exit 0
fi

banner "06 protein embeddings"
$PY steps/06_submit_embeddings.py
if [ -s "$WORK/embeddings/DONE" ]; then
  echo "embeddings present"
else
  echo "embeddings are NOT present."
  echo "The 226,635-sequence pass needs a GPU and huggingface.co, so it runs off this"
  echo "machine. work/hf_job/INVOCATION.json holds the exact call that launches it, and"
  echo "work/hf_job/assemblies.json is the input it reads, with its checksum recorded."
  echo "Re-run this build once embeddings/DONE exists. Stages 07 and 08 need them."
  run_tests
  bash make_manifest.sh
  exit 0
fi

ensure_venv

banner "07 train the multiple-instance model"
$PYML steps/07_train_mil.py

banner "08 score against both endpoints"
$PYML steps/08_score.py

run_tests
banner "manifest"
bash make_manifest.sh
echo "build complete (started $started, finished $(date -u +%Y-%m-%dT%H:%M:%SZ))"
