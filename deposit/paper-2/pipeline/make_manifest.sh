#!/usr/bin/env bash
# Checksum manifest for every artefact this pipeline produces, plus the scripts that
# produced them. A result whose inputs cannot be checked is not reproducible, and a
# script that changed after a result was written is worse than no record at all.
set -euo pipefail
cd "$(dirname "$0")"
source ./config.sh

out="$PIPE/MANIFEST.sha256"
: > "$out"
{
  echo "# Paper 2 pipeline manifest"
  echo "# generated $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "#"
  echo "# Verify with:  sha256sum -c MANIFEST.sha256  (from the pipeline directory)"
  echo "#"
} >> "$out"

# scripts, config and tests
for f in config.sh build_paper2.sh make_manifest.sh steps/*.py lib/*.py tests/*.py \
         jobs/*.py jobs/*.json jobs/*.md work/hf_job/*.json; do
  [ -f "$f" ] && sha256sum "$f" >> "$out"
done

# artefacts, named by their path relative to the pipeline directory
for f in DATA-COUNTS.json STRAIN-ASSEMBLY-MAP.json PROTEOME-COUNTS.json \
         REFERENCE-GOF.json NULLS.json ORGANISM-RESOLUTION.txt \
         RESULT-park2026-hit1.txt; do
  if [ -f "$P2_ROOT/$f" ]; then
    ( cd "$P2_ROOT" && sha256sum "$f" ) >> "$out"
  fi
done

# results
for f in out/*.json work/embeddings/DONE work/model/SPLITS.json; do
  [ -f "$f" ] && sha256sum "$f" >> "$out"
done

# large inputs are checksummed but live outside the shared mount
if [ -f "$PROJ_DATA/zimmermann2019/PROVENANCE.json" ]; then
  ( cd "$PROJ_DATA" && sha256sum zimmermann2019/*.csv zimmermann2019/*.txt \
      zimmermann2019/PROVENANCE.json ) >> "$out"
fi

n=$(grep -vc '^#' "$out" || true)
echo "manifest written: $out ($n entries)"
