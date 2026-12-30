# Paper 2 pipeline — single source of truth for paths, sources and thresholds.
# Sourced by build_paper2.sh and read by the Python steps via environment variables.
# Nothing in steps/ may hard-code a path or a threshold that is not defined here.

set -euo pipefail

# --- roots -------------------------------------------------------------------
P2_ROOT="${P2_ROOT:-/mnt/project-files/xai-microbiome-toxicity/submission/paper-2}"
PROJ_DATA="${PROJ_DATA:-/mnt/project-files/xai-microbiome-toxicity/data}"
PIPE="$P2_ROOT/pipeline"
WORK="$PIPE/work"
OUT="$PIPE/out"
LIB="$PIPE/lib"
STEPS="$PIPE/steps"

# Large downloads live outside the shared project mount: it is a network mount,
# and a 190 MB archive plus 64 proteomes do not belong in a folder every thread reads.
SCRATCH="${SCRATCH:-/tmp/paper2-scratch}"

# Steps 01-05 and the tests are dependency-free and run under `python3 -I`. Steps 07 and
# 08 need torch and rdkit, which are not in the system interpreter, so they run in this
# virtualenv. Stage 00 builds it; it lives in SCRATCH because it is ~3 GB and must not be
# written into the shared project mount.
VENV="${VENV:-$SCRATCH/venv}"

# --- sources, each pinned -----------------------------------------------------
# Zimmermann et al. 2019, Nature 570:462-467, doi:10.1038/s41586-019-1291-3.
# Data from the authors' own figshare deposit, CC BY 4.0, which the paper's Data
# availability section names. The ITEM endpoint returns 401; the FILE endpoint is open.
ZIMM_DOI="10.6084/m9.figshare.8119058"
ZIMM_URL="https://ndownloader.figshare.com/files/15469247"
ZIMM_BYTES=189535753

# RefSeq. api.ncbi.nlm.nih.gov is not reachable from this container (403); the FTP
# mirror is, so every genome lookup goes through assembly_summary.txt.
REFSEQ_SUMMARY="https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt"

# MechVal, frozen. Paper 1's deposit; this pipeline never writes to submission/eodd/.
# v1.2 is Paper 1's published CSV and every archived Paper 1 number refers to it, so its
# path stays here and reachable. v1.4 is v1.2 plus three EC columns and nothing else:
# verified 28 Dec 2026, 31 rows in both, zero differences in any pre-existing value.
# Endpoint B needs those columns, so the build reads v1.4 by default (PRESPEC Amendment 6).
MECHVAL_CSV_V1_2="$P2_ROOT/../eodd/mechval/MechVal_v1.2.csv"
MECHVAL_CSV="$P2_ROOT/mechval-v1.4/MechVal_v1.4.csv"
MECHVAL_VERSION="v1.4"
MECHVAL_DOI="10.5281/zenodo.25637808"   # concept DOI resolves to v1.3; v1.4 is not deposited
# Frozen copy of Paper 1's scorer. The build fails if this hash changes, because a
# silent change to the metric would invalidate every number downstream.
SCORER_SHA256="cd0aca8e594c271e69196906ee2db7df8433c5e07661ce99ab6d508e2e950986"

# --- declared thresholds ------------------------------------------------------
# Our depletion call. NOT the original authors' call. Stated wherever its output is.
DEPLETION_FDR_MAX=0.05
DEPLETION_PCT_MIN=20.0

# Prespecified primary endpoints (see PRESPEC.md and its Amendment 1).
PRIMARY_K=1
MECHVAL_CRITICAL_HITS=12          # of 29 scoreable rows, alpha = 0.05, one-sided
REPORT_KS="1,3,5"

export P2_ROOT PROJ_DATA PIPE WORK OUT LIB STEPS SCRATCH \
       ZIMM_DOI ZIMM_URL ZIMM_BYTES REFSEQ_SUMMARY \
       MECHVAL_CSV MECHVAL_CSV_V1_2 MECHVAL_VERSION MECHVAL_DOI SCORER_SHA256 \
       DEPLETION_FDR_MAX DEPLETION_PCT_MIN PRIMARY_K MECHVAL_CRITICAL_HITS REPORT_KS \
       VENV
