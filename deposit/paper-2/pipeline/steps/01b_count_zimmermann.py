#!/usr/bin/env python3
"""Count the Zimmermann 2019 drug-screen matrix. Dependency-free; run with python3 -I.

Input: TableS3_drug_fold_changes.csv from the authors' own figshare deposit
(doi:10.6084/m9.figshare.8119058, CC BY 4.0), file 15469247. Semicolon-delimited,
two header rows: row 0 carries the strain name over each strain's block of five
columns, row 1 carries the column names.

Per strain there are five columns: "% consumed", "% consumed STD", "FC", "FC STD"
and " p(FDR)". Four of the blocks are pH controls, not strains.

Every number this prints is counted from the file. The depletion call applies the
rule stated below and nothing else; it is not the authors' own published call, and
is labelled as ours wherever it is used.
"""
import csv, json, sys

PATH = sys.argv[1] if len(sys.argv) > 1 else "/tmp/zimm_x/TableS3_drug_fold_changes.csv"
OUT = sys.argv[2] if len(sys.argv) > 2 else None

rows = list(csv.reader(open(PATH, newline="", encoding="utf-8-sig"), delimiter=";"))
top, hdr, body = rows[0], rows[1], rows[2:]

# Walk the top row: a non-empty cell starts a new strain block.
blocks = []           # (name, first_column_index)
for i, cell in enumerate(top):
    name = cell.strip()
    if name:
        blocks.append((name, i))

controls = [b for b in blocks if b[0].lower().startswith("control ph")]
strains = [b for b in blocks if not b[0].lower().startswith("control ph")]

# Column offsets inside a block, located by name rather than assumed.
def offsets(start):
    out = {}
    for j in range(start, min(start + 6, len(hdr))):
        h = hdr[j].strip().lower()
        if h.startswith("% consumed std"):
            out["pct_std"] = j
        elif h.startswith("% consumed"):
            out["pct"] = j
        elif h.startswith("fc std"):
            out["fc_std"] = j
        elif h.startswith("fc "):
            out["fc"] = j
        elif h.startswith("p(fdr)"):
            out["fdr"] = j
    return out

drugs = [r[0].strip() for r in body if r and r[0].strip()]

def num(x):
    x = (x or "").strip()
    if x == "" or x.upper() in ("NAN", "NA", "INF", "-INF"):
        return None
    try:
        return float(x)
    except ValueError:
        return None

# Our depletion call: FDR <= 0.05 AND at least 20% of the parent compound consumed.
# Both halves are needed: an FDR alone admits tiny but reproducible changes, and a
# percentage alone admits noise. The threshold is declared, not tuned.
FDR_MAX, PCT_MIN = 0.05, 20.0

pairs = depleted = missing = 0
per_strain = {}
for name, start in strains:
    o = offsets(start)
    if "fdr" not in o or "pct" not in o:
        per_strain[name] = {"error": "columns not found", "offsets": o}
        continue
    d = p = m = 0
    for r in body:
        if not r or not r[0].strip():
            continue
        if max(o.values()) >= len(r):
            m += 1
            continue
        fdr, pct = num(r[o["fdr"]]), num(r[o["pct"]])
        if fdr is None or pct is None:
            m += 1
            continue
        p += 1
        if fdr <= FDR_MAX and pct >= PCT_MIN:
            d += 1
    per_strain[name] = {"scoreable_pairs": p, "depleted": d, "missing": m}
    pairs += p
    depleted += d
    missing += m

result = {
    "source_file": PATH,
    "source": "Zimmermann M, Zimmermann-Kogadeeva M, Wegmann R, Goodman AL, "
              "Nature 2019;570:462-467, doi:10.1038/s41586-019-1291-3; data from the "
              "authors' figshare deposit doi:10.6084/m9.figshare.8119058 "
              "(ndownloader file 15469247), CC BY 4.0",
    "n_drugs": len(drugs),
    "n_strain_blocks": len(strains),
    "n_ph_control_blocks": len(controls),
    "ph_controls": [c[0] for c in controls],
    "grid_cells_drugs_x_strains": len(drugs) * len(strains),
    "depletion_call": {
        "rule": f"FDR <= {FDR_MAX} AND percent consumed >= {PCT_MIN}",
        "declared_by": "this script, not the original authors",
        "scoreable_pairs": pairs,
        "depleted_pairs": depleted,
        "pairs_with_missing_values": missing,
        "depleted_fraction": round(depleted / pairs, 4) if pairs else None,
    },
    "per_strain": per_strain,
}

print(json.dumps({k: v for k, v in result.items() if k != "per_strain"}, indent=1))
print(f"\nper-strain detail written for {len(per_strain)} strains")
if OUT:
    json.dump(result, open(OUT, "w"), indent=1)
    print(f"written: {OUT}")
