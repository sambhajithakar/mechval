#!/usr/bin/env python3
"""Build the Park-arm `input.txt` for endpoint A from this repository's own reference set.

Written 29 December 2026 to close the third of the three gaps the desktop chat reported in
`kaggle/park_arm_kaggle.py` section 5. It invents nothing: every field is read from a file
already in this repository, and the one decision that is NOT prespecified anywhere is refused
rather than guessed (see `--target-proteins` below).

What a record looks like, read from the upstream `utils/input_utils.py` docstring (four lines,
records separated by a blank line, `target protein:` optional):

    drug: Bisacodyl
    drug smiles: CC(=O)Oc1ccc(cc1)C(c1ccc(OC(C)=O)cc1)c1ccccn1
    bacterial strain name: GCF_000011065.1
    target protein: WP_008760470.1, WP_008760980.1

Rows
----
The 32 endpoint A rows are not chosen here. They are exactly the rows
`pipeline/steps/08_score.py` scores for our own model: the distinct (drug, assembly) keys of
`REFERENCE-GOF.json`'s resolved pairs, kept when the drug has a usable SMILES in TableS2 and
when at least one of its reference protein accessions occurs in that assembly's proteome. That
reproduction is asserted, not assumed: the script fails if it does not come out at 32 rows over
the three endpoint A assemblies.

Strain names
------------
`prediction.py` looks for `input/<bacterial strain name>_proteins.fasta`, so the strain name is
whatever the FASTA is called. The notebook writes each proteome as `<accession>_proteins.fasta`,
so the name is the accession and the mapping is the identity. This is not a scientific choice
and no species-name mapping is applied: a species name here would only add a chance of naming
the wrong assembly. `--strain-names` can override it from a JSON file if a later run renames the
FASTAs.

Target proteins -- NOT PRESPECIFIED, so this script refuses to choose
---------------------------------------------------------------------
`--target-proteins` has no default and must be given explicitly. The reason is in the upstream
code, not in our protocol. `prediction.py` calls `ko_filtering(bacteria_list, include_dict)`,
and `utils/bacteria_rep_generate.py` builds each strain's candidate set as the union of
(1) proteins carrying a KO in `valid metabolism kos (260513).txt` and (2) the user-defined
proteins, which are "added even if they were dropped by the automatic filter". So the
`target protein:` line does not merely ask for extra reporting: it changes the candidate set
the attention ranking is produced over.

  gold -- put each row's own reference protein accessions on the line. Guarantees every row is
      coverable, but injects the right answer into the candidate pool, and only for the rows
      where the KO filter would have dropped it. hit@k is then measured on a pool we altered
      per row, in their model's favour, which is the kind of protocol defect this paper exists
      to object to.
  none -- leave the line out. The candidate set is their published KO filter alone, the ranking
      is theirs as emitted, and rows whose reference protein the filter drops are uncoverable
      and are reported as coverage, exactly as our own uncoverable rows are.

**DECIDED: `none`.** `PRESPEC.md` Amendment 7, 29 December 2026, Sambhaji's decision, taken
before any Park-model score existed. The reported run uses `--target-proteins none`; `gold`
stays implemented, and any use of it is a separate, clearly labelled sensitivity analysis and
never the headline number. The flag still has no default, so a future run cannot drift into the
other mode by accident.

(`park-arm/PROTOCOL-AND-PRESPEC.md` prespecifies the endpoints, the ladder, the coverage rule
and "their `protein_attention_ranking.csv` is the ranking, used as emitted" -- it did not decide
this. The one sentence that touched it, a comment in the old notebook about putting the row's
true protein accession on the line "so their EC analysis reports it", was written before the KO
filter was read and describes reporting, not candidate selection.)

Usage
-----
    python3 make_input.py --target-proteins none --out input.txt

`input.txt` and `input.txt.manifest.json` in this folder were built that way on 29 Dec 2026:
32 records, 0 skipped, no `target protein:` line.
"""

from __future__ import annotations

import argparse
import csv
import glob
import gzip
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
P2_ROOT = os.path.dirname(HERE)
PROJ = os.path.dirname(os.path.dirname(P2_ROOT))          # .../xai-microbiome-toxicity

DEFAULT_REFERENCE = os.path.join(P2_ROOT, "REFERENCE-GOF.json")
DEFAULT_TABLE_S2 = os.path.join(PROJ, "data", "zimmermann2019", "TableS2_DrugScreenInfo.csv")
DEFAULT_PROTEOMES = os.path.join(PROJ, "data", "proteomes")

# Endpoint A's scope, with the protein counts stage 03 verified. Asserted, not trusted.
EXPECTED_ASSEMBLIES = {
    "GCF_000011065.1": 4645,
    "GCF_010509075.1": 2037,
    "GCF_013009555.1": 4338,
}
EXPECTED_ROWS = 32


def load_smiles(path: str) -> dict[str, str]:
    """-> {UPPERCASED drug name: SMILES}.

    Same join as `pipeline/lib/pipeline_io.py:load_smiles`, including the uppercasing: the
    deposit is not internally consistent (TableS2 is upper case, TableS13's headers are title
    case) and joining on the raw strings matched 0 of 20 drugs once already.
    """
    out: dict[str, str] = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh, delimiter=";"):
            name = (row.get("MOLENAME") or "").strip()
            smi = (row.get("SMILES") or row.get("smiles") or "").strip()
            if name and smi:
                out.setdefault(name.upper(), smi)
    return out


def proteome_ids(proteomes_dir: str, assembly: str) -> set[str]:
    """The record ids of an assembly's protein FASTA, gzipped or not."""
    hits = (glob.glob(os.path.join(proteomes_dir, f"{assembly}_protein.faa.gz"))
            or glob.glob(os.path.join(proteomes_dir, f"{assembly}_protein.faa"))
            or glob.glob(os.path.join(proteomes_dir, f"{assembly}_proteins.fasta")))
    if not hits:
        sys.exit(f"no protein FASTA for {assembly} under {proteomes_dir}")
    path = hits[0]
    opener = gzip.open if path.endswith(".gz") else open
    ids = set()
    with opener(path, "rt") as fh:                                  # type: ignore[operator]
        for line in fh:
            if line.startswith(">"):
                ids.add(line[1:].split()[0])
    return ids


def build_rows(reference: str, table_s2: str, proteomes_dir: str):
    with open(reference, encoding="utf-8") as fh:
        ref = json.load(fh)
    smiles = load_smiles(table_s2)

    truth: dict[tuple[str, str], set[str]] = {}
    for pair in ref["pairs"]:
        acc = pair.get("protein_accession")
        if acc:
            truth.setdefault((pair["drug"], pair["assembly"]), set()).add(acc)

    assemblies = sorted({asm for _, asm in truth})
    ids = {asm: proteome_ids(proteomes_dir, asm) for asm in assemblies}

    rows, skipped = [], []
    for drug, asm in sorted(truth):
        if drug.upper() not in smiles:
            skipped.append({"drug": drug, "assembly": asm, "why": "no usable SMILES"})
            continue
        present = sorted(t for t in truth[(drug, asm)] if t in ids[asm])
        if not present:
            skipped.append({"drug": drug, "assembly": asm,
                            "why": "no reference protein accession occurs in this proteome"})
            continue
        rows.append({"drug": drug, "assembly": asm,
                     "smiles": smiles[drug.upper()], "reference_proteins": present})
    return rows, skipped, ids


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--target-proteins", choices=["gold", "none"], required=True,
                    help="REQUIRED, no default. 'none' = their KO filter alone, ranking as "
                         "emitted, uncoverable rows reported as coverage. 'gold' = inject each "
                         "row's reference accessions into the candidate set. See the module "
                         "docstring; this is a prespecification decision, not a default.")
    ap.add_argument("--out", default=os.path.join(HERE, "input.txt"))
    ap.add_argument("--reference", default=DEFAULT_REFERENCE)
    ap.add_argument("--table-s2", default=DEFAULT_TABLE_S2)
    ap.add_argument("--proteomes", default=DEFAULT_PROTEOMES)
    ap.add_argument("--strain-names",
                    help="optional JSON {accession: strain name}; default is the identity, "
                         "because the notebook names each FASTA <accession>_proteins.fasta")
    ap.add_argument("--allow-unexpected", action="store_true",
                    help="proceed even if the row count or assemblies differ from endpoint A's "
                         "verified scope (use only when the reference set itself has changed)")
    args = ap.parse_args()

    rows, skipped, ids = build_rows(args.reference, args.table_s2, args.proteomes)

    problems = []
    if len(rows) != EXPECTED_ROWS:
        problems.append(f"built {len(rows)} rows, endpoint A is {EXPECTED_ROWS}")
    got = {r["assembly"] for r in rows}
    if got != set(EXPECTED_ASSEMBLIES):
        problems.append(f"assemblies {sorted(got)} != {sorted(EXPECTED_ASSEMBLIES)}")
    for asm, n in EXPECTED_ASSEMBLIES.items():
        if asm in ids and len(ids[asm]) != n:
            problems.append(f"{asm} has {len(ids[asm])} proteins, stage 03 counted {n}")
    if problems:
        msg = "; ".join(problems)
        if not args.allow_unexpected:
            sys.exit(f"refusing to write input.txt: {msg}\n"
                     f"(pass --allow-unexpected only if the reference set itself changed)")
        print(f"[WARNING] {msg}", file=sys.stderr)

    names = {asm: asm for asm in sorted(got)}
    if args.strain_names:
        with open(args.strain_names, encoding="utf-8") as fh:
            names.update(json.load(fh))

    blocks = []
    for r in rows:
        block = [f"drug: {r['drug']}",
                 f"drug smiles: {r['smiles']}",
                 f"bacterial strain name: {names[r['assembly']]}"]
        if args.target_proteins == "gold":
            block.append("target protein: " + ", ".join(r["reference_proteins"]))
        blocks.append("\n".join(block))

    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write("\n\n".join(blocks) + "\n")

    manifest = args.out + ".manifest.json"
    with open(manifest, "w", encoding="utf-8") as fh:
        json.dump({
            "built": "park-arm/make_input.py",
            "target_proteins_mode": args.target_proteins,
            "n_records": len(rows),
            "assemblies": {asm: len(ids[asm]) for asm in sorted(got)},
            "strain_names": names,
            "rows": rows,
            "skipped": skipped,
            "sources": {"reference": args.reference, "table_s2": args.table_s2,
                        "proteomes": args.proteomes},
        }, fh, indent=1)

    print(f"wrote {len(rows)} records to {args.out} "
          f"(target-proteins={args.target_proteins}); skipped {len(skipped)}; "
          f"manifest {manifest}")


if __name__ == "__main__":
    main()
