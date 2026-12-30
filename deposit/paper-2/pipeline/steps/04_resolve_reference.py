#!/usr/bin/env python3
"""Step 04 — build the protein-resolution reference set from Zimmermann Table S13.

Table S13 lists 30 drug-metabolizing gene products with RefSeq locus tags
(BT_0152, BACDOR_..., COLAER_...) and protein accessions in the **2019** annotation
(NP_809065.1 and the like). Those accessions are obsolete: RefSeq has since
re-annotated these genomes and the current proteomes carry WP_ accessions instead.
A direct join of Table S13's protein IDs against today's proteomes matches **zero of
30** -- checked, and the reason this step exists rather than a one-line merge.

The resolution path, all of it from the feature tables fetched in step 03:
    old locus tag (BT_0152)  --[gene row, attributes old_locus_tag=...]-->
    current locus tag (BT_RS00750)  --[CDS row with the same locus_tag]-->
    current protein accession (WP_008760470.1) and its product name

Anything that does not resolve is written out as unresolved with the reason. No
accession is invented, and no row is dropped silently.

Output: REFERENCE-GOF.json -- the positive gene-drug pairs with current accessions,
ready to be scored by lib/mechval_score.py, plus the counts the prespecification
requires to be reported beside any score computed on it.

Run: python3 -I 04_resolve_reference.py
"""
import csv, gzip, json, os, re, sys
from collections import defaultdict

P2_ROOT = os.environ["P2_ROOT"]
PROJ_DATA = os.environ["PROJ_DATA"]
S13 = os.path.join(PROJ_DATA, "zimmermann2019", "TableS13_gene_drug_matrix.csv")
FTDIR = os.path.join(PROJ_DATA, "feature_tables")
MAP = json.load(open(os.path.join(P2_ROOT, "STRAIN-ASSEMBLY-MAP.json")))

# --- read Table S13 ----------------------------------------------------------
rows = list(csv.reader(open(S13, newline="", encoding="utf-8-sig"), delimiter=";"))
top, hdr, body = rows[0], rows[1], rows[2:]

# Parent-drug columns only. The other columns are named for a metabolite mass and
# record product formation, which is a different claim from "this gene metabolises
# the parent" and is not what this endpoint scores.
drug_cols = [(i, top[i].strip()) for i in range(4, len(top))
             if i < len(hdr) and hdr[i].strip() == "Parent drug"]

genes = []
for r in body:
    if not r or not r[0].strip():
        continue
    genes.append({
        "locus_tag_2019": r[0].strip(),
        "patric_id": r[1].strip() if len(r) > 1 else "",
        "product_2019": r[2].strip() if len(r) > 2 else "",
        "protein_id_2019": r[3].strip() if len(r) > 3 else "",
        "drugs": [d for i, d in drug_cols
                  if i < len(r) and r[i].strip() not in ("", "0", "NaN")],
    })

n_pairs = sum(len(g["drugs"]) for g in genes)
print(f"Table S13: {len(genes)} gene products, {len(drug_cols)} parent-drug columns, "
      f"{n_pairs} positive gene-drug pairs")

# --- build old-locus-tag -> (accession, product, assembly) from the feature tables -
# Locus-tag prefixes tie a gene to an organism: BT_ = B. thetaiotaomicron VPI-5482,
# BACDOR_ = B. dorei, COLAER_ = Collinsella aerofaciens. The prefix is used only to
# report which organism a row belongs to; the join itself is on the tag.
resolved_index = {}        # normalised old tag -> record
product_name = {}          # current accession -> product
for fn in sorted(os.listdir(FTDIR)):
    if not fn.endswith("_feature_table.txt.gz"):
        continue
    acc_asm = fn.split("_feature_table")[0]
    tag_to_old = {}
    tag_to_cds = {}
    with gzip.open(os.path.join(FTDIR, fn), "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 20:
                continue
            feature, prod_acc, name, locus, attrs = f[0], f[10], f[13], f[16], f[19]
            if feature == "gene" and "old_locus_tag=" in attrs:
                olds = attrs.split("old_locus_tag=", 1)[1].split(";")[0]
                tag_to_old[locus] = [o.strip() for o in olds.split(",") if o.strip()]
            elif feature == "CDS" and prod_acc:
                tag_to_cds[locus] = (prod_acc, name)
    for locus, olds in tag_to_old.items():
        if locus not in tag_to_cds:
            continue
        acc, name = tag_to_cds[locus]
        product_name[acc] = name
        for o in olds:
            resolved_index[re.sub(r"[^A-Z0-9]", "", o.upper())] = {
                "assembly": acc_asm, "current_locus_tag": locus,
                "protein_accession": acc, "product_current": name}

print(f"feature tables indexed: {len(resolved_index)} historical locus tags across "
      f"{len([f for f in os.listdir(FTDIR) if f.endswith('.gz')])} assemblies")

# --- resolve ------------------------------------------------------------------
pairs, unresolved = [], []
for g in genes:
    key = re.sub(r"[^A-Z0-9]", "", g["locus_tag_2019"].upper())
    hit = resolved_index.get(key)
    if not hit:
        unresolved.append({**g, "reason": "no current locus tag carries this "
                                          "old_locus_tag in any fetched feature table"})
        continue
    for drug in g["drugs"]:
        pairs.append({
            "drug": drug,
            "locus_tag_2019": g["locus_tag_2019"],
            "protein_id_2019": g["protein_id_2019"],
            "product_2019": g["product_2019"],
            "assembly": hit["assembly"],
            "current_locus_tag": hit["current_locus_tag"],
            "protein_accession": hit["protein_accession"],
            "product_current": hit["product_current"],
        })

by_drug = defaultdict(set)
for p in pairs:
    by_drug[p["drug"]].add(p["protein_accession"])

out = {
    "source": "Zimmermann M, Zimmermann-Kogadeeva M, Wegmann R, Goodman AL, Nature "
              "2019;570:462-467, doi:10.1038/s41586-019-1291-3, Supplementary Table "
              "S13, via the authors' figshare deposit doi:10.6084/m9.figshare.8119058",
    "what_the_evidence_is": "A gain-of-function screen. A positive cell means the gene "
        "product was sufficient for metabolism of that drug when expressed. It does NOT "
        "establish that this enzyme is the native catalyst in its own organism, which is "
        "a weaker claim than MechVal grade A and must be printed with every score.",
    "evidence_units": 1,
    "evidence_unit_note": "All pairs come from one primary source, so this entire "
        "endpoint is a single unit in a cluster bootstrap over evidence units.",
    "n_gene_products_in_table": len(genes),
    "n_positive_pairs_in_table": n_pairs,
    "n_pairs_resolved": len(pairs),
    "n_gene_products_unresolved": len(unresolved),
    "n_distinct_drugs": len(by_drug),
    "pairs": pairs,
    "unresolved": unresolved,
}
dest = os.path.join(P2_ROOT, "REFERENCE-GOF.json")
json.dump(out, open(dest, "w"), indent=1)

print(f"resolved pairs: {len(pairs)} of {n_pairs}")
print(f"unresolved gene products: {len(unresolved)}")
for u in unresolved:
    print(f"  UNRESOLVED {u['locus_tag_2019']} ({u['protein_id_2019']}) "
          f"-- {len(u['drugs'])} pair(s) lost")
print(f"distinct drugs with at least one resolved pair: {len(by_drug)}")
print(f"wrote {dest}")

if not pairs:
    sys.exit("FAIL: nothing resolved. Check that step 03 fetched the feature tables.")
