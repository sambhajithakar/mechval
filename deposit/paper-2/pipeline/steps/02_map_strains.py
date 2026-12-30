#!/usr/bin/env python3
"""Map Zimmermann 2019's 76 assayed strains to RefSeq assemblies. python3 -I, no deps.

Inputs
  1. data/zimmermann2019/TableS1_AssayedSingleSpecies.csv  (80 rows: 76 strains + 4 pH
     controls; columns id;phylum;genus;species;strain)
  2. a filtered copy of ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt

Matching rule, applied in this order and never relaxed silently:
  - the strain designator must match after normalisation (upper-case, letters and
    digits only), so "ATCC43185" matches "ATCC 43185" and "ATCC-43185";
  - the species epithet must appear in the assembly's organism name;
  - the genus must be the table's genus OR one of its accepted later synonyms, listed
    in SYNONYMS below with the reason, because several of these taxa were renamed
    after 2019 and a genus-exact rule would silently lose them.
Candidates are then ranked: reference genome, then representative, then assembly level
Complete genome > Chromosome > Scaffold > Contig.

Every strain with no match is printed as unmatched with its normalised designator.
Nothing is guessed and no accession is written that the summary file does not contain.
"""
import csv, json, re, sys
from collections import defaultdict

TABLE = sys.argv[1] if len(sys.argv) > 1 else \
    "/mnt/project-files/xai-microbiome-toxicity/data/zimmermann2019/TableS1_AssayedSingleSpecies.csv"
SUMMARY = sys.argv[2] if len(sys.argv) > 2 else "/tmp/asm_filtered.tsv"
OUT = sys.argv[3] if len(sys.argv) > 3 else None

# Later synonyms of genera represented in the panel. Each entry says which genus the
# 2019 table used and which modern genus now carries those species.
SYNONYMS = {
    "Bacteroides": ["Phocaeicola"],          # B. vulgatus, dorei, coprophilus
    "Clostridium": ["Clostridioides", "Thomasclavelia", "Enterocloster",
                     "Hungatella", "Lacrimispora", "Erysipelatoclostridium"],
    "Eubacterium": ["Agathobacter", "Anaerobutyricum", "Amedibacillus",
                     "Thomasclavelia"],
    "Ruminococcus": ["Mediterraneibacter"],
    "Lactobacillus": ["Limosilactobacillus"],
    "Prevotella": ["Segatella"],
    "Blautia": ["Ruminococcus"],
}

def norm(s):
    return re.sub(r"[^A-Z0-9]", "", (s or "").upper())

LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
CAT_RANK = {"reference genome": 0, "representative genome": 1, "na": 2}

rows = list(csv.reader(open(TABLE, newline="", encoding="utf-8-sig"), delimiter=";"))
panel = []
for r in rows:
    if len(r) < 5:
        continue
    genus, species, strain = r[2].strip(), r[3].strip(), r[4].strip()
    if genus.lower() == "control":
        continue
    panel.append({"genus": genus, "species": species, "strain": strain})

# Index assemblies by normalised strain designator found anywhere in the two name
# fields, so one pass over 143k lines serves all 76 lookups.
by_token = defaultdict(list)
with open(SUMMARY, encoding="utf-8", errors="replace") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 20:
            continue
        acc, cat, org, infra, level, ftp = f[0], f[4], f[7], f[8], f[11], f[19]
        rec = {"accession": acc, "category": cat, "organism_name": org,
               "infraspecific_name": infra, "assembly_level": level, "ftp_path": ftp,
               "_norm": norm(org + infra)}
        by_token[rec["_norm"]].append(rec)

# Flatten once for substring search; 143k records is small enough to scan per strain.
allrecs = [r for v in by_token.values() for r in v]

def epithet_ok(species, organism_name):
    """Species epithet match tolerant of Latin gender agreement.

    Renaming a species into a genus of different grammatical gender changes the
    ending: Clostridium ramosum became Thomasclavelia ramosa, C. spiroforme became
    T. spiroformis, Eubacterium rectale became Agathobacter rectalis. An exact
    epithet test drops every such strain, which looked like "absent from RefSeq" in
    the first run and was not. The stem is compared instead, and the matched
    organism name is written to the output so the change is visible.
    """
    first = species.strip().lower().split()[0]
    low = organism_name.lower()
    if first in low:
        return True
    stem = first[:-2] if len(first) > 5 else first      # drop the gendered ending
    return len(stem) >= 4 and stem in low


def genus_ok(table_genus, organism_name):
    cands = [table_genus] + SYNONYMS.get(table_genus, [])
    return any(organism_name.startswith(g + " ") for g in cands)

matched, unmatched, species_fallback = [], [], []
for p in panel:
    tok = norm(p["strain"])
    sp = p["species"].strip().lower()
    hits = []
    for rec in allrecs:
        if tok and tok in rec["_norm"] and genus_ok(p["genus"], rec["organism_name"]):
            if sp and not epithet_ok(sp, rec["organism_name"]):
                continue
            hits.append(rec)
    if not hits:
        # Tier 2, reported separately and NEVER merged into the matched list: the
        # species' own reference or representative genome, for strains whose culture
        # designator NCBI does not carry in either name field. This substitutes a
        # DIFFERENT ISOLATE of the same species. For a strain-specific model that is a
        # real change, not a technicality, so it is a declared fallback with its own
        # count and every row carries substituted_strain=True.
        sp_hits = [rec for rec in allrecs
                   if genus_ok(p["genus"], rec["organism_name"])
                   and sp and epithet_ok(sp, rec["organism_name"])
                   and rec["category"] in ("reference genome", "representative genome")]
        if sp_hits:
            sp_hits.sort(key=lambda r: (CAT_RANK.get(r["category"], 3),
                                        LEVEL_RANK.get(r["assembly_level"], 9),
                                        r["accession"]))
            b = sp_hits[0]
            species_fallback.append({**p, "normalised_designator": tok,
                                     "accession": b["accession"],
                                     "organism_name": b["organism_name"],
                                     "assembly_level": b["assembly_level"],
                                     "category": b["category"],
                                     "ftp_path": b["ftp_path"],
                                     "substituted_strain": True})
        else:
            unmatched.append({**p, "normalised_designator": tok})
        continue
    hits.sort(key=lambda r: (CAT_RANK.get(r["category"], 3),
                             LEVEL_RANK.get(r["assembly_level"], 9),
                             r["accession"]))
    best = hits[0]
    matched.append({**p, "accession": best["accession"],
                    "organism_name": best["organism_name"],
                    "assembly_level": best["assembly_level"],
                    "category": best["category"],
                    "ftp_path": best["ftp_path"],
                    "n_candidates": len(hits)})

print(f"panel strains (pH controls excluded): {len(panel)}")
print(f"matched:   {len(matched)}")
print(f"species-level fallback (DIFFERENT isolate): {len(species_fallback)}")
print(f"unmatched: {len(unmatched)}")
print()
for m in matched:
    print(f"  {m['genus']:<18} {m['species']:<22} {m['strain']:<18} -> "
          f"{m['accession']:<18} {m['assembly_level']:<16} (of {m['n_candidates']})")
print()
for s2 in species_fallback:
    print(f"  FALLBACK  {s2['genus']} {s2['species']} {s2['strain']} -> "
          f"{s2['accession']} ({s2['organism_name']}) -- DIFFERENT ISOLATE")
print()
for u in unmatched:
    print(f"  UNMATCHED {u['genus']} {u['species']} {u['strain']}  "
          f"[normalised: {u['normalised_designator'] or '(empty)'}]")

if OUT:
    json.dump({"n_panel": len(panel), "n_matched": len(matched),
               "n_species_fallback": len(species_fallback),
               "n_unmatched": len(unmatched), "matched": matched,
               "species_fallback": species_fallback,
               "unmatched": unmatched,
               "source_summary": "ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/"
                                 "assembly_summary.txt, filtered by genus"},
              open(OUT, "w"), indent=1)
    print(f"\nwritten: {OUT}")
