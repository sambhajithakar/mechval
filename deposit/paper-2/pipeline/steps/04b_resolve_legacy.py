#!/usr/bin/env python3
"""Step 04b — recover the Table S13 rows whose locus tags are in retired assemblies.

Step 04 resolves 55 of the 89 positive pairs. The 34 it cannot reach belong to 13 gene
products carrying BACDOR_ and COLAER_ locus tags with ZP_ protein accessions. Those
accessions were retired by NCBI, and the current RefSeq assemblies for the two
organisms do not carry the historical tags in their feature tables, so there is nothing
for step 04 to join against. The tags live in the ORIGINAL WGS assemblies, which are
still served from GenBank:

    BACDOR_  ->  GCA_000156075.1  Phocaeicola dorei DSM 17855, 2008-10-09, Scaffold
    COLAER_  ->  GCA_000169035.1  Collinsella aerofaciens ATCC 25986, 2007-05-07, Contig

Both were located in ftp.ncbi.nlm.nih.gov/genomes/genbank/bacteria/assembly_summary.txt
by strain designator; neither accession is guessed.

Resolution is by **exact amino-acid sequence identity**, which is the only link that
survives a reannotation:

    old locus tag -> legacy feature table -> legacy protein accession -> sequence
    -> exact match in the current proteome -> current accession

A sequence that does not match exactly is reported as unresolved with the reason, not
mapped to its closest neighbour. Near-identity would be a judgement call, and a
reference set is the wrong place to make one silently.

Run: python3 -I 04b_resolve_legacy.py
"""
import gzip, json, os, re, subprocess, sys

P2_ROOT = os.environ["P2_ROOT"]
PROJ_DATA = os.environ["PROJ_DATA"]
SCRATCH = os.environ.get("SCRATCH", "/tmp/paper2-scratch")
LEGACY_DIR = os.path.join(SCRATCH, "legacy_assemblies")
os.makedirs(LEGACY_DIR, exist_ok=True)

# prefix -> (legacy GenBank assembly basename, ftp dir, current RefSeq assembly)
LEGACY = {
    "BACDOR": ("GCA_000156075.1_ASM15607v1",
               "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/156/075/GCA_000156075.1_ASM15607v1",
               "GCF_013009555.1"),
    "COLAER": ("GCA_000169035.1_ASM16903v1",
               "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/169/035/GCA_000169035.1_ASM16903v1",
               "GCF_010509075.1"),
}

ref = json.load(open(os.path.join(P2_ROOT, "REFERENCE-GOF.json")))
unresolved = ref.get("unresolved", [])
if not unresolved:
    print("nothing unresolved; step 04b has no work")
    sys.exit(0)


def fetch(url, dst, min_bytes=1000):
    if os.path.exists(dst) and os.path.getsize(dst) > min_bytes:
        return "cached"
    r = subprocess.run(["curl", "-sS", "--max-time", "180", "-o", dst,
                        "-w", "%{http_code}", url], capture_output=True, text=True)
    code = (r.stdout or "").strip()[-3:]
    if code == "200" and os.path.getsize(dst) > min_bytes:
        return "ok"
    if os.path.exists(dst):
        os.remove(dst)
    return f"http {code or 'error'}"


def read_fasta(path):
    seqs, acc, buf = {}, None, []
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if acc:
                    seqs[acc] = "".join(buf)
                acc, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if acc:
        seqs[acc] = "".join(buf)
    return seqs


# --- fetch the legacy assemblies ---------------------------------------------
for prefix, (base, ftp, _) in LEGACY.items():
    for suffix in ("_protein.faa.gz", "_feature_table.txt.gz"):
        dst = os.path.join(LEGACY_DIR, base + suffix)
        st = fetch(f"{ftp}/{base}{suffix}", dst)
        if st not in ("ok", "cached"):
            sys.exit(f"FAIL: could not fetch {base}{suffix}: {st}")
    print(f"legacy assembly ready for {prefix}: {base}")

# --- build old locus tag -> legacy protein accession ---------------------------
legacy_tag_to_acc, legacy_product = {}, {}
for prefix, (base, _, _) in LEGACY.items():
    ft = os.path.join(LEGACY_DIR, base + "_feature_table.txt.gz")
    with gzip.open(ft, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 17 or f[0] != "CDS" or not f[10]:
                continue
            legacy_tag_to_acc[f[16].strip()] = (prefix, f[10])
            legacy_product[f[10]] = f[13]
print(f"legacy CDS locus tags indexed: {len(legacy_tag_to_acc)}")

legacy_seqs = {}
for prefix, (base, _, _) in LEGACY.items():
    legacy_seqs[prefix] = read_fasta(os.path.join(LEGACY_DIR, base + "_protein.faa.gz"))

# --- index the current proteomes by sequence ----------------------------------
current_by_seq = {}
for prefix, (_, _, cur_asm) in LEGACY.items():
    path = os.path.join(PROJ_DATA, "proteomes", f"{cur_asm}_protein.faa.gz")
    if not os.path.exists(path):
        sys.exit(f"FAIL: current proteome missing: {path}. Run step 03 first.")
    for acc, seq in read_fasta(path).items():
        current_by_seq.setdefault(seq, []).append((cur_asm, acc))
print(f"current proteome sequences indexed: {len(current_by_seq)}")

# product names for the current accessions, from the current feature tables
cur_product = {}
for prefix, (_, _, cur_asm) in LEGACY.items():
    ft = os.path.join(PROJ_DATA, "feature_tables", f"{cur_asm}_feature_table.txt.gz")
    if os.path.exists(ft):
        with gzip.open(ft, "rt", errors="replace") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) > 13 and f[0] == "CDS" and f[10]:
                    cur_product[f[10]] = f[13]

# --- resolve -------------------------------------------------------------------
recovered, still_unresolved = [], []
for g in unresolved:
    tag = g["locus_tag_2019"]
    entry = legacy_tag_to_acc.get(tag)
    if not entry:
        still_unresolved.append({**g, "reason": "locus tag not present in the legacy "
                                                "assembly's feature table either"})
        continue
    prefix, legacy_acc = entry
    seq = legacy_seqs[prefix].get(legacy_acc)
    if not seq:
        still_unresolved.append({**g, "reason": f"legacy accession {legacy_acc} has no "
                                                f"sequence in the legacy proteome"})
        continue
    hits = current_by_seq.get(seq, [])
    if len(hits) != 1:
        still_unresolved.append({**g, "legacy_accession": legacy_acc,
                                 "reason": f"{len(hits)} exact sequence matches in the "
                                           f"current proteome; only a unique exact "
                                           f"match is accepted"})
        continue
    cur_asm, cur_acc = hits[0]
    for drug in g["drugs"]:
        recovered.append({
            "drug": drug,
            "locus_tag_2019": tag,
            "protein_id_2019": g["protein_id_2019"],
            "product_2019": g["product_2019"],
            "assembly": cur_asm,
            "current_locus_tag": "",
            "protein_accession": cur_acc,
            "product_current": cur_product.get(cur_acc, ""),
            "resolved_via": f"exact sequence identity through legacy accession "
                            f"{legacy_acc}",
        })

ref["pairs"] = ref["pairs"] + recovered
ref["unresolved"] = still_unresolved
ref["n_pairs_resolved"] = len(ref["pairs"])
ref["n_gene_products_unresolved"] = len(still_unresolved)
ref["n_distinct_drugs"] = len({p["drug"] for p in ref["pairs"]})
ref["legacy_resolution"] = {
    "assemblies": {k: v[0] for k, v in LEGACY.items()},
    "method": "exact amino-acid sequence identity, unique match only",
    "pairs_recovered": len(recovered),
}
json.dump(ref, open(os.path.join(P2_ROOT, "REFERENCE-GOF.json"), "w"), indent=1)

print(f"recovered pairs: {len(recovered)}")
print(f"total resolved pairs now: {ref['n_pairs_resolved']} of "
      f"{ref['n_positive_pairs_in_table']}")
for u in still_unresolved:
    print(f"  STILL UNRESOLVED {u['locus_tag_2019']}: {u['reason']}")
