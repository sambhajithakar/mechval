"""Endpoint B — MechVal hit@1 on enzyme-family rankings.

Imported by steps/08_score.py. The model is passed IN rather than re-declared here:
step 08 already re-declares step 07's class and the test suite asserts those two agree,
and a third declaration would be a third thing to drift.

Why this module exists, in one paragraph, because the pipeline said the opposite for
ten days. Endpoint B was prespecified on 16 December 2026 as co-primary. Step 08
reported `"status": "NOT COMPUTED"` for it on two grounds: that family labels needed
KofamScan against a host the pipeline cannot reach, and that MechVal v1.2 carried no
ec_number column. The second is fixed by MechVal v1.4. The first is NOT fixed by it,
and this module does not pretend otherwise: **0 of the 226,635 RefSeq protein headers
in the 64-genome panel carry an EC number, and none carries a gene symbol**, so tiers 1
and 2 of PRESPEC.md section 4's matching ladder cannot fire on this corpus at all. What
makes the endpoint computable is the ladder's third tier, "else enzyme-family name,
case-folded", fixed on 16 December before any score existed. Step 08's old claim that a
product-name match was something "nobody prespecified" did not survive reading section 4.

Scoring is delegated to mechval_score.py, unmodified, whose sha256 is pinned in
config.sh. Nothing here computes a hit rate itself.
"""
import csv, gzip, json, os, re

import numpy as np

import mechval_score as ms

__all__ = ["norm", "load_terms", "index_products", "relevant_labels",
           "assemblies_for_organism", "family_levels", "compute"]

MATCH_TIER = "enzyme-family name, case-folded (PRESPEC.md section 4, tier 3)"
WHY_NOT_EC = (
    "0 of 226,635 RefSeq protein headers in the 64-genome panel carry an EC number, and "
    "none carries a gene symbol, so tiers 1 and 2 of the PRESPEC.md section 4 ladder "
    "cannot fire on this corpus. MechVal v1.4 supplies the EC on the benchmark side only."
)


def norm(s):
    """The one normalisation used on both sides of the match.

    Lowercase; drop a leading 'multispecies: '; drop any [bracketed organism]; reduce
    every run of non-alphanumeric characters to a single space; strip. Written once and
    used for product names, for family terms and in the tests, because two
    normalisations that drift apart would change a match without failing anything.

    Brackets NEST in RefSeq organism fields - '[[Ruminococcus] torques]' marks a
    provisional genus - so they are stripped innermost-first until the string stops
    changing. A single pass leaves ' torques' behind, which would split one family's
    label in two and give it two different ranks.
    """
    s = (s or "").lower()
    s = re.sub(r"^multispecies:\s*", "", s)
    while True:
        t = re.sub(r"\[[^\[\]]*\]", " ", s)
        if t == s:
            break
        s = t
    s = re.sub(r"[^a-z0-9]+", " ", s)
    return s.strip()


def load_terms(path):
    """-> {family name: [normalised term, ...]} from MECHVAL-FAMILY-TERMS.json."""
    with open(path, encoding="utf-8") as fh:
        fams = json.load(fh)["families"]
    return {fam: [norm(t) for t in v["terms"]] for fam, v in fams.items()}


def index_products(proteome_dir):
    """-> {assembly: {protein accession: normalised product name}} from the FASTA headers."""
    out = {}
    for f in sorted(os.listdir(proteome_dir)):
        if not f.endswith("_protein.faa.gz"):
            continue
        acc = f[:-len("_protein.faa.gz")]
        d = {}
        with gzip.open(os.path.join(proteome_dir, f), "rt", encoding="utf-8",
                       errors="replace") as fh:
            for line in fh:
                if line.startswith(">"):
                    pid, _, prod = line[1:].rstrip("\n").partition(" ")
                    d[pid] = norm(prod)        # norm strips the [organism] field itself
        out[acc] = d
    return out


def relevant_labels(terms, product_index):
    """Every family label in the panel that this family's terms match.

    A term matches when the normalised term is a substring of the normalised label.
    An empty term list yields an empty set, which makes the row uncoverable rather than
    a miss - the distinction coverage reporting turns on.
    """
    if not terms:
        return set()
    out = set()
    for d in product_index.values():
        for lab in set(d.values()):
            if any(t and t in lab for t in terms):
                out.add(lab)
    return out


def assemblies_for_organism(text, panel):
    """-> (assemblies, how) for PRESPEC.md section 5's strain-matched regime.

    `panel` is [(genus, species, accession), ...]. A species name matches genus+species,
    with the abbreviated genus ('E. lenta') accepted. Failing that, a bare genus matches
    every panel strain of that genus. Vague terms - 'gut flora', 'anaerobes' - match
    nothing, which is exactly what keeps those rows out of the strain-matched regime
    rather than letting them in on a guess.
    """
    t = (text or "").lower()
    hits = set()
    for genus, species, acc in panel:
        if not genus or not species:
            continue
        if f"{genus} {species}" in t or f"{genus[0]}. {species}" in t:
            hits.add(acc)
    if hits:
        return hits, "species"
    for genus, _species, acc in panel:
        if genus and re.search(rf"\b{re.escape(genus)}\b", t):
            hits.add(acc)
    return hits, ("genus" if hits else "none")


def family_levels(model, torch, fp, assemblies, load_embeddings, product_index):
    """Rank distinct family labels by attention.

    A family keeps its BEST position (PRESPEC.md section 4), and across assemblies its
    position is its best rank over them (section 5's pooling rule). Labels sharing a
    best rank form one tied level, which mechval_score resolves in expectation rather
    than by input order.
    """
    best = {}
    for acc in sorted(assemblies):
        ids, emb = load_embeddings(acc)
        with torch.no_grad():
            _, a = model(torch.from_numpy(emb), torch.from_numpy(fp).unsqueeze(0))
        order = np.argsort(-a.numpy(), kind="mergesort")
        prods = product_index.get(acc, {})
        rank, seen = 0, set()
        for i in order:
            lab = prods.get(ids[i])
            if not lab or lab in seen:
                continue
            seen.add(lab)
            rank += 1
            if lab not in best or rank < best[lab]:
                best[lab] = rank
    levels = {}
    for lab, r in best.items():
        levels.setdefault(r, []).append(lab)
    return [sorted(levels[r]) for r in sorted(levels)]


def _drug_key(d):
    return re.sub(r"[^A-Z0-9]+", " ", re.sub(r"\(.*?\)", " ", d.upper())).strip()


def load_structures(tableS2_path, extra_path):
    """-> (deposit index, extra index). The deposit is the model's own SMILES source;
    `extra` covers the MechVal drugs it does not contain. See PRESPEC.md Amendment 4."""
    deposit = {}
    with open(tableS2_path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh, delimiter=";"):
            s, n = (row.get("SMILES") or "").strip(), (row.get("MOLENAME") or "").strip()
            if n and s:
                deposit.setdefault(_drug_key(n), (s, n))
    extra = {}
    if extra_path and os.path.exists(extra_path):
        with open(extra_path, encoding="utf-8") as fh:
            extra = json.load(fh)
    return deposit, extra


def structure_for(row, deposit, extra):
    k = _drug_key(row["drug"])
    if k in deposit:
        s, n = deposit[k]
        return s, f"Zimmermann 2019 deposit, TableS2 SMILES column ({n})"
    e = extra.get(row["row_id"])
    if e and e.get("smiles"):
        return e["smiles"], (f"PubChem CID {e['cid']} ({e['title']}), "
                             f"queried as '{e['query']}'")
    return None, "no structure available from the deposit or from PubChem"


def compute(*, model, torch, fingerprint, mechval_csv, terms_path, product_index,
            panel, load_embeddings, tableS2_path, extra_smiles_path, ks, variant):
    """-> the endpoint_B block of the step 08 report. Every match decision is included."""
    terms = load_terms(terms_path)
    deposit, extra = load_structures(tableS2_path, extra_smiles_path)
    with open(mechval_csv, newline="", encoding="utf-8-sig") as fh:
        rows = [r for r in csv.DictReader(fh) if r["scoreable"] == "yes"]

    rel_cache = {}
    all_assemblies = set(product_index)
    prepared = {"strain_matched": [], "pooled": []}
    decisions = []

    for r in rows:
        fam = r["enzyme_family"]
        if fam not in rel_cache:
            rel_cache[fam] = relevant_labels(terms.get(fam), product_index)
        rel = rel_cache[fam]
        smiles, prov = structure_for(r, deposit, extra)
        fp = fingerprint(smiles) if smiles else None
        strain_asms, how = assemblies_for_organism(r["organism"], panel)
        dec = {"row_id": r["row_id"], "drug": r["drug"], "family": fam,
               "ec_number": r.get("ec_number", ""),
               "match_tier": MATCH_TIER,
               "structure_provenance": prov,
               "has_structure": fp is not None,
               "n_relevant_labels_in_panel": len(rel),
               "relevant_labels": sorted(rel)[:12],
               "organism_field": r["organism"],
               "organism_resolution": how,
               "strain_matched_assemblies": sorted(strain_asms)}
        for regime, asms in (("strain_matched", strain_asms), ("pooled", all_assemblies)):
            levels = ([] if (fp is None or not rel or not asms)
                      else family_levels(model, torch, fp, asms, load_embeddings,
                                         product_index))
            prepared[regime].append({"row_id": r["row_id"], "levels": levels,
                                     "relevant": rel})
            flat = ms.flatten(levels) if levels else []
            pos = [i + 1 for i, x in enumerate(flat) if x in rel]
            dec[f"{regime}_n_candidates"] = len(flat)
            dec[f"{regime}_best_rank"] = min(pos) if pos else None
        decisions.append(dec)

    families = [r["enzyme_family"] for r in rows]
    report = {
        "what": "MechVal hit@1 over the scoreable rows, on rankings of enzyme families",
        "benchmark": os.path.basename(mechval_csv),
        "variant": variant,
        "scorer": "lib/mechval_score.py, unmodified",
        "matching_tier_used": MATCH_TIER,
        "why_not_ec": WHY_NOT_EC,
        "prespecified_threshold": {"hit_at_1": 12 / 29, "as_written": "12/29",
                                   "and_must_exceed": "the leave-one-row-out prior"},
        "regimes": {},
        "per_row": decisions,
    }
    for regime in ("strain_matched", "pooled"):
        scored = ms.score_rows(prepared[regime], ks=tuple(ks))
        cands = [d[f"{regime}_n_candidates"] for d in decisions
                 if d[f"{regime}_n_candidates"]]
        unif = {}
        for k in ks:
            vals = [ms.uniform_null(k, d[f"{regime}_n_candidates"], 1)
                    for d in decisions if d[f"{regime}_n_candidates"]]
            unif[f"k={k}"] = float(np.mean(vals)) if vals else None
        ranks = [d[f"{regime}_best_rank"] for d in decisions
                 if d[f"{regime}_best_rank"]]
        report["regimes"][regime] = {
            "n_rows": scored["n_rows"],
            "n_with_a_prediction": scored["n_scored"],
            "n_missing_prediction": scored["n_missing"],
            "coverage": scored["coverage"],
            "by_k": scored["by_k"],
            "uniform_null_mean_per_row": unif,
            "constant_ranker_insample": ms.constant_ranker_insample(families, tuple(ks)),
            "constant_ranker_loo": ms.constant_ranker_loo(families, tuple(ks)),
            "permutation_null_constant": ms.permutation_null_constant(families, tuple(ks)),
            "median_candidates": float(np.median(cands)) if cands else None,
            # Reported beside every zero on purpose: "zero" and "zero, and the true
            # family sits around rank 3,000 of 17,800" are different findings, and
            # a hit rate alone cannot tell them apart.
            "best_rank_distribution": {
                "n": len(ranks),
                "min": min(ranks) if ranks else None,
                "median": float(np.median(ranks)) if ranks else None,
                "max": max(ranks) if ranks else None,
            },
        }
    return report
