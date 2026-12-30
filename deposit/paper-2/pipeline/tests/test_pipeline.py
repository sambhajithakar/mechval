#!/usr/bin/env python3
"""Tests that fail the Paper 2 build. python3 -I, no dependencies.

These are not unit tests of library code; Paper 1's scorer has its own suite and this
build verifies its hash instead. These check the things that would quietly corrupt a
result: a count that drifted from the published figure, a reference row mapped to an
accession that is not in the proteome it claims, a null that is impossible, a strain
substitution that has lost its flag.

Every test names what it protects against in its docstring, because a test whose
purpose nobody remembers gets deleted the first time it is inconvenient.
"""
import gzip, json, os, sys, unittest

P2_ROOT = os.environ["P2_ROOT"]
PROJ_DATA = os.environ["PROJ_DATA"]
sys.path.insert(0, os.environ["LIB"])


# The four panel strains that collapse onto GCF_000025985.1. Named here, once, so
# the tests and step 07 cannot disagree about which strains were dropped.
COLLAPSED = ["NCTC9343", "3397 T10", "HMW610", "ATCC43859"]


def load(name):
    path = os.path.join(P2_ROOT, name)
    if not os.path.exists(path):
        raise unittest.SkipTest(f"{name} not produced yet")
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


class TestDepletionMatrix(unittest.TestCase):
    """Guards the published figures. If the deposit is revised and the drug or strain
    count moves, every row count in the manuscript is wrong and the build must stop."""

    def setUp(self):
        self.d = load("DATA-COUNTS.json")

    def test_drug_count_matches_the_paper(self):
        self.assertEqual(self.d["n_drugs"], 271)

    def test_strain_count_matches_the_paper(self):
        self.assertEqual(self.d["n_strain_blocks"], 76)
        self.assertEqual(self.d["n_ph_control_blocks"], 4)

    def test_grid_is_complete(self):
        self.assertEqual(self.d["grid_cells_drugs_x_strains"], 20596)
        self.assertEqual(self.d["depletion_call"]["pairs_with_missing_values"], 0)
        self.assertEqual(self.d["depletion_call"]["scoreable_pairs"], 20596)

    def test_depletion_rule_is_declared_as_ours(self):
        """The 2,201 figure is only meaningful with its rule attached. If the rule
        stops being recorded, the number becomes an orphan and will be misquoted."""
        self.assertIn("declared_by", self.d["depletion_call"])
        self.assertIn("not the original authors",
                      self.d["depletion_call"]["declared_by"])
        self.assertIn("FDR", self.d["depletion_call"]["rule"])

    def test_depleted_fraction_is_plausible(self):
        f = self.d["depletion_call"]["depleted_fraction"]
        self.assertTrue(0.01 < f < 0.5, f"depleted fraction {f} is not credible")


class TestStrainMap(unittest.TestCase):
    """Guards against a substituted isolate being passed off as the real strain, and
    against the duplicate-genome artefact silently entering training."""

    def setUp(self):
        self.m = load("STRAIN-ASSEMBLY-MAP.json")

    def test_panel_size(self):
        self.assertEqual(self.m["n_panel"], 76)

    def test_every_fallback_is_flagged(self):
        for row in self.m.get("species_fallback", []):
            self.assertTrue(row.get("substituted_strain") is True,
                            f"{row['strain']} is a substituted isolate without a flag")

    def test_no_fallback_leaked_into_matched(self):
        for row in self.m["matched"]:
            self.assertNotIn("substituted_strain", row)

    def test_duplicate_assemblies_are_visible(self):
        """Four B. fragilis panel strains resolve to one genome. That is allowed to be
        true, but it must stay visible: if this count changes without anyone noticing,
        identical bacterial input gets fed in under different labels."""
        from collections import Counter
        accs = Counter(r["accession"]
                       for r in self.m["matched"] + self.m.get("species_fallback", []))
        dupes = {a: c for a, c in accs.items() if c > 1}
        self.assertEqual(dupes, {"GCF_000025985.1": 4},
                         f"the set of reused assemblies changed: {dupes}. Check which "
                         f"panel strains now share a genome before training anything.")


class TestReferenceSet(unittest.TestCase):
    """Guards the reference set a score is computed against — the one place where an
    error turns into a published number."""

    def setUp(self):
        self.r = load("REFERENCE-GOF.json")
        self.counts = load("PROTEOME-COUNTS.json")

    def test_source_table_totals_are_unchanged(self):
        self.assertEqual(self.r["n_gene_products_in_table"], 30)
        self.assertEqual(self.r["n_positive_pairs_in_table"], 89)

    def test_resolved_pairs_do_not_exceed_the_source(self):
        self.assertLessEqual(self.r["n_pairs_resolved"],
                             self.r["n_positive_pairs_in_table"])

    def test_every_pair_names_an_assembly_we_actually_have(self):
        for p in self.r["pairs"]:
            self.assertIn(p["assembly"], self.counts["per_assembly"],
                          f"{p['drug']} points at assembly {p['assembly']}, which has "
                          f"no proteome")

    def test_every_accession_is_in_its_proteome(self):
        """A reference row whose protein is not in the proteome it names can never be
        hit, so it would silently depress every score computed on this endpoint."""
        by_asm = {}
        for p in self.r["pairs"]:
            by_asm.setdefault(p["assembly"], set()).add(p["protein_accession"])
        for asm, accs in by_asm.items():
            path = os.path.join(PROJ_DATA, "proteomes", f"{asm}_protein.faa.gz")
            if not os.path.exists(path):
                self.fail(f"proteome missing for {asm}")
            with gzip.open(path, "rt", errors="replace") as fh:
                have = {l[1:].split()[0] for l in fh if l.startswith(">")}
            missing = accs - have
            self.assertFalse(missing,
                             f"{asm}: {sorted(missing)[:5]} not in its own proteome")

    def test_the_weaker_evidence_claim_is_recorded(self):
        """A gain-of-function result is not a native-catalysis result. If that sentence
        goes missing from the artefact, it will go missing from the paper."""
        self.assertIn("sufficient", self.r["what_the_evidence_is"])
        self.assertEqual(self.r["evidence_units"], 1)

    def test_unresolved_rows_carry_a_reason(self):
        for u in self.r.get("unresolved", []):
            self.assertTrue(u.get("reason"), f"{u['locus_tag_2019']} has no reason")


class TestNulls(unittest.TestCase):
    """Guards against an impossible or flattering null reaching a results table."""

    def setUp(self):
        self.n = load("NULLS.json")

    def test_nulls_are_probabilities(self):
        for endpoint in ("mechval_v1_2", "zimmermann_s13"):
            for k, v in self.n[endpoint]["uniform_null_per_row_mean"].items():
                self.assertTrue(0.0 <= v <= 1.0, f"{endpoint} k={k} uniform null {v}")

    def test_nulls_increase_with_k(self):
        for endpoint in ("mechval_v1_2", "zimmermann_s13"):
            vals = [self.n[endpoint]["uniform_null_per_row_mean"][k]
                    for k in sorted(self.n[endpoint]["uniform_null_per_row_mean"],
                                    key=lambda x: int(x))]
            self.assertEqual(vals, sorted(vals), f"{endpoint}: null not monotone in k")

    def test_constant_ranker_beats_uniform_on_mechval(self):
        """Paper 1's central point about nulls: on a concentrated reference set the
        fixed guess, not k/n, is the binding baseline. If this ever inverts, the
        reference set changed shape and the power analysis must be redone."""
        mv = self.n["mechval_v1_2"]
        const1 = mv["constant_ranker_insample"]["by_k"]["k=1"]["hit_at_k"]
        unif1 = mv["uniform_null_per_row_mean"]["1"]
        self.assertGreater(const1, unif1)

    def test_protein_endpoint_uniform_null_is_tiny(self):
        """One right protein in a few thousand. If this is not small, the candidate set
        has been narrowed somewhere without that narrowing being declared."""
        u = self.n["zimmermann_s13"]["uniform_null_per_row_mean"]["1"]
        self.assertLess(u, 0.01)

    def test_candidate_sets_are_whole_proteomes(self):
        g = self.n["zimmermann_s13"]
        self.assertGreater(g["candidates_min"], 1000)
        self.assertTrue(any("NOT COMPUTED" in c for c in g["caveats"]),
                        "the unfiltered-candidate caveat has gone missing")



class TestSharedReaders(unittest.TestCase):
    """Steps 01b, 02, 07 and 08 must join the SAME rows. Two parsers that drift apart
    would change a bag count without failing anything, so the parsing lives in
    lib/pipeline_io.py and these tests hold it to the published figures."""

    @classmethod
    def setUpClass(cls):
        from pipeline_io import load_depletion, load_strain_map, norm
        cls.norm = staticmethod(norm)
        t3 = os.path.join(PROJ_DATA, "zimmermann2019", "TableS3_drug_fold_changes.csv")
        if not os.path.exists(t3):
            raise unittest.SkipTest("TableS3 not fetched yet")
        cls.labels = load_depletion(t3, 0.05, 20.0)
        cls.smap, cls.dropped = load_strain_map(
            os.path.join(P2_ROOT, "STRAIN-ASSEMBLY-MAP.json"), COLLAPSED)

    def test_label_grid_matches_the_counted_grid(self):
        self.assertEqual(len(self.labels), 20596)
        self.assertEqual(sum(self.labels.values()), 2201)

    def test_collapsed_strains_are_dropped_not_merged(self):
        """Four B. fragilis panel strains resolve onto GCF_000025985.1. Feeding identical
        bacterial input four different depletion labels is a leak of our own making."""
        self.assertTrue(self.dropped, "no collapsed strain was dropped")
        for name in self.dropped:
            self.assertNotIn(self.norm(name), self.smap)

    def test_one_assembly_is_never_claimed_by_two_strains(self):
        seen = {}
        for name, acc in self.smap.items():
            self.assertNotIn(acc, seen,
                             f"{acc} is claimed by both {seen.get(acc)} and {name}")
            seen[acc] = name

    def test_every_label_strain_either_joins_or_is_accounted_for(self):
        """9 panel entries never matched RefSeq and 3 are the dropped duplicates. If this
        number moves, a strain has silently joined or left the training set."""
        names = {k[1] for k in self.labels}
        unjoined = sorted(n for n in names if self.norm(n) not in self.smap)
        self.assertEqual(len(unjoined), 12, unjoined)


class TestModelDeclarationsAgree(unittest.TestCase):
    """Step 08 re-declares the model class because step 07 is a script, not a module.
    If the two declarations drift, step 08 would load step 07's weights into a different
    architecture and report ITS attention as the model's. That must fail the build."""

    def _body(self, path):
        """The class stripped of comments and docstrings, as an abstract syntax tree
        dump. Comparing the text would fail on a reflowed comment; comparing the tree
        fails only when the architecture really differs."""
        import ast
        with open(path, encoding="utf-8") as fh:
            tree = ast.parse(fh.read())
        for node in tree.body:
            if isinstance(node, ast.ClassDef) and node.name == "DrugConditionedMIL":
                for n in ast.walk(node):
                    if (isinstance(n, (ast.FunctionDef, ast.ClassDef))
                            and n.body and isinstance(n.body[0], ast.Expr)
                            and isinstance(n.body[0].value, ast.Constant)
                            and isinstance(n.body[0].value.value, str)):
                        n.body.pop(0)
                return ast.dump(node)
        self.fail(f"DrugConditionedMIL is not declared in {path}")

    def test_the_two_declarations_are_identical(self):
        steps = os.environ["STEPS"]
        self.assertEqual(self._body(os.path.join(steps, "07_train_mil.py")),
                         self._body(os.path.join(steps, "08_score.py")))


class TestStage06Inputs(unittest.TestCase):
    """The embedding job runs off this machine. What it reads must be exactly what the
    local steps counted, and it must come from a host this project already uses."""

    def setUp(self):
        d = os.path.join(os.environ["WORK"], "hf_job")
        for f in ("assemblies.json", "INVOCATION.json"):
            if not os.path.exists(os.path.join(d, f)):
                raise unittest.SkipTest("step 06 has not been prepared yet")
        with open(os.path.join(d, "assemblies.json")) as fh:
            self.asm = json.load(fh)
        with open(os.path.join(d, "INVOCATION.json")) as fh:
            self.inv = json.load(fh)

    def test_assembly_set_matches_the_proteomes_fetched_here(self):
        counts = load("PROTEOME-COUNTS.json")
        self.assertEqual(sorted(self.asm), sorted(counts["per_assembly"]))

    def test_every_source_is_the_ncbi_mirror_this_project_already_uses(self):
        for acc, url in self.asm.items():
            self.assertTrue(url.startswith("https://ftp.ncbi.nlm.nih.gov/genomes/all/"),
                            f"{acc}: {url}")
            self.assertIn(acc, url)

    def test_the_recorded_checksum_is_the_file_on_disk(self):
        import hashlib
        path = os.path.join(os.environ["WORK"], "hf_job", "assemblies.json")
        with open(path, "rb") as fh:
            got = hashlib.sha256(fh.read()).hexdigest()
        self.assertEqual(
            got, self.inv["verified_before_submission"]["assemblies_json_sha256"])


class TestPermutationNullFormula(unittest.TestCase):
    """Step 08's permutation null is a hypergeometric tail written out as a product.
    A sign or an off-by-one there would silently set the bar at the wrong height."""

    def p_hit(self, n, m, k):
        p = 1.0
        for i in range(min(k, n - m)):
            p *= (n - m - i) / (n - i)
        return 1 - p

    def test_single_true_protein_reduces_to_k_over_n(self):
        for n in (10, 100, 4645):
            for k in (1, 3, 5):
                self.assertAlmostEqual(self.p_hit(n, 1, k), k / n, places=12)

    def test_more_true_proteins_can_only_raise_the_null(self):
        for k in (1, 3, 5):
            self.assertGreater(self.p_hit(1000, 8, k), self.p_hit(1000, 1, k))

    def test_null_is_a_probability(self):
        for n, m, k in ((2037, 9, 5), (4645, 1, 1), (50, 40, 5)):
            v = self.p_hit(n, m, k)
            self.assertGreaterEqual(v, 0.0)
            self.assertLessEqual(v, 1.0)


def _endpoint_b():
    try:
        import endpoint_b
    except ImportError as e:                       # numpy absent, or lib not on the path
        raise unittest.SkipTest(f"endpoint_b not importable: {e}")
    return endpoint_b


def _terms_path():
    p = os.path.join(os.environ["STEPS"], "MECHVAL-FAMILY-TERMS.json")
    if not os.path.exists(p):
        raise unittest.SkipTest("MECHVAL-FAMILY-TERMS.json not present")
    return p


def _mechval():
    p = os.environ.get("MECHVAL_CSV", "")
    if not p or not os.path.exists(p):
        raise unittest.SkipTest("MECHVAL_CSV not supplied to this run")
    import csv
    with open(p, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


class TestEndpointBIsNoLongerDisclaimed(unittest.TestCase):
    """Until 28 December 2026 step 08 hard-coded endpoint B as NOT COMPUTED, and gave as
    one reason that a product-name match was something 'nobody prespecified'. PRESPEC.md
    section 4 had prespecified exactly that as its third matching tier on 16 December.
    A false claim in the pipeline source is worse than a missing number, so these two
    assertions exist to stop it coming back."""

    def _source(self, strip_comments=False):
        path = os.path.join(os.environ["STEPS"], "08_score.py")
        if not strip_comments:
            with open(path, encoding="utf-8") as fh:
                return fh.read()
        # The history of the mistake is allowed to stay in a comment; what must not
        # survive is the claim itself, in code or in a string the step emits.
        import io, tokenize
        with open(path, "rb") as fh:
            toks = [t for t in tokenize.tokenize(io.BytesIO(fh.read()).readline)
                    if t.type != tokenize.COMMENT]
        return "\n".join(t.string for t in toks)

    def test_the_claim_that_nobody_prespecified_the_match_is_gone(self):
        self.assertNotIn("nobody prespecified", self._source(strip_comments=True))

    def test_endpoint_b_is_not_unconditionally_not_computed(self):
        src = self._source()
        self.assertIn("endpoint_b.compute", src)
        # The only NOT COMPUTED left must be the narrow, conditional
        # "NOT COMPUTED IN THIS RUN", which claims an input was missing from one run
        # rather than that the endpoint cannot be computed at all.
        self.assertNotIn('"status": "NOT COMPUTED",', src)
        self.assertIn('"status": "NOT COMPUTED IN THIS RUN"', src)


class TestEndpointBDoesNotRedeclareTheModel(unittest.TestCase):
    """Steps 07 and 08 each declare DrugConditionedMIL and a test above asserts they
    agree. lib/endpoint_b.py takes the model as an argument instead of declaring a third
    copy. A third declaration would be a third thing to drift out of step with the
    weights, and the agreement test above only compares two files."""

    def test_no_model_class_in_the_library_module(self):
        import ast
        path = os.path.join(os.environ["LIB"], "endpoint_b.py")
        if not os.path.exists(path):
            raise unittest.SkipTest("endpoint_b.py not present")
        with open(path, encoding="utf-8") as fh:
            tree = ast.parse(fh.read())
        names = [n.name for n in tree.body if isinstance(n, ast.ClassDef)]
        self.assertNotIn("DrugConditionedMIL", names)


class TestEndpointBNormalisation(unittest.TestCase):
    """Both sides of the family match are normalised by one function. If product names
    and family terms were normalised differently, a match would change without any test
    failing."""

    def setUp(self):
        self.norm = _endpoint_b().norm

    def test_case_and_punctuation_are_folded(self):
        self.assertEqual(self.norm("Beta-Glucuronidase"), "beta glucuronidase")
        self.assertEqual(self.norm("beta-D-glucuronidase/beta-L-arabinofuranosidase"),
                         "beta d glucuronidase beta l arabinofuranosidase")

    def test_multispecies_prefix_is_dropped(self):
        self.assertEqual(self.norm("MULTISPECIES: nitroreductase family protein"),
                         "nitroreductase family protein")

    def test_bracketed_organism_is_dropped(self):
        self.assertEqual(self.norm("thiolase family protein [[Ruminococcus] torques]"),
                         "thiolase family protein")

    def test_normalisation_is_idempotent(self):
        for s in ("MULTISPECIES: beta-glucosidase BglX", "6-phospho-beta-glucosidase"):
            self.assertEqual(self.norm(self.norm(s)), self.norm(s))


class TestEndpointBFamilyMatching(unittest.TestCase):
    """The matching rules decide which proteins count as the true family. Two of them
    were chosen AGAINST the model and both must stay that way: a reader's first
    suspicion of a zero is that the matching was rigged to produce it."""

    def setUp(self):
        self.eb = _endpoint_b()
        self.terms = self.eb.load_terms(_terms_path())

    def _match(self, family, product_name):
        index = {"X": {"p1": self.eb.norm(product_name)}}
        return bool(self.eb.relevant_labels(self.terms.get(family), index))

    def test_beta_glucuronidase_excludes_the_alpha_enzyme(self):
        fam = "beta-glucuronidase (GUS)"
        self.assertTrue(self._match(fam, "beta-glucuronidase LacZ4"))
        self.assertTrue(self._match(fam, "beta-D-glucuronidase/beta-L-arabinofuranosidase"))
        self.assertFalse(self._match(fam, "alpha-glucuronidase"))

    def test_beta_glucosidase_excludes_the_alpha_enzyme(self):
        fam = "beta-glucosidase"
        self.assertTrue(self._match(fam, "beta-glucosidase BglX"))
        self.assertFalse(self._match(fam, "alpha-glucosidase"))

    def test_the_generic_gnat_term_is_not_admitted_for_the_5asa_row(self):
        """GNAT family N-acetyltransferase covers 1,105 proteins across the panel.
        Admitting it would make a hit near-certain for a large non-specific family the
        row does not name. The exclusion makes a hit HARDER and must not be relaxed."""
        fam = "thiolase / acyl-CoA N-acyltransferase (5-ASA N-acetyltransferase)"
        self.assertTrue(self._match(fam, "thiolase family protein"))
        self.assertFalse(self._match(fam, "GNAT family N-acetyltransferase"))

    def test_purine_nucleoside_phosphorylase_is_excluded(self):
        fam = "pyrimidine nucleoside phosphorylase"
        self.assertTrue(self._match(fam, "pyrimidine-nucleoside phosphorylase"))
        self.assertTrue(self._match(fam, "thymidine phosphorylase"))
        self.assertFalse(self._match(fam, "purine-nucleoside phosphorylase"))

    def test_the_three_uncoverable_families_match_nothing_plausible(self):
        """Cgr, Dadh and triazine hydrolase match no protein in the panel. Those rows
        are uncoverable, and coverage reporting depends on them staying that way rather
        than being quietly matched to something approximate."""
        for fam, decoy in (("cardiac glycoside reductase (Cgr)", "FAD-dependent oxidoreductase"),
                           ("dopamine dehydroxylase (Dadh)", "molybdopterin-dependent oxidoreductase"),
                           ("triazine hydrolase", "amidohydrolase family protein")):
            self.assertFalse(self._match(fam, decoy), fam)

    def test_every_scoreable_family_has_a_rule(self):
        rows = _mechval()
        for r in rows:
            if r["scoreable"] == "yes":
                self.assertIn(r["enzyme_family"], self.terms,
                              f"row {r['row_id']} has no entry in MECHVAL-FAMILY-TERMS.json")


class TestEndpointBRanking(unittest.TestCase):
    """PRESPEC.md section 4 says a family keeps its BEST position and section 5 says a
    pooled family's position is its best rank across strains. Getting either backwards
    would change every hit@k without failing anything else."""

    def setUp(self):
        self.eb = _endpoint_b()

    def test_a_family_keeps_its_best_position_within_one_assembly(self):
        import numpy as np

        # three proteins; the middle one has the highest attention
        def model(x, d):
            return None, _Arr(np.array([0.1, 0.7, 0.2]))

        index = {"A": {"p1": "alpha enzyme", "p2": "beta enzyme", "p3": "alpha enzyme"}}

        def load(acc):
            return (["p1", "p2", "p3"], np.zeros((3, 4), dtype=np.float32))

        levels = self.eb.family_levels(model, _FakeTorch, np.zeros(4, dtype=np.float32),
                                       {"A"}, load, index)
        self.assertEqual(levels, [["beta enzyme"], ["alpha enzyme"]])

    def test_pooling_takes_the_best_rank_across_assemblies(self):
        import numpy as np

        attn = {"A": np.array([0.9, 0.1]), "B": np.array([0.1, 0.9])}
        state = {}

        def model(x, d):
            return None, _Arr(attn[state["acc"]])

        index = {"A": {"p1": "fam one", "p2": "fam two"},
                 "B": {"p1": "fam one", "p2": "fam two"}}

        def load(acc):
            state["acc"] = acc
            return (["p1", "p2"], np.zeros((2, 4), dtype=np.float32))

        levels = self.eb.family_levels(model, _FakeTorch, np.zeros(4, dtype=np.float32),
                                       {"A", "B"}, load, index)
        # each family is ranked 1 in one assembly, so both hold best rank 1 and tie
        self.assertEqual(levels, [["fam one", "fam two"]])


class _Arr:
    """Stands in for a torch tensor. family_levels calls .unsqueeze(0) on the
    fingerprint and .numpy() on the attention, and nothing else."""

    def __init__(self, a):
        self._a = a

    def numpy(self):
        return self._a

    def unsqueeze(self, _dim):
        return self


class _FakeTorch:
    @staticmethod
    def from_numpy(x):
        return _Arr(x)

    class no_grad:
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False


class TestEndpointBOrganismResolution(unittest.TestCase):
    """PRESPEC.md section 5 splits the rows by whether they name an organism in the
    panel. A vague organism field must resolve to NOTHING: letting 'gut flora' match the
    whole panel would silently turn the strain-matched regime into the pooled one."""

    def setUp(self):
        self.eb = _endpoint_b()
        d = load("STRAIN-ASSEMBLY-MAP.json")
        self.panel = [((x.get("genus") or "").lower(), (x.get("species") or "").lower(),
                       x["accession"])
                      for x in d["matched"] + d.get("species_fallback", [])
                      if x.get("accession")]

    def test_vague_organism_fields_resolve_to_nothing(self):
        for text in ("Gut flora", "Anaerobes", "Gut bacteria", "Colonic anaerobes", ""):
            hits, how = self.eb.assemblies_for_organism(text, self.panel)
            self.assertEqual(how, "none", text)
            self.assertEqual(hits, set(), text)

    def test_an_abbreviated_genus_still_resolves(self):
        full, _ = self.eb.assemblies_for_organism("Eggerthella lenta", self.panel)
        abbrev, _ = self.eb.assemblies_for_organism("E. lenta", self.panel)
        if not full:
            raise unittest.SkipTest("Eggerthella lenta is not in this panel")
        self.assertEqual(full, abbrev)


class TestMechValVersionInUse(unittest.TestCase):
    """The benchmark is frozen per release. If a row count or the scoreable count moves,
    the 12/29 threshold no longer means what PRESPEC.md section 1 says it means."""

    def setUp(self):
        self.rows = _mechval()

    def test_row_and_scoreable_counts_are_unchanged(self):
        self.assertEqual(len(self.rows), 31)
        self.assertEqual(sum(1 for r in self.rows if r["scoreable"] == "yes"), 29)

    def test_the_ec_columns_exist_and_are_well_formed(self):
        import re
        for r in self.rows:
            self.assertIn("ec_number", r)
            ec = (r["ec_number"] or "").strip()
            if ec:
                self.assertRegex(ec, r"^\d+\.\d+\.\d+\.[\dB\-]+$",
                                 f"row {r['row_id']}: {ec!r}")
                self.assertTrue(r["ec_basis"].strip(),
                                f"row {r['row_id']} has an EC with no recorded basis")

    def test_every_row_records_why_it_has_no_ec(self):
        """An empty EC must be a decision with a reason, not an omission."""
        for r in self.rows:
            if not (r["ec_number"] or "").strip():
                self.assertTrue((r["ec_note"] or "").strip(),
                                f"row {r['row_id']} has no EC and no note saying why")

    def test_the_grading_columns_survived_the_version_bump(self):
        for col in ("confidence_grade", "reaction_grade", "enzyme_grade",
                    "host_outcome_grade", "source_access", "adjudication"):
            self.assertIn(col, self.rows[0], f"{col} was lost")


if __name__ == "__main__":
    unittest.main(verbosity=2)
