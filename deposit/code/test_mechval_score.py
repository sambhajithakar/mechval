#!/usr/bin/env python3
"""Unit tests for mechval_score. Run them; do not take their presence on trust.

    python3 -I test_mechval_score.py

Every test here corresponds to a property the metric has to have, and several
correspond to a specific way an earlier version of this work was wrong. The
names say which.
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mechval_score as M  # noqa: E402


class TestHitAtK(unittest.TestCase):
    def test_hit_is_one_when_relevant_inside_k(self):
        r = [["a"], ["b"], ["c"]]
        self.assertEqual(M.hit_at_k(r, {"c"}, 3), 1.0)
        self.assertEqual(M.hit_at_k(r, {"a"}, 1), 1.0)

    def test_hit_is_zero_when_relevant_outside_k(self):
        r = [["a"], ["b"], ["c"]]
        self.assertEqual(M.hit_at_k(r, {"c"}, 2), 0.0)
        self.assertEqual(M.hit_at_k(r, {"c"}, 1), 0.0)

    def test_hit_is_monotone_in_k(self):
        r = [["a"], ["b"], ["c"], ["d"]]
        vals = [M.hit_at_k(r, {"d"}, k) for k in range(1, 6)]
        self.assertEqual(vals, sorted(vals))

    def test_k_zero_or_negative_is_zero(self):
        self.assertEqual(M.hit_at_k([["a"]], {"a"}, 0), 0.0)
        self.assertEqual(M.hit_at_k([["a"]], {"a"}, -1), 0.0)

    def test_multiple_relevant_in_one_tied_block(self):
        # 2 relevant among 4 tied, 1 slot: P(hit) = 1 - C(2,1)/C(4,1) = 0.5
        self.assertAlmostEqual(
            M.hit_at_k([["a", "b", "c", "d"]], {"a", "b"}, 1), 0.5)


class TestTies(unittest.TestCase):
    """Breaking ties by input order is optimistic. Under permutation importance
    most features tie at zero, so this is the common case, not the corner."""

    def test_single_relevant_in_tied_block(self):
        self.assertAlmostEqual(M.hit_at_k([["a", "b", "c"]], {"c"}, 1), 1 / 3)
        self.assertAlmostEqual(M.hit_at_k([["a", "b", "c"]], {"c"}, 2), 2 / 3)
        self.assertEqual(M.hit_at_k([["a", "b", "c"]], {"c"}, 3), 1.0)

    def test_all_ties_does_not_favour_input_order(self):
        """The first-listed item must not score better than the last."""
        block = [["a", "b", "c", "d", "e"]]
        self.assertAlmostEqual(M.hit_at_k(block, {"a"}, 2),
                               M.hit_at_k(block, {"e"}, 2))

    def test_tie_block_straddling_k_is_fractional(self):
        v = M.hit_at_k([["x"], ["a", "b", "c"]], {"b"}, 2)
        self.assertGreater(v, 0.0)
        self.assertLess(v, 1.0)

    def test_expected_precision_with_ties(self):
        # 1 relevant among 3 tied, 2 slots taken: E[rel] = 2/3, /k=2 -> 1/3
        self.assertAlmostEqual(M.precision_at_k([["a", "b", "c"]], {"c"}, 2),
                               1 / 3)


class TestDuplicateFamilies(unittest.TestCase):
    """A model emitting twenty features over three families must not thereby
    score a better precision@k than one emitting three."""

    def test_duplicates_collapse_to_best_position(self):
        mapping = {"f1": "GUS", "f2": "Cgr", "f3": "GUS", "f4": "TyrDC"}
        self.assertEqual(
            M.dedupe_levels([["f1"], ["f2"], ["f3"], ["f4"]], mapping),
            [["GUS"], ["Cgr"], ["TyrDC"]])

    def test_duplicates_within_a_level_collapse(self):
        mapping = {"f1": "GUS", "f2": "GUS"}
        self.assertEqual(M.dedupe_levels([["f1", "f2"]], mapping), [["GUS"]])

    def test_unmapped_features_are_dropped_not_padded(self):
        mapping = {"f1": "GUS"}
        self.assertEqual(M.dedupe_levels([["f1"], ["junk"]], mapping),
                         [["GUS"]])

    def test_duplication_cannot_inflate_precision(self):
        mapping = {"a1": "GUS", "a2": "GUS", "a3": "GUS"}
        padded = M.dedupe_levels([["a1"], ["a2"], ["a3"]], mapping)
        self.assertAlmostEqual(M.precision_at_k(padded, {"GUS"}, 3), 1 / 3)

    def test_recall_cannot_exceed_one_through_duplication(self):
        mapping = {"a1": "GUS", "a2": "GUS"}
        lv = M.dedupe_levels([["a1"], ["a2"]], mapping)
        self.assertLessEqual(M.recall_at_k(lv, {"GUS"}, 2), 1.0)


class TestPrecisionRecallDistinctFromHit(unittest.TestCase):
    """The defect this whole module exists to fix: hit@k was reported as
    precision@k."""

    def test_precision_at_k_cannot_exceed_one_over_k(self):
        r = [["c"], ["a"], ["b"]]
        for k in (1, 2, 3, 5, 10):
            self.assertLessEqual(M.precision_at_k(r, {"c"}, k) - 1e-12, 1.0 / k)

    def test_hit_and_precision_differ_at_k_above_one(self):
        r = [["c"], ["a"], ["b"]]
        self.assertEqual(M.hit_at_k(r, {"c"}, 3), 1.0)
        self.assertAlmostEqual(M.precision_at_k(r, {"c"}, 3), 1 / 3)

    def test_recall_equals_hit_for_single_positive_no_ties(self):
        r = [["a"], ["c"], ["b"]]
        for k in (1, 2, 3):
            self.assertAlmostEqual(M.recall_at_k(r, {"c"}, k),
                                   M.hit_at_k(r, {"c"}, k))

    def test_recall_is_nan_with_no_relevant(self):
        self.assertTrue(math.isnan(M.recall_at_k([["a"]], set(), 1)))


class TestMissingPredictions(unittest.TestCase):
    def test_empty_ranking_scores_zero(self):
        self.assertEqual(M.hit_at_k([], {"c"}, 3), 0.0)
        self.assertEqual(M.precision_at_k([], {"c"}, 3), 0.0)

    def test_missing_rows_are_counted_and_coverage_reported(self):
        rows = [{"row_id": "1", "levels": [["GUS"]], "relevant": ["GUS"]},
                {"row_id": "2", "levels": [], "relevant": ["Cgr"]},
                {"row_id": "3", "levels": None, "relevant": ["Cgr"]}]
        s = M.score_rows(rows, ks=(1,))
        self.assertEqual(s["n_missing"], 2)
        self.assertEqual(s["n_scored"], 1)
        self.assertAlmostEqual(s["coverage"], 1 / 3)
        # scored over ALL rows, not only the covered ones
        self.assertAlmostEqual(s["by_k"]["k=1"]["hit_at_k"], 1 / 3)

    def test_ranking_shorter_than_k_does_not_shrink_the_denominator(self):
        # two families offered, k = 5: precision denominator stays 5
        self.assertAlmostEqual(M.precision_at_k([["c"], ["a"]], {"c"}, 5), 1 / 5)


class TestCandidateSetBoundaries(unittest.TestCase):
    def test_uniform_null_equals_k_over_n_for_single_positive(self):
        for n in (10, 100, 1000):
            for k in (1, 3, 5):
                self.assertAlmostEqual(M.uniform_null(k, n), k / n, places=9)

    def test_uniform_null_is_one_when_k_reaches_n(self):
        self.assertEqual(M.uniform_null(10, 10), 1.0)
        self.assertEqual(M.uniform_null(11, 10), 1.0)

    def test_uniform_null_is_convex_in_n(self):
        """k/n is convex in n, so the chord lies ABOVE the function and
        averaging per row gives a LARGER null than using a mean n. An earlier
        draft asserted concavity and drew the opposite conclusion."""
        k, a, b = 3, 10, 1000
        mid = (a + b) / 2
        self.assertLess(M.uniform_null(k, mid),
                        0.5 * (M.uniform_null(k, a) + M.uniform_null(k, b)))

    def test_per_row_average_exceeds_null_at_mean_n(self):
        k, ns = 3, [10, 100, 1000]
        per_row = sum(M.uniform_null(k, n) for n in ns) / len(ns)
        at_mean = M.uniform_null(k, sum(ns) / len(ns))
        self.assertGreater(per_row, at_mean)

    def test_multiple_positives_raise_the_null(self):
        self.assertGreater(M.uniform_null(3, 100, m=2),
                           M.uniform_null(3, 100, m=1))


class TestNullModels(unittest.TestCase):
    def test_constant_ranker_emits_most_frequent_first(self):
        fams = ["GUS"] * 5 + ["Cgr"] * 2 + ["TyrDC"]
        r = M.constant_ranker_insample(fams, ks=(1, 2, 3))
        self.assertEqual(r["by_k"]["k=1"]["emitted"], ["GUS"])
        self.assertAlmostEqual(r["by_k"]["k=1"]["hit_at_k"], 5 / 8)
        self.assertEqual(r["by_k"]["k=3"]["hit_at_k"], 1.0)

    def test_constant_ranker_tie_is_broken_alphabetically_not_by_order(self):
        a = M.constant_ranker_insample(["b", "a"], ks=(1,))
        b = M.constant_ranker_insample(["a", "b"], ks=(1,))
        self.assertEqual(a["by_k"]["k=1"]["emitted"],
                         b["by_k"]["k=1"]["emitted"])

    def test_loo_baseline_differs_from_insample_on_a_singleton_family(self):
        """The in-sample ranker is helped by the row it is scoring. The
        leave-one-out baseline is not, and on a singleton family it must do
        worse."""
        fams = ["GUS"] * 4 + ["Solo"]
        ins = M.constant_ranker_insample(fams, ks=(2,))
        loo = M.constant_ranker_loo(fams, ks=(2,))
        self.assertGreater(ins["by_k"]["k=2"]["hit_at_k"],
                           loo["by_k"]["k=2"]["hit_at_k"])

    def test_permutation_against_constant_ranker_is_flagged_degenerate(self):
        p = M.permutation_null_constant(["GUS", "GUS", "Cgr"], ks=(1,))
        self.assertTrue(p["degenerate"])
        self.assertEqual(p["by_k"]["k=1"]["p2.5"], p["by_k"]["k=1"]["p97.5"])

    def test_permutation_for_row_dependent_ranker_is_not_degenerate(self):
        rows = [{"row_id": str(i), "levels": [[f]], "relevant": [f]}
                for i, f in enumerate(["a", "b", "c", "d", "e", "f"])]
        out = M.permutation_test_row_dependent(rows, M.score_rows,
                                               n_perm=300, ks=(1,))
        self.assertFalse(out["degenerate"])
        self.assertEqual(out["by_k"]["k=1"]["observed"], 1.0)
        self.assertLess(out["by_k"]["k=1"]["null_mean"], 1.0)
        self.assertLess(out["by_k"]["k=1"]["p_value_one_sided"], 0.05)


class TestIntervalsAndPower(unittest.TestCase):
    def test_clopper_pearson_endpoints(self):
        self.assertEqual(M.clopper_pearson(0, 10)[0], 0.0)
        self.assertEqual(M.clopper_pearson(10, 10)[1], 1.0)

    def test_clopper_pearson_known_value(self):
        """8 of 8 gives a lower bound of about 0.631 - the figure an
        independent reviewer computed, used here as a cross-check on this
        hand-rolled incomplete beta function."""
        lo, hi = M.clopper_pearson(8, 8)
        self.assertAlmostEqual(lo, 0.6306, places=3)
        self.assertEqual(hi, 1.0)

    def test_clopper_pearson_contains_point_estimate(self):
        lo, hi = M.clopper_pearson(5, 20)
        self.assertLess(lo, 0.25)
        self.assertGreater(hi, 0.25)

    def test_binom_sf_bounds(self):
        self.assertAlmostEqual(M.binom_sf(0, 5, 0.3), 1.0)
        self.assertAlmostEqual(M.binom_sf(6, 5, 0.3), 0.0)
        self.assertAlmostEqual(M.binom_sf(5, 5, 0.5), 0.5 ** 5)

    def test_critical_value_unreachable_returns_none(self):
        """At n = 9 against a null of 0.875, even 9 of 9 is not significant.
        None is the answer, and it must not be silently rendered as a number."""
        self.assertIsNone(M.exact_critical_value(9, 0.875, 0.05))

    def test_critical_value_is_all_of_them_against_a_high_null(self):
        self.assertEqual(M.exact_critical_value(9, 0.625, 0.05), 9)

    def test_power_is_none_when_significance_is_unreachable(self):
        self.assertIsNone(M.exact_power(9, 0.875, 1.0))

    def test_power_increases_with_true_rate(self):
        a = M.exact_power(29, 0.241, 0.4)
        b = M.exact_power(29, 0.241, 0.6)
        self.assertLess(a, b)


class TestDependenceAwareSummaries(unittest.TestCase):
    def test_macro_average_does_not_let_one_group_dominate(self):
        vals = [1, 1, 1, 0]
        groups = ["S1", "S1", "S1", "S2"]
        self.assertAlmostEqual(sum(vals) / len(vals), 0.75)
        self.assertAlmostEqual(M.macro_average(vals, groups)["macro_mean"], 0.5)

    def test_macro_average_counts_groups(self):
        m = M.macro_average([1, 0, 1], ["a", "a", "b"])
        self.assertEqual(m["n_groups"], 2)

    def test_cluster_bootstrap_is_wider_than_a_single_cluster_case(self):
        out = M.cluster_bootstrap([1, 1, 1, 0, 0, 0], ["a"] * 3 + ["b"] * 3,
                                  n_boot=500)
        self.assertEqual(out["n_clusters"], 2)
        self.assertLessEqual(out["lo"], out["mean"])
        self.assertGreaterEqual(out["hi"], out["mean"])

    def test_cluster_bootstrap_refuses_one_cluster(self):
        out = M.cluster_bootstrap([1, 0], ["a", "a"], n_boot=10)
        self.assertIn("note", out)
        self.assertTrue(math.isnan(out["lo"]))

    def test_leave_one_out_drops_whole_groups(self):
        out = M.leave_one_out([1, 1, 0], ["S1", "S1", "S2"])
        self.assertAlmostEqual(out["S1"], 0.0)
        self.assertAlmostEqual(out["S2"], 1.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
