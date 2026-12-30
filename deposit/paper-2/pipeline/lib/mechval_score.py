#!/usr/bin/env python3
"""MechVal scoring: hit@k, precision@k, recall@k, null models and intervals.

Dependency-free. Runs under `python3 -I` with nothing installed.

Five things in here exist because an earlier version of this work got them
wrong, and each is commented where it is implemented.

1. **The metric is hit@k, not precision@k.** With one relevant item per row,
   true precision@k cannot exceed 1/k. Both are computed here, separately, and
   neither is reported under the other's name.
2. **A ranking is a ranking of enzyme FAMILIES, not of features.** A model that
   emits twenty features mapping to three families has a three-deep ranking for
   this metric. Leaving the duplicates in would inflate precision@k and recall@k
   without the model knowing anything more. `dedupe_levels` enforces it.
3. **Ties are resolved by expectation, not by input order.** Under permutation
   importance most features tie at zero; taking the file order is optimistic.
4. **There are two frequency-prior baselines, not one.** The in-sample one is a
   property of the reference set and is not achievable by a predictor that has
   not seen it; the leave-one-row-out one is an honestly estimated predictive
   baseline. They are different numbers and are reported separately.
5. **Rows are not independent.** Several share a single primary source. Every
   interval and test here assumes independence unless it says otherwise, and
   the ones that do not are named.

A ranking is a list of LEVELS. Each level is a list of items that tie with one
another. A flat ranking of three items is [[a], [b], [c]]; a ranking where the
first two tie is [[a, b], [c]].
"""
import math
from collections import Counter

__all__ = [
    "dedupe_levels", "flatten", "hit_at_k", "precision_at_k", "recall_at_k",
    "score_rows", "uniform_null", "constant_ranker_insample",
    "constant_ranker_loo", "permutation_null_constant",
    "permutation_test_row_dependent", "clopper_pearson",
    "binom_sf", "exact_critical_value", "exact_power", "cluster_bootstrap",
    "macro_average", "leave_one_out",
]


# ---------------------------------------------------------------------------
# ranking hygiene
# ---------------------------------------------------------------------------
def dedupe_levels(levels, mapping=None):
    """Collapse a feature ranking to a ranking of distinct enzyme families.

    `mapping` maps a feature to its family; absent, items are already families.
    An item that maps to nothing is dropped - it is not a candidate for a match
    and keeping it would pad the ranking and make k mean something else.

    A family keeps its BEST (earliest) position. Within a level, order is
    irrelevant by definition, so duplicates there simply collapse.
    """
    out, seen = [], set()
    for level in levels:
        here = []
        for item in level:
            fam = item if mapping is None else mapping.get(item)
            if fam is None or fam in seen or fam in here:
                continue
            here.append(fam)
        if here:
            seen.update(here)
            out.append(here)
    return out


def flatten(levels):
    return [x for level in levels for x in level]


# ---------------------------------------------------------------------------
# metrics, with ties taken in expectation
# ---------------------------------------------------------------------------
def _walk(levels, k):
    """Yield (level, slots_from_this_level). Stops once k slots are filled."""
    used = 0
    for level in levels:
        if used >= k:
            return
        take = min(len(level), k - used)
        yield level, take
        used += take


def _expected_relevant_in_top_k(levels, relevant, k):
    """E[number of relevant families in the top k], over uniform orderings
    within each tied block. A fully included level contributes its relevant
    count; a straddling block of size b with r relevant, contributing s slots,
    contributes s*r/b by linearity of expectation - no combinatorics needed."""
    exp = 0.0
    for level, take in _walk(levels, k):
        r = sum(1 for x in level if x in relevant)
        exp += r if take == len(level) else take * r / len(level)
    return exp


def hit_at_k(levels, relevant, k):
    """P(at least one relevant family in the top k), over uniform orderings
    within tied blocks. Returns a probability in [0, 1]; it is 0 or 1 when no
    tied block straddles k."""
    if k <= 0:
        return 0.0
    p_miss = 1.0
    for level, take in _walk(levels, k):
        b, r = len(level), sum(1 for x in level if x in relevant)
        if take == b:
            if r:
                return 1.0
            continue
        # straddling block: P(none of the r relevant land in the `take` slots)
        if r == 0:
            continue
        if b - r < take:
            return 1.0
        p_miss *= math.comb(b - r, take) / math.comb(b, take)
    return 1.0 - p_miss


def precision_at_k(levels, relevant, k):
    """E[relevant in top k] / k. This is TRUE precision@k. With one relevant
    family it cannot exceed 1/k, which is why it must never be confused with
    hit@k. The denominator is k even when the ranking is shorter: a model that
    offers three families cannot claim precision@5 of 1.0."""
    if k <= 0:
        return 0.0
    return _expected_relevant_in_top_k(levels, relevant, k) / k


def recall_at_k(levels, relevant, k):
    """E[relevant in top k] / |relevant|. Equals hit@k when |relevant| == 1 and
    no tied block straddles k."""
    rel = set(relevant)
    if not rel:
        return float("nan")
    return _expected_relevant_in_top_k(levels, rel, k) / len(rel)


# ---------------------------------------------------------------------------
# scoring a set of rows
# ---------------------------------------------------------------------------
def score_rows(rows, ks=(1, 3, 5), mapping=None):
    """rows: iterable of dicts with keys `row_id`, `levels`, `relevant`.

    A row whose `levels` is empty or None is a MISSING PREDICTION. It scores 0
    and is counted in `n_missing`, and coverage is reported separately from the
    score, so a model scored on a favourable subset cannot present the subset as
    the result.
    """
    rows = list(rows)
    out = {"n_rows": len(rows), "n_missing": 0, "by_k": {}}
    prepared = []
    for r in rows:
        levels = dedupe_levels(r.get("levels") or [], mapping)
        if not levels:
            out["n_missing"] += 1
        prepared.append((levels, set(r["relevant"])))
    out["n_scored"] = len(rows) - out["n_missing"]
    out["coverage"] = (out["n_scored"] / len(rows)) if rows else float("nan")
    for k in ks:
        h = [hit_at_k(l, rel, k) for l, rel in prepared]
        p = [precision_at_k(l, rel, k) for l, rel in prepared]
        c = [recall_at_k(l, rel, k) for l, rel in prepared]
        out["by_k"]["k=%d" % k] = {
            "hit_at_k": sum(h) / len(h) if h else float("nan"),
            "precision_at_k": sum(p) / len(p) if p else float("nan"),
            "recall_at_k": sum(c) / len(c) if c else float("nan"),
            "n_exact_hits": sum(1 for x in h if x == 1.0),
            "n_fractional": sum(1 for x in h if 0.0 < x < 1.0),
        }
    return out


# ---------------------------------------------------------------------------
# null models
# ---------------------------------------------------------------------------
def uniform_null(k, n_candidates, m=1):
    """P(at least one of m relevant in k draws without replacement from n).

    1 - C(n-m, k)/C(n, k). For m = 1 this is exactly k/n.

    Note on curvature, because an earlier draft had it backwards: for fixed
    k > 0, k/n is CONVEX in n (second derivative 2k/n**3 > 0). By Jensen,
    mean(k/n_i) >= k/mean(n_i), so computing the null from a MEAN candidate
    count understates it, which flatters the model. The per-row value must be
    computed first and averaged afterwards.
    """
    n = n_candidates
    if k <= 0:
        return 0.0
    if k >= n or m >= n:
        return 1.0
    if m == 1:
        # Closed form, and it accepts a non-integer n so that the convexity of
        # the null in n can be exercised directly in the tests.
        return k / n
    return 1.0 - math.comb(int(n) - int(m), int(k)) / math.comb(int(n), int(k))


def _rank_by_frequency(counts):
    """Deterministic: descending count, then alphabetical, so no tie is broken
    in the ranker's favour by accident."""
    return [f for f, _ in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))]


def constant_ranker_insample(families, ks=(1, 3, 5)):
    """Emit the globally most frequent families for every row, with frequencies
    counted over the very rows being scored.

    This is the binding null for a benchmark report, and it is a property of the
    reference set: it is what a fixed guess achieves ON this set. It is NOT a
    baseline a predictor could achieve without having seen the set, which is
    what `constant_ranker_loo` is for. Reporting only this one conflates the two.
    """
    families = list(families)
    counts = Counter(families)
    ranked = _rank_by_frequency(counts)
    res = {"n_rows": len(families), "ranking": ranked, "by_k": {}}
    for k in ks:
        emitted = set(ranked[:k])
        hits = sum(1 for f in families if f in emitted)
        res["by_k"]["k=%d" % k] = {
            "hit_at_k": hits / len(families) if families else float("nan"),
            "emitted": ranked[:k],
        }
    return res


def constant_ranker_loo(families, ks=(1, 3, 5)):
    """The same ranker, but for each row the family frequencies are estimated
    from the OTHER rows only.

    This is an independently estimated predictive baseline: it is what a
    frequency prior fitted without seeing the row achieves on that row. It is
    the honest comparator for a model, and on a small concentrated set it is
    usually close to, but not identical with, the in-sample figure.
    """
    families = list(families)
    n = len(families)
    res = {"n_rows": n, "by_k": {}}
    for k in ks:
        hits = 0.0
        for i, true_fam in enumerate(families):
            counts = Counter(families[:i] + families[i + 1:])
            if not counts:
                continue
            emitted = set(_rank_by_frequency(counts)[:k])
            hits += 1.0 if true_fam in emitted else 0.0
        res["by_k"]["k=%d" % k] = {"hit_at_k": hits / n if n else float("nan")}
    return res


def permutation_null_constant(families, ks=(1, 3, 5)):
    """Row-label permutation against a CONSTANT ranker - deliberately reported
    as degenerate.

    Permuting which row carries which family leaves the multiset of families
    unchanged, and a constant ranker ignores the row, so every permutation
    returns the identical score. The interval has zero width. It is computed and
    reported so that nobody mistakes a zero-width interval for precision, and it
    is not the permutation test proposed for a real model - see
    `permutation_test_row_dependent`.
    """
    base = constant_ranker_insample(families, ks)
    return {
        "degenerate": True,
        "why": "permuting row labels leaves the family multiset unchanged and a "
               "constant ranker ignores the row, so every permutation gives the "
               "same score and the interval has zero width",
        "by_k": {kk: {"mean": v["hit_at_k"], "p2.5": v["hit_at_k"],
                      "p97.5": v["hit_at_k"]}
                 for kk, v in base["by_k"].items()},
    }


def permutation_test_row_dependent(rows, score_fn, n_perm=10000, rng=None,
                                   ks=(1, 3, 5)):
    """The permutation test that IS informative, for a ranker whose output
    depends on the row.

    The null is that the model's ranking for a row carries no information about
    that row's true family. It is realised by permuting the pairing between
    rankings and true families, which for a row-dependent ranker changes the
    score and gives a non-degenerate distribution.

    `rows` is as for `score_rows`; `score_fn(rows, ks)` returns the dict that
    `score_rows` returns. Returns the observed hit@k, the null distribution's
    mean and 2.5/97.5 percentiles, and a one-sided p-value.
    """
    import random
    rng = rng or random.Random(20261210)
    rows = list(rows)
    obs = score_fn(rows, ks)
    rel = [set(r["relevant"]) for r in rows]
    draws = {("k=%d" % k): [] for k in ks}
    for _ in range(n_perm):
        idx = list(range(len(rows)))
        rng.shuffle(idx)
        permuted = [dict(rows[i], relevant=rel[j])
                    for j, i in enumerate(idx)]
        s = score_fn(permuted, ks)
        for kk in draws:
            draws[kk].append(s["by_k"][kk]["hit_at_k"])
    out = {"degenerate": False, "n_perm": n_perm, "by_k": {}}
    for kk, d in draws.items():
        d.sort()
        o = obs["by_k"][kk]["hit_at_k"]
        ge = sum(1 for x in d if x >= o)
        out["by_k"][kk] = {
            "observed": o,
            "null_mean": sum(d) / len(d),
            "p2.5": d[int(0.025 * len(d))],
            "p97.5": d[min(len(d) - 1, int(0.975 * len(d)))],
            "p_value_one_sided": (ge + 1) / (len(d) + 1),
        }
    return out


# ---------------------------------------------------------------------------
# intervals, critical values, power
# ---------------------------------------------------------------------------
def _betacf(a, b, x, itmax=300, eps=3e-12):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < 1e-300:
        d = 1e-300
    d, h = 1.0 / d, 1.0 / d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        c = 1.0 + aa / c
        if abs(d) < 1e-300:
            d = 1e-300
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        c = 1.0 + aa / c
        if abs(d) < 1e-300:
            d = 1e-300
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < eps:
            break
    return h


def _beta_cdf(x, a, b):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = (math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
             + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(lbeta) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lbeta) * _betacf(b, a, 1.0 - x) / b


def _beta_ppf(p, a, b):
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _beta_cdf(mid, a, b) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def clopper_pearson(x, n, alpha=0.05):
    """Exact binomial interval. Replaces a row bootstrap, which is degenerate at
    these sample sizes - at n = 8 it returns [0.00, 1.00].

    ASSUMES INDEPENDENT ROWS. MechVal rows are not independent: several share a
    single primary source. Report `cluster_bootstrap` over evidence units
    alongside this, and treat this interval as a lower bound on the width.
    """
    lo = 0.0 if x == 0 else _beta_ppf(alpha / 2, x, n - x + 1)
    hi = 1.0 if x == n else _beta_ppf(1 - alpha / 2, x + 1, n - x)
    return (lo, hi)


def binom_sf(x, n, p):
    """P(X >= x) for X ~ Binomial(n, p). Exact summation; n is small here."""
    if x <= 0:
        return 1.0
    if x > n:
        return 0.0
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i)
               for i in range(x, n + 1))


def exact_critical_value(n, p0, alpha=0.05):
    """Smallest x with P(X >= x | p0) <= alpha, or None if unreachable even at
    x = n. None is a real and important answer: it means no score whatever can
    reach significance at this n against this null."""
    for x in range(1, n + 1):
        if binom_sf(x, n, p0) <= alpha:
            return x
    return None


def exact_power(n, p0, p1, alpha=0.05):
    """Power against a true rate p1. ILLUSTRATIVE ONLY: it assumes independent
    rows, which this reference set violates by construction. The true power is
    lower, and how much lower depends on the dependence structure, which this
    calculation does not model."""
    crit = exact_critical_value(n, p0, alpha)
    if crit is None:
        return None
    return binom_sf(crit, n, p1)


# ---------------------------------------------------------------------------
# dependence-aware summaries
# ---------------------------------------------------------------------------
def macro_average(values, groups):
    """Mean of per-group means. With rows clustered on a few sources, this is
    the summary that does not let one well-studied source dominate."""
    acc = {}
    for v, g in zip(values, groups):
        acc.setdefault(g, []).append(v)
    per = {g: sum(xs) / len(xs) for g, xs in acc.items()}
    return {"macro_mean": sum(per.values()) / len(per) if per else float("nan"),
            "n_groups": len(per), "per_group": per}


def cluster_bootstrap(values, groups, n_boot=10000, alpha=0.05, rng=None):
    """Resample whole clusters, not rows. The unit of independence is the
    evidence unit - a primary source - not the row."""
    import random
    rng = rng or random.Random(20261210)
    by = {}
    for v, g in zip(values, groups):
        by.setdefault(g, []).append(v)
    keys = list(by)
    if len(keys) < 2:
        return {"mean": sum(values) / len(values) if values else float("nan"),
                "lo": float("nan"), "hi": float("nan"),
                "note": "fewer than two clusters; no interval is defined"}
    draws = []
    for _ in range(n_boot):
        picked = [by[rng.choice(keys)] for _ in keys]
        flat = [v for xs in picked for v in xs]
        draws.append(sum(flat) / len(flat))
    draws.sort()
    return {"mean": sum(values) / len(values),
            "lo": draws[int(alpha / 2 * n_boot)],
            "hi": draws[min(n_boot - 1, int((1 - alpha / 2) * n_boot))],
            "n_clusters": len(keys)}


def leave_one_out(values, groups):
    """Drop each group in turn. Shows how much of a score rests on one source or
    one enzyme family - the question a reader of a concentrated set must ask."""
    uniq = sorted(set(groups))
    out = {}
    for g in uniq:
        kept = [v for v, gg in zip(values, groups) if gg != g]
        out[g] = sum(kept) / len(kept) if kept else float("nan")
    return out
