"""Test whether non-synonymous substitutions outnumber synonymous ones.

The README describes PAML's M1a/M2a likelihood ratio test. That needs a codon
model fitted by maximum likelihood, which this tool does not implement. What it
does implement is the counting test that goes with Nei-Gojobori distances
(Nei & Kumar 2000, "codon-based test of selection"): under neutrality a
difference falls on a non-synonymous site with probability N/(N+S), so the
observed split of Nd and Sd is compared with that expectation by a binomial test.

Pairwise comparisons share ancestry, so counting every pair as independent would
make almost any gene significant. Counts are therefore scaled to the
(n_species - 1) independent comparisons of a star tree, which is conservative
for a deep tree and the reason the test is labelled approximate.
"""

import numpy as np
from scipy import stats


def selection_pvalue(nd: float, sd: float, n_sites: float, s_sites: float,
                     n_independent: float) -> tuple[float, float]:
    """One-sided p for an excess of non-synonymous differences, and the excess.

    ``nd``/``sd`` and ``n_independent`` are summed over pairs; they are rescaled
    so that the test sees only as many differences as a star tree supports.
    """
    total = nd + sd
    if total <= 0 or n_sites <= 0 or s_sites <= 0:
        return 1.0, 0.0
    expected = n_sites / (n_sites + s_sites)
    scale = min(1.0, n_independent) if n_independent > 0 else 1.0
    observed = nd * scale
    trials = total * scale
    excess = nd / total - expected
    # A fractional count has no exact binomial tail: interpolate between the
    # neighbouring integers.
    low, frac = int(np.floor(observed)), observed - np.floor(observed)
    p_low = stats.binom.sf(low - 1, max(int(round(trials)), 1), expected)
    p_high = stats.binom.sf(low, max(int(round(trials)), 1), expected)
    return float(min(1.0, (1 - frac) * p_low + frac * p_high)), float(excess)


def test_all_genes(dnds_results):
    tested = []
    for gene, result in dnds_results.items():
        pval, excess = selection_pvalue(
            result.get("sum_Nd", 0.0), result.get("sum_Sd", 0.0),
            result.get("n_sites_N", 0.0), result.get("n_sites_S", 0.0),
            result.get("n_independent", 0.0) / max(result.get("n_pairs", 1), 1))
        entry = dict(result)
        entry["gene"] = gene
        entry["lrt_pval"] = pval
        entry["nonsynonymous_excess"] = round(excess, 4)
        entry["selection_signal"] = result["omega"] > 1.0
        tested.append(entry)
    return tested


def compute_lrt_pvalue(omega, n_pairs):     # kept for callers that have no counts
    raise NotImplementedError(
        "omega and a pair count cannot give a p-value; call selection_pvalue with "
        "the substitution counts instead")


def lrt_test(dnds_results):
    """Per-window version of the same test."""
    out = []
    for entry in dnds_results:
        pval, _ = selection_pvalue(
            entry.get("sum_Nd", 0.0), entry.get("sum_Sd", 0.0),
            entry.get("n_sites_N", 0.0), entry.get("n_sites_S", 0.0),
            entry.get("n_independent", 0.0) / max(entry.get("n_pairs", 1), 1))
        out.append((entry.get("window_pos", 0), entry.get("omega", 1.0),
                    float(stats.chi2.isf(max(pval, 1e-300), df=1)), pval))
    return out
