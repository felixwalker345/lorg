"""Patterson's D (ABBA-BABA) with a block jackknife, and windowed D."""

from __future__ import annotations

import math

import numpy as np


def abba_baba(p1, p2, p3, po) -> tuple[np.ndarray, np.ndarray]:
    """Per-site ABBA and BABA counts (Durand et al. 2011, symmetric form)."""
    abba = (1 - p1) * p2 * p3 * (1 - po) + p1 * (1 - p2) * (1 - p3) * po
    baba = p1 * (1 - p2) * p3 * (1 - po) + (1 - p1) * p2 * (1 - p3) * po
    return abba, baba


def d_statistic(abba, baba) -> float:
    num = float(np.sum(abba - baba))
    den = float(np.sum(abba + baba))
    return num / den if den != 0 else float("nan")


def block_jackknife_d(abba, baba, n_blocks: int = 100) -> dict:
    """Genome-wide D with a block-jackknife standard error, Z and two-sided p."""
    n = len(abba)
    d_all = d_statistic(abba, baba)
    if n < 2 or not math.isfinite(d_all):
        return {"d": d_all, "se": float("nan"), "z": 0.0, "p": 1.0}
    n_blocks = min(n_blocks, n)
    edges = np.linspace(0, n, n_blocks + 1, dtype=int)
    d_jack = []
    for b in range(n_blocks):
        s, e = edges[b], edges[b + 1]
        if e <= s:
            continue
        mask = np.ones(n, dtype=bool)
        mask[s:e] = False
        d_jack.append(d_statistic(abba[mask], baba[mask]))
    d_jack = np.array([d for d in d_jack if math.isfinite(d)])
    m = len(d_jack)
    if m < 2:
        return {"d": d_all, "se": float("nan"), "z": 0.0, "p": 1.0}
    # Delete-one block jackknife variance.
    var = (m - 1) / m * np.sum((d_jack - d_jack.mean()) ** 2)
    se = math.sqrt(var) if var > 0 else float("nan")
    z = d_all / se if se and math.isfinite(se) and se > 0 else 0.0
    p = math.erfc(abs(z) / math.sqrt(2.0))  # two-sided normal
    return {"d": d_all, "se": se, "z": z, "p": p}


def windowed_d(chroms, positions, abba, baba, window_bp: int) -> list[dict]:
    """D in non-overlapping windows, each within one chromosome."""
    windows = []
    for chrom in dict.fromkeys(chroms.tolist()):
        on = np.flatnonzero(chroms == chrom)
        start = int(positions[on].min())
        bins = (positions[on] - start) // window_bp
        order = np.argsort(bins, kind="stable")
        found, first = np.unique(bins[order], return_index=True)
        for b, idx in zip(found, np.split(on[order], first[1:])):
            if idx.size < 5:
                continue
            windows.append({"chrom": str(chrom), "start": start + int(b) * window_bp,
                            "end": start + int(b + 1) * window_bp,
                            "n_snps": int(idx.size),
                            "d": d_statistic(abba[idx], baba[idx]), "sites": idx})
    return windows


def local_excess(abba, baba, genome_d: float, block_sites: int = 20) -> tuple[float, float]:
    """Z and two-sided p that a region's D differs from the genome-wide D.

    The variance comes from sums over blocks of consecutive sites, so it holds
    when LD is short relative to ``block_sites`` informative SNPs.
    """
    resid = (abba - baba) - genome_d * (abba + baba)
    blocks = np.array([b.sum() for b in
                       np.array_split(resid, max(len(resid) // block_sites, 1))])
    m = len(blocks)
    if m < 5:
        return 0.0, 1.0
    sd = float(np.sqrt(m * np.var(blocks, ddof=1)))
    if sd == 0:
        return 0.0, 1.0
    from scipy import stats
    t = float(blocks.sum() / sd)
    return t, float(2 * stats.t.sf(abs(t), m - 1))


def f_g(p1, p2, p3a, p3b, po, n_blocks: int = 100) -> tuple[float, float]:
    """Admixture fraction P3 -> P2 and its block-jackknife standard error.

    f_G (Green et al. 2010, Martin et al. 2015): the observed excess
    S(P1,P2,P3a,O) over what complete replacement of P2 by P3 would give,
    S(P1,P3b,P3a,O), with P3 split into two halves.
    """
    def blocks(b):
        abba, baba = abba_baba(p1, b, p3a, po)
        return np.array([x.sum() for x in np.array_split(abba - baba, min(n_blocks, len(p1)))])
    num, den = blocks(p2), blocks(p3b)
    if not den.sum():
        return float("nan"), float("nan")
    m = len(num)
    with np.errstate(invalid="ignore", divide="ignore"):
        loo = (num.sum() - num) / (den.sum() - den)
    se = float(np.sqrt((m - 1) / m * np.sum((loo - loo.mean()) ** 2)))
    return float(num.sum() / den.sum()), se
