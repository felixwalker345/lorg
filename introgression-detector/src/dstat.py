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


def windowed_d(positions, abba, baba, window_bp: int) -> list[dict]:
    """D in non-overlapping windows along one chromosome's positions."""
    if len(positions) == 0:
        return []
    start = int(positions.min())
    end = int(positions.max())
    windows = []
    w0 = start
    while w0 <= end:
        w1 = w0 + window_bp
        mask = (positions >= w0) & (positions < w1)
        if mask.sum() >= 5:
            d = d_statistic(abba[mask], baba[mask])
            windows.append({"start": w0, "end": w1, "n_snps": int(mask.sum()),
                            "d": d})
        w0 = w1
    return windows
