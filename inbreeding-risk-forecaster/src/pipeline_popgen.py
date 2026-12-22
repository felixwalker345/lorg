"""Population-genetics estimators, self-contained (numpy only).

Every function here is adapted from the lorg core package and operates on a
``variants x samples`` float matrix whose missing calls are ``nan``. Convert a
:class:`vcf_parser.GenotypeMatrix` with :func:`as_float_matrix`.

Each estimator names its source in its docstring; the formulas are in the code
rather than behind a stored table.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def as_float_matrix(dosages: np.ndarray) -> np.ndarray:
    """Convert a ``(samples, sites)`` int dosage array (missing = -1) to a
    ``(sites, samples)`` float matrix with ``nan`` for missing — the layout the
    estimators below expect."""
    m = dosages.astype(float).T.copy()
    m[m < 0] = np.nan
    return m


def _as_matrix(genotypes) -> np.ndarray:
    matrix = np.asarray(genotypes, dtype=float)
    if matrix.ndim != 2:
        raise ValueError("genotypes must be a two-dimensional matrix")
    finite = matrix[~np.isnan(matrix)]
    if finite.size and (finite.min() < 0 or finite.max() > 2):
        raise ValueError("allele dosages must lie between 0 and 2")
    return matrix


def allele_frequencies(genotypes) -> np.ndarray:
    """Alternative-allele frequency per variant, missing calls dropped."""
    matrix = _as_matrix(genotypes)
    called = np.sum(~np.isnan(matrix), axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        freq = np.nansum(matrix, axis=1) / (2 * called)
    freq[called == 0] = np.nan
    return freq


def harmonic_number(n: int) -> float:
    if n < 2:
        raise ValueError("need at least two sampled chromosomes")
    return float(np.sum(1.0 / np.arange(1, n)))


@dataclass
class DiversitySummary:
    n_samples: int
    n_variants: int
    n_segregating: int
    theta_pi: float
    theta_watterson: float
    tajimas_d: float
    observed_heterozygosity: float
    expected_heterozygosity: float
    fis: float


def diversity(genotypes) -> DiversitySummary:
    """Nucleotide diversity, Watterson's theta, Tajima's D and F_IS.

    theta_pi sums the unbiased per-variant heterozygosity 2pq*2n/(2n-1);
    theta_watterson is S / a1; Tajima's D uses the variance in Tajima (1989).
    """
    matrix = _as_matrix(genotypes)
    n_variants, n_samples = matrix.shape
    if n_samples < 2:
        raise ValueError("need at least two samples")
    called = np.sum(~np.isnan(matrix), axis=1)
    freq = allele_frequencies(matrix)
    usable = called >= 2

    chroms = 2 * called[usable]
    p = freq[usable]
    het_unbiased = 2 * p * (1 - p) * chroms / (chroms - 1)
    segregating = (p > 0) & (p < 1)
    theta_pi = float(np.nansum(het_unbiased))
    n_seg = int(np.sum(segregating))

    n_chrom = int(np.median(chroms)) if chroms.size else 0
    if n_chrom < 2:
        raise ValueError("no variant has two or more called samples")
    a1 = harmonic_number(n_chrom)
    a2 = float(np.sum(1.0 / np.arange(1, n_chrom) ** 2))
    theta_w = n_seg / a1

    b1 = (n_chrom + 1) / (3 * (n_chrom - 1))
    b2 = 2 * (n_chrom**2 + n_chrom + 3) / (9 * n_chrom * (n_chrom - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n_chrom + 2) / (a1 * n_chrom) + a2 / a1**2
    e1 = c1 / a1
    e2 = c2 / (a1**2 + a2)
    variance = e1 * n_seg + e2 * n_seg * (n_seg - 1)
    tajima = (theta_pi - theta_w) / np.sqrt(variance) if variance > 0 else float("nan")

    het_calls = matrix == 1
    observed = float(np.nanmean(np.where(np.isnan(matrix), np.nan, het_calls)))
    expected = float(np.nanmean(het_unbiased)) if het_unbiased.size else float("nan")
    fis = 1 - observed / expected if expected > 0 else float("nan")

    return DiversitySummary(
        n_samples=n_samples, n_variants=n_variants, n_segregating=n_seg,
        theta_pi=theta_pi, theta_watterson=theta_w, tajimas_d=float(tajima),
        observed_heterozygosity=observed, expected_heterozygosity=expected,
        fis=float(fis),
    )


def king_kinship(genotypes, names: list[str] | None = None):
    """Pairwise KING-robust kinship (Manichaikul et al. 2010).

    phi = (N_AaAa - 2*N_AAaa) / (N_Aa_i + N_Aa_j), over variants called in
    both samples. Expected 0.5 for a duplicate, 0.25 for parent-child or full
    sibs, 0.125 for second degree, about 0 for unrelated pairs. Returns the
    kinship matrix and the sample names.
    """
    matrix = _as_matrix(genotypes)
    n = matrix.shape[1]
    if names is None:
        names = [f"sample{i + 1}" for i in range(n)]
    out = np.full((n, n), np.nan)
    for i in range(n):
        out[i, i] = 0.5
        for j in range(i + 1, n):
            gi, gj = matrix[:, i], matrix[:, j]
            both = ~np.isnan(gi) & ~np.isnan(gj)
            a, b = gi[both], gj[both]
            het_i = int(np.sum(a == 1))
            het_j = int(np.sum(b == 1))
            if het_i + het_j == 0:
                continue
            both_het = int(np.sum((a == 1) & (b == 1)))
            opposite = int(np.sum(((a == 0) & (b == 2)) | ((a == 2) & (b == 0))))
            out[i, j] = out[j, i] = (both_het - 2 * opposite) / (het_i + het_j)
    return out, names


def classify_relationship(kinship: float) -> str:
    """Label a kinship coefficient with the usual KING degree cut-offs."""
    if np.isnan(kinship):
        return "unknown"
    if kinship > 0.354:
        return "identical"
    if kinship > 0.177:
        return "first_degree"
    if kinship > 0.0884:
        return "second_degree"
    if kinship > 0.0442:
        return "third_degree"
    return "unrelated"


def hudson_fst(genotypes, populations) -> dict:
    """Hudson's F_ST for two populations (Bhatia et al. 2013), ratio of sums."""
    matrix = _as_matrix(genotypes)
    labels = np.asarray(list(populations))
    names = list(dict.fromkeys(labels.tolist()))
    if len(names) != 2:
        raise ValueError("Hudson's estimator here handles exactly two populations")
    idx1 = np.flatnonzero(labels == names[0])
    idx2 = np.flatnonzero(labels == names[1])
    num_total = den_total = 0.0
    used = 0
    for row in matrix:
        g1 = row[idx1][~np.isnan(row[idx1])]
        g2 = row[idx2][~np.isnan(row[idx2])]
        n1, n2 = 2 * g1.size, 2 * g2.size
        if n1 < 2 or n2 < 2:
            continue
        p1 = float(np.sum(g1) / n1)
        p2 = float(np.sum(g2) / n2)
        num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
        den = p1 * (1 - p2) + p2 * (1 - p1)
        if den == 0:
            continue
        num_total += num
        den_total += den
        used += 1
    return {"fst": num_total / den_total if den_total != 0 else float("nan"),
            "n_variants_used": used, "populations": [str(x) for x in names]}


@dataclass
class ROH:
    sample: str
    start: int
    end: int
    n_variants: int
    n_heterozygous: int

    @property
    def length(self) -> int:
        return self.end - self.start


def runs_of_homozygosity(genotypes, positions, names: list[str] | None = None,
                         window: int = 50, max_heterozygous: int = 1,
                         max_missing: int = 5, min_length: int = 1_000_000,
                         max_gap: int = 1_000_000, bridge: int = 500_000,
                         min_piece: int = 500_000) -> list[ROH]:
    """Sliding-window runs of homozygosity, in the style of PLINK --homozyg.

    A run never crosses more than ``max_gap`` bp without a site, such as a
    centromere. Pieces of at least ``min_piece`` that lie within ``bridge`` bp of
    each other are joined, because genotyping errors cut long runs up.
    """
    matrix = _as_matrix(genotypes)
    pos = np.asarray(positions, dtype=np.int64)
    if pos.size != matrix.shape[0]:
        raise ValueError("one position is needed per variant")
    if window <= 0:
        raise ValueError("window must be positive")
    if names is None:
        names = [f"sample{i + 1}" for i in range(matrix.shape[1])]
    cuts = np.flatnonzero(np.diff(pos) > max_gap) + 1
    stretches = [(int(a), int(b)) for a, b in zip([0, *cuts], [*cuts, pos.size])
                 if b - a >= window]
    runs: list[ROH] = []
    for col, name in enumerate(names):
        calls = matrix[:, col]
        het_cum = np.concatenate(([0], np.cumsum(calls == 1)))
        miss_cum = np.concatenate(([0], np.cumsum(np.isnan(calls))))
        for a, b in stretches:
            n_het = het_cum[a + window:b + 1] - het_cum[a:b + 1 - window]
            n_miss = miss_cum[a + window:b + 1] - miss_cum[a:b + 1 - window]
            passing = (n_het <= max_heterozygous) & (n_miss <= max_missing)
            edges = np.flatnonzero(np.diff(np.concatenate(([0], passing, [0])))) + a
            joined: list[list[int]] = []
            for first, stop in zip(edges[::2], edges[1::2]):
                last = stop + window - 1            # one past the last site of the run
                if pos[last - 1] - pos[first] < min(min_piece, min_length):
                    continue
                if joined and pos[first] - pos[joined[-1][1] - 1] <= bridge:
                    joined[-1][1] = int(last)
                else:
                    joined.append([int(first), int(last)])
            runs += [_finalise_run(name, span, pos, het_cum) for span in joined]
    return [r for r in runs if r.length >= min_length]


def _finalise_run(name: str, span: list[int], pos: np.ndarray, het_cum: np.ndarray) -> ROH:
    first, last = span[0], span[1]
    return ROH(sample=name, start=int(pos[first]), end=int(pos[last - 1]),
               n_variants=last - first, n_heterozygous=int(het_cum[last] - het_cum[first]))


def f_roh(runs: list[ROH], genome_length: int) -> dict[str, float]:
    """F_ROH per sample: share of the genome inside runs of homozygosity."""
    if genome_length <= 0:
        raise ValueError("genome_length must be positive")
    totals: dict[str, int] = {}
    for run in runs:
        totals[run.sample] = totals.get(run.sample, 0) + run.length
    return {sample: total / genome_length for sample, total in totals.items()}


def _pair_r2(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Row-wise squared correlation and shared-call count, ignoring nan."""
    ok = ~np.isnan(x) & ~np.isnan(y)
    n = ok.sum(axis=1)
    x, y = np.where(ok, x, 0.0), np.where(ok, y, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        cov = (x * y).sum(1) / n - x.sum(1) * y.sum(1) / n**2
        vx = (x * x).sum(1) / n - (x.sum(1) / n) ** 2
        vy = (y * y).sum(1) / n - (y.sum(1) / n) ** 2
        r2 = np.where((vx > 1e-12) & (vy > 1e-12), cov**2 / (vx * vy), np.nan)
    r2[n < 3] = np.nan
    return r2, n


def _r2_drift(x: np.ndarray, y: np.ndarray) -> tuple[float, int]:
    """Mean r^2 between paired loci less its sampling expectation (Waples 2006)."""
    r2, n = _pair_r2(x, y)
    good = ~np.isnan(r2)
    if not good.any():
        raise ValueError("no variant pair had enough shared calls to correlate")
    s = n[good].astype(float)
    # Waples' expectations are for the unbiased estimator, hence (S / (S - 1))^2.
    observed = r2[good] * (s / (s - 1)) ** 2
    expected = np.where(s >= 30, 1 / s + 3.19 / s**2, 0.0018 + 0.907 / s + 4.44 / s**2)
    return float(np.mean(observed - expected)), int(good.sum())


def ne_from_ld(genotypes, chroms, max_pairs: int = 10_000, random_state: int = 0) -> dict:
    """Effective population size from LD between loci on different chromosomes.

    Ne = 1 / (3 r^2_drift), r^2_drift being mean r^2 less the sampling
    expectation of Waples (2006). Only pairs on different chromosomes are used:
    linked pairs inflate r^2 and deflate Ne. The 95 % interval is a jackknife
    over individuals. ``resolved`` is False when it includes infinite Ne.
    """
    matrix = _as_matrix(genotypes)
    chroms = np.asarray(chroms)
    if matrix.shape[1] < 3:
        raise ValueError("need at least three samples")
    freq = allele_frequencies(matrix)
    keep = np.flatnonzero((freq > 0.05) & (freq < 0.95))
    if len(set(chroms[keep].tolist())) < 2:
        raise ValueError("LD-based Ne needs common variants on at least two chromosomes")
    rng = np.random.default_rng(random_state)
    i, j = rng.choice(keep, 4 * max_pairs), rng.choice(keep, 4 * max_pairs)
    apart = np.flatnonzero(chroms[i] != chroms[j])[:max_pairs]
    x, y = matrix[i[apart]], matrix[j[apart]]
    drift, n_pairs = _r2_drift(x, y)

    n = matrix.shape[1]
    groups = np.array_split(rng.permutation(n), min(n, 25))
    loo = np.array([_r2_drift(np.delete(x, g, 1), np.delete(y, g, 1))[0] for g in groups])
    g = len(groups)
    se = float(np.sqrt((g - 1) / g * np.sum((loo - loo.mean()) ** 2)))

    def to_ne(value: float) -> float:
        return 1 / (3 * value) if value > 0 else float("inf")

    return {"ne": to_ne(drift), "ne_lower": to_ne(drift + 1.96 * se),
            "ne_upper": to_ne(drift - 1.96 * se), "resolved": drift - 1.96 * se > 0,
            "r2_drift": drift, "n_variant_pairs": n_pairs, "n_samples": n}
