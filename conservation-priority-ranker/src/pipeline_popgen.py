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
                         max_missing: int = 5, min_length: int = 1_000_000) -> list[ROH]:
    """Sliding-window runs of homozygosity, in the style of PLINK --homozyg."""
    matrix = _as_matrix(genotypes)
    pos = np.asarray(positions, dtype=np.int64)
    if pos.size != matrix.shape[0]:
        raise ValueError("one position is needed per variant")
    if window <= 0:
        raise ValueError("window must be positive")
    if matrix.shape[0] < window:
        return []
    if names is None:
        names = [f"sample{i + 1}" for i in range(matrix.shape[1])]
    runs: list[ROH] = []
    for col, name in enumerate(names):
        calls = matrix[:, col]
        het = (calls == 1).astype(int)
        missing = np.isnan(calls).astype(int)
        het_cum = np.concatenate(([0], np.cumsum(het)))
        miss_cum = np.concatenate(([0], np.cumsum(missing)))
        current: list[int] | None = None
        for start in range(0, matrix.shape[0] - window + 1):
            end = start + window
            n_het = het_cum[end] - het_cum[start]
            n_miss = miss_cum[end] - miss_cum[start]
            if n_het <= max_heterozygous and n_miss <= max_missing:
                current = [start, end] if current is None else [current[0], end]
            elif current is not None:
                runs.append(_finalise_run(name, current, pos, het_cum))
                current = None
        if current is not None:
            runs.append(_finalise_run(name, current, pos, het_cum))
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


def ne_from_ld(genotypes, max_pairs: int = 20_000, random_state: int | None = 0) -> dict:
    """Effective population size from linkage disequilibrium.

    Mean r^2 between loci, corrected for the sample-size expectation of
    Waples (2006); Ne = 1 / (3 r^2_drift) for loci assumed unlinked.
    """
    matrix = _as_matrix(genotypes)
    n_variants, n_samples = matrix.shape
    if n_variants < 2:
        raise ValueError("need at least two variants")
    if n_samples < 2:
        raise ValueError("need at least two samples")
    freq = allele_frequencies(matrix)
    keep = np.flatnonzero((freq > 0.05) & (freq < 0.95))
    if keep.size < 2:
        raise ValueError("fewer than two variants pass the 5 per cent frequency filter")
    kept = matrix[keep]
    pairs = [(i, j) for i in range(kept.shape[0]) for j in range(i + 1, kept.shape[0])]
    if len(pairs) > max_pairs:
        rng = np.random.default_rng(random_state)
        chosen = rng.choice(len(pairs), size=max_pairs, replace=False)
        pairs = [pairs[k] for k in chosen]
    r2_values = []
    for i, j in pairs:
        a, b = kept[i], kept[j]
        both = ~np.isnan(a) & ~np.isnan(b)
        if both.sum() < 3:
            continue
        x, y = a[both], b[both]
        if x.std() == 0 or y.std() == 0:
            continue
        r = float(np.corrcoef(x, y)[0, 1])
        r2_values.append(r * r)
    if not r2_values:
        raise ValueError("no variant pair had enough shared calls to correlate")
    r2_mean = float(np.mean(r2_values))
    s = n_samples
    expected = (1 / s + 3.19 / s**2) if s >= 30 else (0.0018 + 0.907 / s + 4.44 / s**2)
    r2_drift = r2_mean - expected
    ne = 1 / (3 * r2_drift) if r2_drift > 0 else float("inf")
    return {"ne": ne, "r2_mean": r2_mean, "r2_expected_from_sampling": expected,
            "r2_drift": r2_drift, "n_variant_pairs": len(r2_values), "n_samples": n_samples}
