"""Parse a VCF into a genotype dosage matrix, and simulate HWE populations.

This module is intentionally self-contained (standard library + numpy only) so
each tool directory can ship its own copy and run from its own working
directory without a shared install. The object it produces — a
``GenotypeMatrix`` of alt-allele dosages (0/1/2, missing = -1) — is the common
currency every population-genetics tool in this toolkit consumes.
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass

import numpy as np

MISSING = -1


@dataclass
class GenotypeMatrix:
    """Alt-allele dosages for a set of samples across bi-allelic sites.

    Attributes
    ----------
    sample_ids:
        Sample names, in column order.
    chroms:
        ``(n_sites,)`` array of chromosome labels.
    positions:
        ``(n_sites,)`` array of 1-based positions.
    dosages:
        ``(n_samples, n_sites)`` int8 array. Each entry is the count of the
        alternate allele (0, 1 or 2); missing genotypes are ``-1``.
    """

    sample_ids: list[str]
    chroms: np.ndarray
    positions: np.ndarray
    dosages: np.ndarray

    @property
    def n_samples(self) -> int:
        return len(self.sample_ids)

    @property
    def n_sites(self) -> int:
        return int(self.positions.shape[0])

    def allele_frequencies(self) -> np.ndarray:
        """Return the alternate-allele frequency at each site (missing ignored)."""
        d = self.dosages.astype(float)
        mask = d >= 0
        called = mask.sum(axis=0)
        alt = np.where(mask, d, 0.0).sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            freq = np.where(called > 0, alt / (2.0 * called), np.nan)
        return freq

    def call_rate(self) -> np.ndarray:
        """Fraction of samples with a non-missing call at each site."""
        return (self.dosages >= 0).mean(axis=0)

    def subset_samples(self, ids: list[str]) -> "GenotypeMatrix":
        idx = [self.sample_ids.index(s) for s in ids]
        return GenotypeMatrix(
            sample_ids=list(ids),
            chroms=self.chroms,
            positions=self.positions,
            dosages=self.dosages[idx, :],
        )


def _dosage(gt: str) -> int:
    """Alt-allele count from a GT field. Any non-ref, non-missing allele counts."""
    field = gt.replace("|", "/").split(":")[0]
    alleles = field.split("/")
    out = 0
    seen = False
    for a in alleles:
        if a in (".", ""):
            continue
        seen = True
        try:
            if int(a) > 0:
                out += 1
        except ValueError:
            return MISSING
    return out if seen else MISSING


def parse_vcf(
    path: str,
    min_gq: int = 0,
    min_dp: int = 0,
    biallelic_only: bool = True,
) -> GenotypeMatrix:
    """Parse a (optionally gzipped) VCF into a :class:`GenotypeMatrix`.

    Parameters
    ----------
    path:
        VCF path, plain or ``.gz``.
    min_gq, min_dp:
        Per-genotype GQ / DP floors. A genotype below either is set to missing.
    biallelic_only:
        Skip sites with more than one ALT allele (the default; every estimator
        here assumes bi-allelic SNPs).
    """
    opener = gzip.open if str(path).endswith(".gz") else open
    samples: list[str] = []
    chroms: list[str] = []
    positions: list[int] = []
    rows: list[list[int]] = []

    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            if not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 + len(samples):
                continue
            alt = cols[4]
            if biallelic_only and ("," in alt):
                continue
            fmt = cols[8].split(":")
            gt_i = fmt.index("GT") if "GT" in fmt else 0
            gq_i = fmt.index("GQ") if "GQ" in fmt else None
            dp_i = fmt.index("DP") if "DP" in fmt else None

            site = []
            for s in cols[9:9 + len(samples)]:
                parts = s.split(":")
                dose = _dosage(parts[gt_i]) if gt_i < len(parts) else MISSING
                if dose != MISSING and min_gq and gq_i is not None and gq_i < len(parts):
                    try:
                        if int(parts[gq_i]) < min_gq:
                            dose = MISSING
                    except ValueError:
                        dose = MISSING
                if dose != MISSING and min_dp and dp_i is not None and dp_i < len(parts):
                    try:
                        if int(parts[dp_i]) < min_dp:
                            dose = MISSING
                    except ValueError:
                        dose = MISSING
                site.append(dose)
            chroms.append(cols[0])
            positions.append(int(cols[1]))
            rows.append(site)

    if not samples or not rows:
        return GenotypeMatrix(samples, np.array([], dtype=object),
                              np.array([], dtype=int),
                              np.zeros((len(samples), 0), dtype=np.int8))

    dosages = np.array(rows, dtype=np.int8).T  # (n_samples, n_sites)
    return GenotypeMatrix(
        sample_ids=samples,
        chroms=np.array(chroms, dtype=object),
        positions=np.array(positions, dtype=int),
        dosages=dosages,
    )


def write_vcf(path: str, matrix: GenotypeMatrix) -> None:
    """Write a minimal VCF (GT only) — used by demo helpers and tests."""
    lines = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    header = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
    header += matrix.sample_ids
    lines.append("\t".join(header))
    gt_map = {0: "0/0", 1: "0/1", 2: "1/1", MISSING: "./."}
    for j in range(matrix.n_sites):
        row = [str(matrix.chroms[j]), str(int(matrix.positions[j])), ".", "A", "G", ".", "PASS", ".", "GT"]
        row += [gt_map[int(matrix.dosages[i, j])] for i in range(matrix.n_samples)]
        lines.append("\t".join(row))
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def simulate_hwe(
    sample_ids: list[str],
    allele_freqs: np.ndarray,
    rng: np.random.Generator,
    chrom: str = "chr1",
    start: int = 10_000,
    spacing: int = 5_000,
) -> GenotypeMatrix:
    """Draw dosages under Hardy-Weinberg equilibrium for the given allele freqs."""
    n = len(sample_ids)
    m = len(allele_freqs)
    dosages = np.empty((n, m), dtype=np.int8)
    for j, p in enumerate(allele_freqs):
        dosages[:, j] = rng.binomial(2, p, size=n).astype(np.int8)
    positions = start + spacing * np.arange(m)
    chroms = np.array([chrom] * m, dtype=object)
    return GenotypeMatrix(list(sample_ids), chroms, positions, dosages)
