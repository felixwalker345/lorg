"""Parse a VCF into a genotype dosage matrix, and simulate HWE populations.

This module is intentionally self-contained (standard library + numpy only) so
each tool directory can ship its own copy and run from its own working
directory without a shared install. The object it produces — a
``GenotypeMatrix`` of alt-allele dosages (0/1/2, missing = -1) — is the common
currency every population-genetics tool in this toolkit consumes.
"""

from __future__ import annotations

import gzip
import logging
from dataclasses import dataclass

import numpy as np

MISSING = -1

logger = logging.getLogger(__name__)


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
    refs: np.ndarray | None = None
    alts: np.ndarray | None = None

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

    def site_keys(self) -> list[tuple]:
        """(chrom, pos, ref, alt) per site; alleles are None if not recorded."""
        n = self.n_sites
        refs = self.refs if self.refs is not None else [None] * n
        alts = self.alts if self.alts is not None else [None] * n
        return list(zip(self.chroms.tolist(), self.positions.tolist(), refs, alts))

    def take_sites(self, idx) -> "GenotypeMatrix":
        return GenotypeMatrix(
            self.sample_ids, self.chroms[idx], self.positions[idx], self.dosages[:, idx],
            None if self.refs is None else self.refs[idx],
            None if self.alts is None else self.alts[idx])


def align_sites(matrices: list[GenotypeMatrix]) -> list[GenotypeMatrix]:
    """Restrict matrices to the sites (chrom, pos, ref, alt) present in all of them.

    A site absent from one file may be uncalled or may be fixed for the
    reference; a VCF does not say which, so it is dropped, not guessed.
    """
    indexes = []
    for m in matrices:
        index: dict[tuple, int] = {}
        for i, key in enumerate(m.site_keys()):
            index.setdefault(key, i)
        indexes.append(index)
    shared = [k for k in indexes[0] if all(k in ix for ix in indexes[1:])]
    if not shared:
        raise ValueError("the VCFs share no sites (chrom, pos, ref, alt); "
                         "call all populations jointly")
    largest = max(m.n_sites for m in matrices)
    if len(shared) < largest:
        logger.warning("Using %d sites shared by every VCF (largest file has %d). "
                       "Private alleles are lost if files list only their own variants.",
                       len(shared), largest)
    return [m.take_sites(np.array([ix[k] for k in shared], dtype=int))
            for m, ix in zip(matrices, indexes)]


def _dosage(gt: str, haploid_ok: bool = False) -> int:
    """Alt-allele count of a diploid call; partial calls are missing.

    A haploid call is missing too, or with ``haploid_ok`` a homozygote: counting
    ``1`` as dosage 1 would turn it into a heterozygote.
    """
    alleles = gt.replace("|", "/").split("/")
    if haploid_ok and len(alleles) == 1:
        alleles *= 2
    if len(alleles) != 2 or not all(a.isdigit() for a in alleles):
        return MISSING
    return sum(int(a) > 0 for a in alleles)


def parse_vcf(
    path: str,
    min_gq: int = 0,
    min_dp: int = 0,
    haploid_ok: bool = False,
) -> GenotypeMatrix:
    """Parse a (optionally gzipped) VCF into a :class:`GenotypeMatrix`.

    Parameters
    ----------
    path:
        VCF path, plain or ``.gz``.
    min_gq, min_dp:
        Per-genotype GQ / DP floors. A genotype below either is set to missing.
    haploid_ok:
        Read haploid calls as homozygotes. Right for allele frequencies, wrong for
        anything that counts heterozygotes.

    Only bi-allelic SNPs are kept: indels and multi-allelic sites are skipped.
    """
    opener = gzip.open if str(path).endswith(".gz") else open
    samples: list[str] = []
    chroms: list[str] = []
    positions: list[int] = []
    rows: list[list[int]] = []
    refs: list[str] = []
    alts: list[str] = []
    n_haploid = 0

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
            ref, alt = cols[3].upper(), cols[4].upper()
            if ref not in "ACGT" or alt not in "ACGT" or len(ref) != 1 or len(alt) != 1:
                continue
            fmt = cols[8].split(":")
            gt_i = fmt.index("GT") if "GT" in fmt else 0
            gq_i = fmt.index("GQ") if "GQ" in fmt else None
            dp_i = fmt.index("DP") if "DP" in fmt else None

            site = []
            for s in cols[9:9 + len(samples)]:
                parts = s.split(":")
                dose = _dosage(parts[gt_i], haploid_ok) if gt_i < len(parts) else MISSING
                n_haploid += gt_i < len(parts) and parts[gt_i].isdigit()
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
            refs.append(ref)
            alts.append(alt)

    if n_haploid and not haploid_ok:
        logger.warning("%d haploid genotype calls treated as missing.", n_haploid)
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
        refs=np.array(refs, dtype=object),
        alts=np.array(alts, dtype=object),
    )


def write_vcf(path: str, matrix: GenotypeMatrix) -> None:
    """Write a minimal VCF (GT only) — used by demo helpers and tests."""
    lines = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    header = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
    header += matrix.sample_ids
    lines.append("\t".join(header))
    gt_map = {0: "0/0", 1: "0/1", 2: "1/1", MISSING: "./."}
    for j in range(matrix.n_sites):
        row = [str(matrix.chroms[j]), str(int(matrix.positions[j])), ".",
               "A" if matrix.refs is None else matrix.refs[j],
               "G" if matrix.alts is None else matrix.alts[j], ".", "PASS", ".", "GT"]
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
