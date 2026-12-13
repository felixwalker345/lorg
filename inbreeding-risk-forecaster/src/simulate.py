"""Synthetic inbred population with planted runs of homozygosity.

Each individual carries several multi-Mb homozygous tracts on a small genome so
that a window-based ROH scan recovers an elevated F_ROH (the hallmark of recent
inbreeding in a small population).
"""

from __future__ import annotations

import numpy as np

from src.vcf_parser import GenotypeMatrix

N_INDIVIDUALS = 15
N_CHROMS = 3
CHROM_LENGTH = 40_000_000
SNPS_PER_CHROM = 800           # ~50 kb spacing
GENOME_LENGTH = N_CHROMS * CHROM_LENGTH
TARGET_FROH = 0.22             # planted genome fraction in ROH (approx)


def make_demo(seed: int = 11) -> tuple[GenotypeMatrix, dict]:
    rng = np.random.default_rng(seed)
    freqs = rng.uniform(0.15, 0.45, size=SNPS_PER_CHROM)

    all_dos = []
    all_pos = []
    all_chr = []
    for c in range(N_CHROMS):
        positions = np.sort(rng.choice(np.arange(10_000, CHROM_LENGTH - 10_000),
                                       size=SNPS_PER_CHROM, replace=False))
        chrom_dos = np.empty((N_INDIVIDUALS, SNPS_PER_CHROM), dtype=np.int8)
        for ind in range(N_INDIVIDUALS):
            dose = rng.binomial(2, freqs).astype(np.int8)
            # Plant 1-2 long ROH tracts per chromosome for most individuals.
            n_roh = rng.integers(1, 3) if ind < N_INDIVIDUALS - 2 else 0
            for _ in range(int(n_roh)):
                frac_start = rng.uniform(0.05, 0.75)
                frac_len = rng.uniform(0.10, 0.22)   # 4-9 Mb
                lo = CHROM_LENGTH * frac_start
                hi = CHROM_LENGTH * (frac_start + frac_len)
                in_roh = (positions >= lo) & (positions <= hi)
                # Force homozygous: collapse heterozygotes to a homozygous call.
                homo = np.where(rng.random(in_roh.sum()) < freqs[in_roh], 2, 0).astype(np.int8)
                dose[in_roh] = homo
            chrom_dos[ind] = dose
        all_dos.append(chrom_dos)
        all_pos.append(positions)
        all_chr.append(np.array([f"chr{c+1}"] * SNPS_PER_CHROM, dtype=object))

    dosages = np.concatenate(all_dos, axis=1)
    positions = np.concatenate(all_pos)
    chroms = np.concatenate(all_chr)
    sample_ids = [f"IND_{k+1:02d}" for k in range(N_INDIVIDUALS)]
    truth = {"genome_length": GENOME_LENGTH, "target_froh": TARGET_FROH}
    return GenotypeMatrix(sample_ids, chroms, positions, dosages), truth
