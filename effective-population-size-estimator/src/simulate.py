"""Coalescent-equilibrium demo data with a known Ne.

Under the standard neutral model the folded/unfolded site-frequency spectrum has
E[count of sites with i derived copies] = theta / i, with theta = 4 Ne mu L.
Drawing sites this way (and assigning derived alleles to chromosomes
independently at each site, i.e. unlinked) gives data from which Watterson's and
Tajima's estimators recover the planted Ne. The sites carry no linkage, so the
LD estimator correctly reports the signal as unresolved on this demo.
"""

from __future__ import annotations

import numpy as np

from src.vcf_parser import GenotypeMatrix

TRUE_NE = 8000
MU = 1.25e-8
GENOME_LENGTH = 300_000      # bp surveyed (kept small so the demo is light)
N_INDIVIDUALS = 20


def make_demo(seed: int = 7) -> tuple[GenotypeMatrix, dict]:
    rng = np.random.default_rng(seed)
    n_ind = N_INDIVIDUALS
    n_chrom = 2 * n_ind
    theta_total = 4.0 * TRUE_NE * MU * GENOME_LENGTH  # expected Watterson S / a1 scale

    dosage_cols: list[np.ndarray] = []
    for i in range(1, n_chrom):
        n_sites_i = rng.poisson(theta_total / i)
        for _ in range(int(n_sites_i)):
            chroms = np.zeros(n_chrom, dtype=np.int8)
            chroms[:i] = 1
            rng.shuffle(chroms)                      # independent assignment → unlinked
            dose = chroms[0::2] + chroms[1::2]       # pair chromosomes into diploids
            dosage_cols.append(dose.astype(np.int8))

    if not dosage_cols:
        raise RuntimeError("demo produced no segregating sites")

    dosages = np.array(dosage_cols, dtype=np.int8).T  # (n_ind, n_sites)
    n_sites = dosages.shape[1]
    # Spread sites across the surveyed genome so span ~= GENOME_LENGTH.
    positions = np.sort(rng.choice(GENOME_LENGTH, size=n_sites, replace=False)) + 1
    chroms = np.where(positions <= GENOME_LENGTH // 2, "chr1", "chr2").astype(object)
    sample_ids = [f"IND_{k+1:02d}" for k in range(n_ind)]
    truth = {"true_ne": TRUE_NE, "mutation_rate": MU,
             "genome_length": GENOME_LENGTH, "n_sites": n_sites}
    return GenotypeMatrix(sample_ids, chroms, positions, dosages), truth
