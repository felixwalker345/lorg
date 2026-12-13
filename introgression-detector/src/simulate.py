"""Four-population demo with planted P3->P2 gene flow.

Sites in the middle third of the chromosome carry introgressed alleles: P2's
derived-allele frequency is pulled toward P3's, which creates an excess of ABBA
over BABA and so a positive Patterson's D, concentrated in that region.
"""

from __future__ import annotations

import numpy as np

from src.vcf_parser import GenotypeMatrix

N_PER_POP = 10
N_SITES = 5000
CHROM_LENGTH = 3_000_000
POPS = ["pop1", "pop2", "pop3", "outgroup"]
ALPHA_BACKGROUND = 0.25  # genome-wide P3->P2 gene flow
ALPHA_REGION = 0.85      # stronger flow in the introgressed region


def _drift(freq, rng, sigma=0.08):
    return np.clip(freq + rng.normal(0, sigma, size=freq.shape), 0.0, 1.0)


def make_demo(seed: int = 3):
    rng = np.random.default_rng(seed)
    positions = np.sort(rng.choice(np.arange(1000, CHROM_LENGTH), size=N_SITES,
                                   replace=False))
    lo, hi = CHROM_LENGTH / 3.0, 2.0 * CHROM_LENGTH / 3.0
    introgressed = (positions >= lo) & (positions <= hi)

    f_anc = rng.uniform(0.05, 0.5, size=N_SITES)
    p1 = _drift(f_anc, rng)
    p3 = _drift(f_anc, rng)
    p2 = _drift(f_anc, rng)
    alpha = np.where(introgressed, ALPHA_REGION, ALPHA_BACKGROUND)
    take = rng.random(N_SITES) < alpha
    p2 = np.where(take, p3, p2)              # gene flow: P2 adopts P3's allele
    p_out = np.zeros(N_SITES)                # outgroup fixed ancestral

    freqs = {"pop1": p1, "pop2": p2, "pop3": p3, "outgroup": p_out}
    sample_ids: list[str] = []
    cols = []
    pop_map: dict[str, str] = {}
    for pop in POPS:
        for k in range(N_PER_POP):
            sid = f"{pop}_{k}"
            sample_ids.append(sid)
            pop_map[sid] = pop
            cols.append(rng.binomial(2, freqs[pop]).astype(np.int8))
    dosages = np.array(cols, dtype=np.int8)  # (n_samples, n_sites)
    chroms = np.array(["chr1"] * N_SITES, dtype=object)
    gm = GenotypeMatrix(sample_ids, chroms, positions, dosages)
    truth = {"pop_map": pop_map, "introgressed_region": (int(lo), int(hi))}
    return gm, truth
