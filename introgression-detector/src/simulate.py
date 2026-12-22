"""Four-population demo with planted P3->P2 gene flow.

P3 is diverged from P1 and P2. In the middle third of the first chromosome P2
takes most of its alleles from P3, which makes an excess of ABBA over BABA and so
a positive Patterson's D in that region. This is an easy positive control with
independent sites, not a guide to power on real data.
"""

from __future__ import annotations

import numpy as np

from src.vcf_parser import GenotypeMatrix

N_PER_POP = 10
N_SITES = 12_000
CHROM_LENGTH = 3_000_000
POPS = ["pop1", "pop2", "pop3", "outgroup"]
ALPHA_BACKGROUND = 0.0   # P3->P2 gene flow outside the introgressed region
ALPHA_REGION = 0.85      # and inside it
P3_DIVERGENCE = 0.25     # P3 is an outgroup to P1 and P2, which drift by 0.08


def _drift(freq, rng, sigma=0.08):
    return np.clip(freq + rng.normal(0, sigma, size=freq.shape), 0.0, 1.0)


# Damaged-data demo: invariant sites matter, because damage makes some look variable.
N_INVARIANT = 150_000
DAMAGE_RATE = 0.10       # per call; heavy, so that the demo shows the problem clearly


def make_damaged(seed: int = 3, damaged_pops=("pop2",), rate: float = DAMAGE_RATE,
                 flow: float = 0.0, all_sites: bool = False):
    """Pseudo-haploid damaged samples, as a variants-only VCF would show them.

    ``flow`` is the fraction of sites where P2 takes P3's allele. Two thirds of
    variable sites are transitions. With ``all_sites`` the invariant sites are
    kept in full, as in an all-sites VCF.
    """
    rng = np.random.default_rng(seed)
    n = N_SITES + N_INVARIANT
    f_anc = rng.uniform(0.05, 0.5, size=N_SITES)
    p1, p2 = _drift(f_anc, rng), _drift(f_anc, rng)
    p3 = _drift(f_anc, rng, sigma=P3_DIVERGENCE)
    p2 = np.where(rng.random(N_SITES) < flow, p3, p2)
    derived = {k: np.concatenate([v, np.zeros(N_INVARIANT)])
               for k, v in zip(POPS, (p1, p2, p3, np.zeros(N_SITES)))}

    # Ancestral and derived bases. Invariant sites that can never show damage
    # (ancestral A or T) would not appear, so all invariant sites here are C or G.
    transition = np.concatenate([rng.random(N_SITES) < 2 / 3, np.ones(N_INVARIANT, bool)])
    anc = np.concatenate([rng.choice(list("ACGT"), N_SITES), rng.choice(list("CG"), N_INVARIANT)])
    der = np.where(transition, [dict(zip("ACGT", "GTAC"))[b] for b in anc],
                   [dict(zip("ACGT", "CATA"))[b] for b in anc])
    ref_is_anc = rng.random(n) < 0.7
    ref_is_anc[N_SITES:] = True
    ref, alt = np.where(ref_is_anc, anc, der), np.where(ref_is_anc, der, anc)

    sample_ids, pop_map, rates, calls = [], {}, {}, []
    for pop in POPS:
        f_alt = np.where(ref_is_anc, derived[pop], 1 - derived[pop])
        for k in range(N_PER_POP):
            sid = f"{pop}_{k}"
            sample_ids.append(sid)
            pop_map[sid] = pop
            if pop not in damaged_pops:
                calls.append(rng.binomial(2, f_alt))
                continue
            rates[sid] = rate
            is_alt = rng.random(n) < f_alt                  # one read per site
            base = np.where(is_alt, alt, ref)
            hit = rng.random(n) < rate
            base = np.where(hit & (base == "C"), "T", np.where(hit & (base == "G"), "A", base))
            # At a transversion, damage makes a third allele; callers drop that read.
            calls.append(np.where(base == alt, 2, np.where(base == ref, 0, -1)))
    dosages = np.array(calls, dtype=np.int8)
    order = rng.permutation(n)                              # mix in invariant sites
    keep = order if all_sites else order[(dosages[:, order] > 0).any(axis=0)]
    positions = np.sort(rng.choice(np.arange(1000, 50 * CHROM_LENGTH), len(keep), replace=False))
    gm = GenotypeMatrix(sample_ids, np.array(["chr1"] * len(keep), dtype=object), positions,
                        dosages[:, keep], ref[keep].astype(object), alt[keep].astype(object))
    return gm, {"pop_map": pop_map, "damage_rates": rates, "flow": flow}


def make_demo(seed: int = 3):
    rng = np.random.default_rng(seed)
    positions = np.sort(rng.choice(np.arange(1000, CHROM_LENGTH), size=N_SITES,
                                   replace=False))
    lo, hi = CHROM_LENGTH / 3.0, 2.0 * CHROM_LENGTH / 3.0
    introgressed = (positions >= lo) & (positions <= hi)

    f_anc = rng.uniform(0.05, 0.5, size=N_SITES)
    p1 = _drift(f_anc, rng)
    p3 = _drift(f_anc, rng, sigma=P3_DIVERGENCE)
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
