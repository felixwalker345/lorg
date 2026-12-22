"""Four populations with contrasting conservation profiles, on a shared site set.

Every population is genotyped at the same sites, so private alleles (alt present
in one population, absent in all others) are well defined. POP_CRITICAL is
small, inbred and allele-poor (Critically Endangered); POP_STABLE is the
opposite; POP_UNIQUE carries a dedicated block of private alleles.
"""

from __future__ import annotations

import numpy as np

from src.vcf_parser import GenotypeMatrix

N_SHARED = 1600
N_PRIVATE_PER_POP = 120
N_IND = 12

PROFILES = {
    "POP_CRITICAL": dict(drift=0.18, inbreeding=0.35, div=0.45, census=40, threat="CR"),
    "POP_UNIQUE":   dict(drift=0.12, inbreeding=0.10, div=1.00, census=300, threat="EN"),
    "POP_MODERATE": dict(drift=0.10, inbreeding=0.08, div=0.80, census=800, threat="VU"),
    "POP_STABLE":   dict(drift=0.08, inbreeding=0.01, div=1.00, census=5000, threat="LC"),
}


def _draw(freqs, inbreeding, rng):
    dos = rng.binomial(2, freqs, size=(N_IND, len(freqs))).astype(np.int8)
    if inbreeding > 0:
        het = dos == 1
        flip = het & (rng.random(dos.shape) < inbreeding)
        to_alt = rng.random(dos.shape) < freqs[None, :]
        dos[flip & to_alt] = 2
        dos[flip & ~to_alt] = 0
    return dos


def make_demo(seed: int = 5):
    rng = np.random.default_rng(seed)
    names = list(PROFILES)
    n_total = N_SHARED + N_PRIVATE_PER_POP * len(names)
    anc = rng.uniform(0.1, 0.5, size=N_SHARED)
    positions = 10_000 + 5_000 * np.arange(n_total)
    chroms = np.array(["chr1"] * n_total, dtype=object)

    pops: dict[str, GenotypeMatrix] = {}
    metadata: dict[str, dict] = {}
    for i, name in enumerate(names):
        pr = PROFILES[name]
        # Shared block.
        f_shared = np.clip(anc + rng.normal(0, pr["drift"], size=N_SHARED), 0, 1) * pr["div"]
        # Private blocks: only this population is polymorphic in its own block.
        f_private = np.zeros(N_PRIVATE_PER_POP * len(names))
        s = i * N_PRIVATE_PER_POP
        f_private[s:s + N_PRIVATE_PER_POP] = rng.uniform(0.15, 0.45, size=N_PRIVATE_PER_POP)
        freqs = np.concatenate([f_shared, f_private])
        dos = _draw(freqs, pr["inbreeding"], rng)
        sample_ids = [f"{name}_{k}" for k in range(N_IND)]
        pops[name] = GenotypeMatrix(sample_ids, chroms, positions, dos)
        metadata[name] = {"census_size": pr["census"], "threat_status": pr["threat"]}
    return pops, metadata
