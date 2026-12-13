"""An inbred recipient population and four candidate donors.

Donors span the trade-off the tool is built to resolve: a near-clone (little to
gain), a very divergent cross-ecotype donor (outbreeding-depression risk), and
two well-matched donors that should rank at the top.
"""

from __future__ import annotations

import numpy as np

from src.vcf_parser import GenotypeMatrix

N_SITES = 1500
N_IND = 10
RECIPIENT = "recipient"


def _draw(freqs, inbreeding, rng, n=N_IND):
    dos = rng.binomial(2, freqs, size=(n, len(freqs))).astype(np.int8)
    if inbreeding > 0:
        het = dos == 1
        flip = het & (rng.random(dos.shape) < inbreeding)
        to_alt = rng.random(dos.shape) < freqs[None, :]
        dos[flip & to_alt] = 2
        dos[flip & ~to_alt] = 0
    return dos


def _mk(freqs, inbreeding, rng, name):
    dos = _draw(freqs, inbreeding, rng)
    positions = 10_000 + 5_000 * np.arange(len(freqs))
    chroms = np.array(["chr1"] * len(freqs), dtype=object)
    ids = [f"{name}_{k}" for k in range(N_IND)]
    return GenotypeMatrix(ids, chroms, positions, dos)


def make_demo(seed: int = 9):
    rng = np.random.default_rng(seed)
    anc = rng.uniform(0.1, 0.5, size=N_SITES)
    # Recipient: inbred, allele-poor (frequencies pushed toward fixation).
    f_recip = np.clip(anc * 0.5 + rng.normal(0, 0.05, N_SITES), 0, 1)
    recipient = _mk(f_recip, inbreeding=0.3, rng=rng, name=RECIPIENT)

    def drifted(sigma, scale=1.0):
        return np.clip(anc * scale + rng.normal(0, sigma, N_SITES), 0, 1)

    donors = {
        # name: (freqs, inbreeding, ecotype_match, distance_km)
        "DONOR_TOOCLOSE":   (drifted(0.04, 0.55), 0.25, True, 20),    # ~ recipient
        "DONOR_IDEAL":      (drifted(0.12, 1.0), 0.05, True, 150),    # diverse, matched
        "DONOR_GOOD":       (drifted(0.10, 0.95), 0.08, True, 400),   # diverse, a bit far
        "DONOR_DIVERGENT":  (drifted(0.30, 1.0), 0.05, False, 1800),  # too divergent, cross-ecotype
    }
    donor_pops = {}
    meta = {}
    for name, (f, inb, eco, dist) in donors.items():
        donor_pops[name] = _mk(f, inb, rng, name)
        meta[name] = {"ecotype_match": eco, "geographic_distance_km": dist}
    return recipient, donor_pops, meta
