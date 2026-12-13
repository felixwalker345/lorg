"""Synthetic pedigree for the demo: known kinship relationships to recover."""

from __future__ import annotations

import numpy as np

from src.vcf_parser import GenotypeMatrix

# The relationships the demo plants, for the summary and for tests.
EXPECTED = {
    ("FOUNDER_A", "DUP_A"): 0.5,       # duplicate sample
    ("FOUNDER_A", "CHILD_AB"): 0.25,   # parent-child
    ("FOUNDER_B", "CHILD_AB"): 0.25,   # parent-child
    ("FOUNDER_A", "FOUNDER_B"): 0.0,   # unrelated founders
    ("UNREL", "FOUNDER_A"): 0.0,       # unrelated
}


def _transmit(parent: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """One allele transmitted per site: P(allele = 1) = dosage / 2 (Mendelian)."""
    return (rng.random(parent.shape) < parent / 2.0).astype(np.int8)


def make_demo(n_snps: int = 4000, seed: int = 42) -> GenotypeMatrix:
    """Five samples: two unrelated founders, their child, a duplicate, an unrelated.

    Allele frequencies are drawn in 0.1-0.5 so every sample is rich in
    heterozygous sites, which is what the KING-robust estimator needs.
    """
    rng = np.random.default_rng(seed)
    freqs = rng.uniform(0.10, 0.50, size=n_snps)

    founder_a = rng.binomial(2, freqs).astype(np.int8)
    founder_b = rng.binomial(2, freqs).astype(np.int8)
    child = (_transmit(founder_a, rng) + _transmit(founder_b, rng)).astype(np.int8)
    dup_a = founder_a.copy()
    unrel = rng.binomial(2, freqs).astype(np.int8)

    sample_ids = ["FOUNDER_A", "FOUNDER_B", "CHILD_AB", "DUP_A", "UNREL"]
    dosages = np.vstack([founder_a, founder_b, child, dup_a, unrel]).astype(np.int8)
    positions = 10_000 + 5_000 * np.arange(n_snps)
    chroms = np.array(["chr1"] * n_snps, dtype=object)
    return GenotypeMatrix(sample_ids, chroms, positions, dosages)
