"""Kinship Coefficient Calculator — pipeline orchestrator.

Baseline: KING / READ / lcMLkin estimate kinship from genotype data. The tool
estimates kinship from diploid calls, skipping missing ones, and gives a
relationship class per pair. It does not handle pseudo-haploid calls. KING-robust
is the default because it needs no allele-frequency estimates (which are
unreliable from a handful of genomes).

Three estimators are offered:
  * ``KING``  — KING-robust kinship (Manichaikul et al. 2010). Default.
  * ``genomic_relatedness`` — GCTA-style genomic relationship matrix, halved.
  * ``IBD``   — Milligan/PLINK method-of-moments IBD proportions (z0,z1,z2).
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import numpy as np

from src import __version__
from src import pipeline_popgen as pg
from src.config import MIN_SNPS
from src.models import KinshipMethod, RelationshipClass
from src.report import write_outputs

logger = logging.getLogger(__name__)


def run_pipeline(
    vcf_path: Path | None,
    output_dir: Path,
    demo: bool = False,
    method: str = "KING",
    min_kinship: float = 0.0442,
    no_plot: bool = False,
) -> dict:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info("=== Kinship Coefficient Calculator v%s ===", __version__)

    if demo:
        from src.simulate import make_demo
        gm = make_demo()
        logger.info("Demo: %d samples, %d SNPs", gm.n_samples, gm.n_sites)
    else:
        if vcf_path is None:
            raise ValueError("a VCF path is required unless --demo is given")
        from src.vcf_parser import parse_vcf
        gm = parse_vcf(str(vcf_path))
        logger.info("Parsed %d samples, %d SNPs", gm.n_samples, gm.n_sites)

    if gm.n_samples < 2:
        raise ValueError("need at least two samples to compute kinship")
    if gm.n_sites < MIN_SNPS:
        logger.warning("Only %d SNPs (<%d recommended); estimates are noisier.",
                       gm.n_sites, MIN_SNPS)

    mat = pg.as_float_matrix(gm.dosages)  # (sites, samples), nan = missing
    names = gm.sample_ids

    if method == "KING":
        kin, pairs = _king(mat, names)
    elif method == "genomic_relatedness":
        kin, pairs = _grm(mat, names)
    elif method == "IBD":
        kin, pairs = _ibd(mat, names)
    else:
        raise ValueError(f"unknown method: {method}")

    pair_dicts = [_pair_to_dict(p, method) for p in pairs]
    n_unknown = sum(p["kinship_coefficient"] is None for p in pair_dicts)
    if n_unknown:
        logger.warning("%d of %d pairs could not be estimated (no heterozygous or no "
                       "shared calls); pseudo-haploid data needs READ or lcMLkin.",
                       n_unknown, len(pair_dicts))
    related = [p for p in pair_dicts if p["kinship_coefficient"] is not None
               and p["kinship_coefficient"] >= min_kinship]
    related.sort(key=lambda p: p["kinship_coefficient"], reverse=True)

    output_files = write_outputs(output_dir, related, len(pair_dicts), n_unknown, kin, names,
                                 method, min_kinship, no_plot)

    return {
        "kinship_pairs": related,
        "n_samples": gm.n_samples,
        "method": method,
        "output_files": output_files,
        "pipeline_version": __version__,
    }


# --------------------------------------------------------------------------- #
# Estimators                                                                   #
# --------------------------------------------------------------------------- #

def _king(mat, names):
    kin, _ = pg.king_kinship(mat, names)
    pairs = []
    n = len(names)
    for i in range(n):
        for j in range(i + 1, n):
            pairs.append({
                "sample_a": names[i], "sample_b": names[j],
                "kinship_coefficient": float(kin[i, j]),
                "ibd0": None, "ibd1": None, "ibd2": None,
            })
    return kin, pairs


def _grm(mat, names):
    """GCTA genomic relationship, halved to a kinship scale."""
    freq = pg.allele_frequencies(mat)
    keep = np.flatnonzero((freq > 0.01) & (freq < 0.99))
    sub = mat[keep]
    p = freq[keep]
    denom = 2.0 * p * (1.0 - p)
    centred = sub - 2.0 * p[:, None]
    z = centred / np.sqrt(denom)[:, None]
    n = len(names)
    kin = np.full((n, n), np.nan)
    pairs = []
    for i in range(n):
        kin[i, i] = 0.5
        for j in range(i + 1, n):
            both = ~np.isnan(z[:, i]) & ~np.isnan(z[:, j])
            grm = float(np.mean(z[both, i] * z[both, j])) if both.any() else float("nan")
            kin[i, j] = kin[j, i] = grm / 2.0
            pairs.append({
                "sample_a": names[i], "sample_b": names[j],
                "kinship_coefficient": grm / 2.0,
                "ibd0": None, "ibd1": None, "ibd2": None,
            })
    return kin, pairs


def _ibd(mat, names):
    """Milligan/PLINK method-of-moments IBD proportions from allele freqs.

    Per-marker IBS-state probabilities under each IBD state give a closed form:
        z0 = N_IBS0 / Σ 2p^2q^2
        z1 = (N_IBS1 - z0·Σ(4p^3q + 4pq^3)) / Σ 2pq
        z2 = 1 - z0 - z1
    and kinship = z1/4 + z2/2.
    """
    freq = pg.allele_frequencies(mat)
    keep = np.flatnonzero((freq > 0.01) & (freq < 0.99))
    sub = mat[keep]
    p = freq[keep]
    q = 1.0 - p
    e00 = 2.0 * p**2 * q**2
    e01 = 4.0 * p**3 * q + 4.0 * p * q**3
    e11 = 2.0 * p * q

    n = len(names)
    kin = np.full((n, n), np.nan)
    pairs = []
    for i in range(n):
        kin[i, i] = 0.5
        for j in range(i + 1, n):
            gi, gj = sub[:, i], sub[:, j]
            both = ~np.isnan(gi) & ~np.isnan(gj)
            a, b = gi[both], gj[both]
            ibs0 = (((a == 0) & (b == 2)) | ((a == 2) & (b == 0)))
            ibs2 = (a == b)
            ibs1 = ~ibs0 & ~ibs2
            if not both.any():
                pairs.append({"sample_a": names[i], "sample_b": names[j],
                              "kinship_coefficient": float("nan"),
                              "ibd0": None, "ibd1": None, "ibd2": None})
                continue
            sum00 = float(np.sum(e00[both]))
            sum01 = float(np.sum(e01[both]))
            sum11 = float(np.sum(e11[both]))
            z0 = np.sum(ibs0) / sum00 if sum00 > 0 else 0.0
            z1 = (np.sum(ibs1) - z0 * sum01) / sum11 if sum11 > 0 else 0.0
            z0 = min(max(z0, 0.0), 1.0)
            z1 = min(max(z1, 0.0), 1.0 - z0)
            z2 = 1.0 - z0 - z1
            phi = z1 / 4.0 + z2 / 2.0
            kin[i, j] = kin[j, i] = phi
            pairs.append({
                "sample_a": names[i], "sample_b": names[j],
                "kinship_coefficient": float(phi),
                "ibd0": float(z0), "ibd1": float(z1), "ibd2": float(z2),
            })
    return kin, pairs


def _pair_to_dict(p: dict, method: str) -> dict:
    phi = p["kinship_coefficient"]
    rel = pg.classify_relationship(phi)
    return {
        "sample_a": p["sample_a"],
        "sample_b": p["sample_b"],
        "kinship_coefficient": None if np.isnan(phi) else round(float(phi), 5),
        "ibd0": None if p["ibd0"] is None else round(p["ibd0"], 4),
        "ibd1": None if p["ibd1"] is None else round(p["ibd1"], 4),
        "ibd2": None if p["ibd2"] is None else round(p["ibd2"], 4),
        "relationship_class": RelationshipClass(rel).value,
        "method": KinshipMethod(method).value,
    }


def main(argv: list[str] | None = None) -> int:
    """Entry point delegated from main.py."""
    import importlib.util
    run_path = Path(__file__).parent.parent / "run_calculator.py"
    spec = importlib.util.spec_from_file_location("run_calculator", run_path)
    if spec is None or spec.loader is None:
        print(f"ERROR: Cannot find run_calculator.py at {run_path}", file=sys.stderr)
        return 1
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # type: ignore[union-attr]
    return module.main(argv)
