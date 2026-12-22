"""Effective Population Size Estimator — pipeline orchestrator.

Baseline: NeEstimator and PSMC. Methods:

  * ``watterson`` — Ne from theta_W = S / a1, via theta = 4 Ne mu L. Default.
  * ``tajima``    — Ne from theta_pi (mean pairwise differences).
  * ``ld_based``  — Ne from drift LD, Waples (2006) sample-size correction.
  * ``psmc``      — a full PSMC HMM is out of scope here; reported as a stub.

Intervals: Poisson S for Watterson, a site bootstrap for Tajima, a jackknife over
individuals for LD. The first two ignore linkage between sites, so they are too
narrow on real, linked data.
"""

from __future__ import annotations

import logging
import math
import sys
from pathlib import Path

import numpy as np

from src import __version__
from src import pipeline_popgen as pg
from src.config import (CI_PERCENTILE_LOWER, CI_PERCENTILE_UPPER,
                        DEFAULT_MUTATION_RATE)
from src.report import write_outputs

logger = logging.getLogger(__name__)

_NE_MAX = 1e7


def run_pipeline(
    vcf_path: Path | None,
    output_dir: Path,
    demo: bool = False,
    method: str = "watterson",
    generation_time: float = 30.0,
    mutation_rate: float = DEFAULT_MUTATION_RATE,
    no_plot: bool = False,
    callable_length: int | None = None,
) -> dict:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info("=== Effective Population Size Estimator v%s ===", __version__)

    if demo:
        from src.simulate import make_demo
        gm, truth = make_demo()
        mutation_rate = truth["mutation_rate"]
        genome_length = truth["genome_length"]
        logger.info("Demo: planted Ne=%d, %d samples, %d sites",
                    truth["true_ne"], gm.n_samples, gm.n_sites)
    else:
        if vcf_path is None:
            raise ValueError("a VCF path is required unless --demo is given")
        from src.vcf_parser import parse_vcf
        gm = parse_vcf(str(vcf_path))
        if gm.n_sites == 0:
            raise ValueError("no usable variants in VCF")
        genome_length = callable_length or max(_variant_span(gm), gm.n_sites)
        if callable_length is None:
            logger.warning("Surveyed length approximated from variant span (%d bp); "
                           "theta-based Ne is wrong unless that is the callable "
                           "length. Set --callable-length.", genome_length)
        truth = None

    mat = pg.as_float_matrix(gm.dosages)

    estimates = [
        _watterson_ne(mat, genome_length, mutation_rate, generation_time),
        _tajima_ne(mat, genome_length, mutation_rate, generation_time),
        _ld_ne(mat, gm.chroms, generation_time),
        _psmc_stub(generation_time),
    ]
    for e in estimates:
        e["primary"] = (e["method"] == method)
    if truth is not None:
        for e in estimates:
            e["true_ne_planted"] = truth["true_ne"]

    sfs = _folded_sfs(mat)
    output_files = write_outputs(output_dir, estimates, sfs, no_plot)

    return {
        "estimates": estimates,
        "sfs": sfs,
        "temporal_profile": None,
        "output_files": output_files,
        "pipeline_version": __version__,
    }


def _variant_span(gm) -> int:
    """Variant span summed over chromosomes."""
    return sum(int(np.ptp(gm.positions[gm.chroms == c])) + 1
               for c in dict.fromkeys(gm.chroms.tolist()))


def _theta_to_ne(theta_persite: float, mu: float) -> float:
    if mu <= 0:
        return float("nan")
    return min(theta_persite / (4.0 * mu), _NE_MAX)


def _watterson_ne(mat, L, mu, gen_time) -> dict:
    div = pg.diversity(mat)
    theta_persite = div.theta_watterson / L
    ne = _theta_to_ne(theta_persite, mu)
    # theta_W is proportional to the number of segregating sites S, which is
    # Poisson; a 95 % CI follows from SE(S) = sqrt(S), so Ne scales by 1 +/- 1.96/sqrt(S).
    s = div.n_segregating
    if ne is None or s < 1:
        lo = hi = None
    else:
        rel = 1.96 / math.sqrt(s)
        lo = round(max(ne * (1 - rel), 0.0), 1)
        hi = round(min(ne * (1 + rel), _NE_MAX), 1)
    return _mk("watterson", ne, lo, hi, theta_persite, gen_time)


def _tajima_ne(mat, L, mu, gen_time) -> dict:
    div = pg.diversity(mat)
    theta_persite = div.theta_pi / L
    ne = _theta_to_ne(theta_persite, mu)
    lo, hi = _bootstrap_theta_ne(mat, L, mu, which="tajima")
    return _mk("tajima", ne, lo, hi, theta_persite, gen_time)


def _ld_ne(mat, chroms, gen_time) -> dict:
    try:
        res = pg.ne_from_ld(mat, chroms)
    except ValueError as exc:
        return _mk("ld_based", None, None, None, None, gen_time, note=str(exc))
    lower = round(res["ne_lower"], 1) if math.isfinite(res["ne_lower"]) else None
    if not res["resolved"]:
        return _mk("ld_based", None, lower, None, None, gen_time,
                   note="unresolved: the 95% interval includes an infinite Ne")
    return _mk("ld_based", res["ne"], lower, round(res["ne_upper"], 1), None, gen_time,
               note=f"r2_drift={res['r2_drift']:.4g}, pairs={res['n_variant_pairs']}")


def _psmc_stub(gen_time) -> dict:
    return _mk("psmc", None, None, None, None, gen_time,
               note="PSMC HMM not implemented in this toolkit; use the PSMC "
                    "software directly for a diploid-heterozygosity trajectory")


def _folded_sfs(mat) -> dict:
    freq = pg.allele_frequencies(mat)
    n_chrom = int(np.nanmax(2 * np.sum(~np.isnan(mat), axis=1))) if mat.size else 0
    counts = [0] * max(n_chrom - 1, 1)
    for row in mat:
        called = np.sum(~np.isnan(row))
        if called < 1:
            continue
        minor = int(min(np.nansum(row), 2 * called - np.nansum(row)))
        if 1 <= minor <= len(counts):
            counts[minor - 1] += 1
    return {"counts": counts[:max(n_chrom // 2, 1)], "n_chrom": n_chrom, "folded": True}


def _bootstrap_theta_ne(mat, L, mu, which: str, reps: int = 200,
                        seed: int = 0) -> tuple[float | None, float | None]:
    rng = np.random.default_rng(seed)
    n_sites = mat.shape[0]
    if n_sites < 5:
        return None, None
    vals = []
    for _ in range(reps):
        idx = rng.integers(0, n_sites, size=n_sites)
        try:
            div = pg.diversity(mat[idx])
        except ValueError:
            continue
        theta = div.theta_watterson if which == "watterson" else div.theta_pi
        vals.append(_theta_to_ne(theta / L, mu))
    if not vals:
        return None, None
    return (round(float(np.percentile(vals, CI_PERCENTILE_LOWER)), 1),
            round(float(np.percentile(vals, CI_PERCENTILE_UPPER)), 1))


def _mk(method, ne, lo, hi, theta, gen_time, note: str | None = None) -> dict:
    return {
        "method": method,
        "ne": None if ne is None else round(float(ne), 1),
        "ne_lower_ci": lo,
        "ne_upper_ci": hi,
        "theta": None if theta is None else float(f"{theta:.6g}"),
        "generation_time": gen_time,
        "note": note,
    }


def main(argv: list[str] | None = None) -> int:
    import importlib.util
    run_path = Path(__file__).parent.parent / "run_estimator.py"
    spec = importlib.util.spec_from_file_location("run_estimator", run_path)
    if spec is None or spec.loader is None:
        print(f"ERROR: Cannot find run_estimator.py at {run_path}", file=sys.stderr)
        return 1
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # type: ignore[union-attr]
    return module.main(argv)
