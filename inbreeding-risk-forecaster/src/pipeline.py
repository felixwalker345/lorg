"""Inbreeding Risk Forecaster — pipeline orchestrator.

Where most tools measure current inbreeding, this one *projects it forward*.
It measures F_ROH now, takes Ne from linkage disequilibrium between chromosomes
(or, when that is unresolved, from a rougher reading of the length and burden of
runs of homozygosity), and rolls the standard recurrence

    F_t = 1 - (1 - dF)^t * (1 - F_0),   dF = 1 / (2 Ne)

forward to flag how soon the population crosses a critical inbreeding level.
"""

from __future__ import annotations

import logging
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

from src import __version__
from src import pipeline_popgen as pg
from src.config import (CRITICAL_F_THRESHOLD, HIGH_F_THRESHOLD,
                        CRITICAL_NE_THRESHOLD, HIGH_RISK_NE_THRESHOLD, MAX_GAP_KB,
                        MIN_ROH_LENGTH_KB,
                        MODERATE_F_THRESHOLD, MODERATE_NE_THRESHOLD)
from src.models import InbreedingRiskLevel
from src.report import write_outputs

logger = logging.getLogger(__name__)


def run_pipeline(
    vcf_path: Path | None,
    output_dir: Path,
    demo: bool = False,
    min_roh_kb: int = MIN_ROH_LENGTH_KB,
    generation_time: float = 5.0,
    n_generations_forecast: int = 50,
    no_plot: bool = False,
) -> dict:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info("=== Inbreeding Risk Forecaster v%s ===", __version__)

    if demo:
        from src.simulate import make_demo
        gm, truth = make_demo()
        genome_length = truth["genome_length"]
    else:
        if vcf_path is None:
            raise ValueError("a VCF path is required unless --demo is given")
        from src.vcf_parser import parse_vcf
        gm = parse_vcf(str(vcf_path))
        if gm.n_sites == 0:
            raise ValueError("no usable variants in VCF")
        gm = _autosomes(gm)
        genome_length = _genome_length(gm)

    if gm.n_samples < 1:
        raise ValueError("need at least one sample")

    runs = _detect_roh(gm, min_length=min_roh_kb * 1000)
    froh = pg.f_roh(runs, genome_length)
    current_f = float(np.mean([froh.get(s, 0.0) for s in gm.sample_ids]))

    roh_lengths = [r.length for r in runs]
    mean_roh_mb = (float(np.mean(roh_lengths)) / 1e6) if roh_lengths else 0.0
    n_roh_per_ind = len(runs) / gm.n_samples

    mat = pg.as_float_matrix(gm.dosages)
    try:
        fis = pg.diversity(mat).fis
    except ValueError:
        fis = float("nan")

    stats = {
        "population_id": "population",
        "n_samples": gm.n_samples,
        "mean_froh": round(current_f, 4),
        "mean_fis": None if np.isnan(fis) else round(float(fis), 4),
        "mean_fst_to_outgroup": None,
        "mean_roh_length_mb": round(mean_roh_mb, 3),
        "n_roh_per_individual": round(n_roh_per_ind, 2),
        "proportion_genome_in_roh": round(current_f, 4),
    }

    individuals = []
    for s in gm.sample_ids:
        mine = [r.length for r in runs if r.sample == s]
        individuals.append({"sample": s, "n_roh": len(mine), "total_roh_bp": sum(mine),
                            "longest_roh_bp": max(mine, default=0),
                            "froh": round(froh.get(s, 0.0), 5)})

    ne, ne_source = _estimate_ne(mat, gm.chroms, current_f, mean_roh_mb)
    forecast, trajectory = _forecast(current_f, ne, ne_source,
                                     n_generations_forecast, generation_time)

    output_files = write_outputs(output_dir, stats, individuals, forecast, trajectory, no_plot)
    return {
        "stats": stats,
        "forecast": forecast,
        "output_files": output_files,
        "pipeline_version": __version__,
    }


def _detect_roh(gm, min_length: int):
    """Run the ROH scan per chromosome so runs never span a chromosome break."""
    runs = []
    chroms = gm.chroms
    for ch in dict.fromkeys(chroms.tolist()):
        cols = np.flatnonzero(chroms == ch)
        sub = gm.dosages[:, cols]
        mat = pg.as_float_matrix(sub)
        pos = gm.positions[cols]
        runs.extend(pg.runs_of_homozygosity(
            mat, pos, names=gm.sample_ids, window=20,
            max_heterozygous=1, max_missing=3, min_length=min_length,
            max_gap=MAX_GAP_KB * 1000))
    return runs


def _estimate_ne(mat, chroms, current_f: float,
                 mean_roh_mb: float) -> tuple[float | None, str]:
    """LD-based Ne if it is resolved, else a heuristic from the ROH."""
    try:
        res = pg.ne_from_ld(mat, chroms)
        if res["resolved"]:
            return float(res["ne"]), "ld"
    except ValueError as exc:
        logger.info("LD-based Ne unavailable: %s", exc)
    if current_f <= 0 or mean_roh_mb <= 0:
        return None, "none"
    # ROH of mean length L cM trace back ~100 / (2L) generations; 1 Mb ~ 1 cM.
    depth = max(1.0, 50.0 / mean_roh_mb)
    d_f = 1.0 - (1.0 - min(current_f, 0.999)) ** (1.0 / depth)
    logger.warning("LD-based Ne unresolved; using a rough ROH-length heuristic "
                   "that assumes 1 cM per Mb.")
    return 1.0 / (2.0 * d_f), "roh_heuristic"


def _forecast(current_f: float, ne: float | None, ne_source: str,
              n_generations: int, generation_time: float) -> tuple[dict, list[dict]]:
    ne_eff = float("inf") if ne is None else ne
    df_future = min(1.0, 1.0 / (2.0 * ne_eff))

    def f_at(t: int) -> float:
        return 1.0 - (1.0 - df_future) ** t * (1.0 - current_f)

    trajectory = [{"generation": t, "projected_f": round(f_at(t), 5)}
                  for t in range(0, n_generations + 1)]

    gens_to_critical = None
    if current_f >= CRITICAL_F_THRESHOLD:
        gens_to_critical = 0
    elif df_future > 0:
        t = 0
        while t < 100_000:
            t += 1
            if f_at(t) >= CRITICAL_F_THRESHOLD:
                gens_to_critical = t
                break

    ne_report = None if not np.isfinite(ne_eff) else round(ne_eff, 1)
    level = _risk_level(current_f, ne_eff)
    if ne is None:
        logger.warning("No Ne estimate: risk rests on current F alone and the "
                       "projection is flat.")
    forecast = {
        "population_id": "population",
        "current_f": round(current_f, 4),
        "projected_f_10gen": round(f_at(10), 4),
        "projected_f_50gen": round(f_at(50), 4),
        "effective_population_size": ne_report,
        "ne_source": ne_source,
        "risk_level": level.value,
        "generations_to_critical": gens_to_critical,
        "years_to_critical": None if gens_to_critical is None
        else round(gens_to_critical * generation_time, 1),
        "recommendation": _recommend(level, gens_to_critical),
    }
    return forecast, trajectory


def _risk_level(current_f: float, ne_eff: float) -> InbreedingRiskLevel:
    if current_f > CRITICAL_F_THRESHOLD or ne_eff < CRITICAL_NE_THRESHOLD:
        return InbreedingRiskLevel.CRITICAL
    if current_f > HIGH_F_THRESHOLD or ne_eff < HIGH_RISK_NE_THRESHOLD:
        return InbreedingRiskLevel.HIGH
    if current_f > MODERATE_F_THRESHOLD or ne_eff < MODERATE_NE_THRESHOLD:
        return InbreedingRiskLevel.MODERATE
    return InbreedingRiskLevel.LOW


def _recommend(level: InbreedingRiskLevel, gens: int | None) -> str:
    if level == InbreedingRiskLevel.CRITICAL:
        base = ("Immediate genetic rescue indicated: introduce unrelated migrants "
                "and manage pairings to minimise kinship.")
    elif level == InbreedingRiskLevel.HIGH:
        base = ("Plan assisted gene flow and kinship-minimising breeding within "
                "the next few generations.")
    elif level == InbreedingRiskLevel.MODERATE:
        base = "Monitor F_ROH each generation; maintain the largest feasible Ne."
    else:
        base = "No intervention indicated; continue routine genetic monitoring."
    if gens is not None and level != InbreedingRiskLevel.LOW:
        base += f" Projected to reach critical F in ~{gens} generations at the current rate."
    return base


def _autosomes(gm):
    """Drop sex chromosomes and organelles, where one copy looks homozygous."""
    names = [str(c).lower().removeprefix("chr") for c in gm.chroms]
    keep = np.array([n not in {"x", "y", "z", "w", "xy", "m", "mt"} for n in names])
    if keep.all():
        return gm
    if not keep.any():
        raise ValueError("no autosomal variants in VCF")
    logger.info("Ignoring %d variants on sex chromosomes and organelles.", (~keep).sum())
    return replace(gm, chroms=gm.chroms[keep], positions=gm.positions[keep],
                   dosages=gm.dosages[:, keep], refs=gm.refs[keep], alts=gm.alts[keep])


def _genome_length(gm) -> int:
    """Length that a run could cover: the variant span without its large gaps."""
    span = usable = 0
    for ch in dict.fromkeys(gm.chroms.tolist()):
        steps = np.diff(gm.positions[gm.chroms == ch])
        span += int(steps.sum())
        usable += int(steps[steps <= MAX_GAP_KB * 1000].sum())
    if usable < 0.8 * span:
        logger.warning("%.0f%% of the variant span lies in gaps over %d kb. The sites are too "
                       "sparse to measure runs of homozygosity well.",
                       100 * (1 - usable / span), MAX_GAP_KB)
    return max(usable, gm.n_sites)


def main(argv: list[str] | None = None) -> int:
    import importlib.util
    run_path = Path(__file__).parent.parent / "run_forecaster.py"
    spec = importlib.util.spec_from_file_location("run_forecaster", run_path)
    if spec is None or spec.loader is None:
        print(f"ERROR: Cannot find run_forecaster.py at {run_path}", file=sys.stderr)
        return 1
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # type: ignore[union-attr]
    return module.main(argv)
