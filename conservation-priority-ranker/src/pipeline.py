"""Conservation Priority Ranker — pipeline orchestrator.

The novel layer is a single composite urgency score that lets a manager rank
populations against one another for intervention. Each population contributes
five standardised components — inbreeding, effective size, adaptive (genome-wide)
diversity, private-allele irreplaceability, and threat listing — combined with
the weights in ``config.SCORE_WEIGHTS`` into a 0-1 score and a tier.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import numpy as np

from src import __version__
from src import pipeline_popgen as pg
from src.config import (SCORE_WEIGHTS, CRITICAL_NE_THRESHOLD, HIGH_NE_THRESHOLD,
                        CRITICAL_INBREEDING_THRESHOLD)
from src.models import PriorityTier
from src.report import write_outputs

logger = logging.getLogger(__name__)

THREAT_SCORE = {"CR": 1.0, "EN": 0.75, "VU": 0.5, "NT": 0.25, "LC": 0.0, None: 0.3}
NE_UPPER = 500.0          # Ne at/above which the size component is 0
CENSUS_TO_NE = 0.2        # rule-of-thumb Ne/N when LD-Ne is unresolved


def run_pipeline(
    vcfs: list[Path] | None,
    population_metadata: Path | None,
    output_dir: Path,
    demo: bool = False,
    no_plot: bool = False,
) -> dict:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info("=== Conservation Priority Ranker v%s ===", __version__)

    if demo:
        from src.simulate import make_demo
        pops, metadata = make_demo()
    else:
        if not vcfs:
            raise ValueError("provide --vcfs (one per population) unless --demo")
        from src.vcf_parser import parse_vcf
        pops = {Path(v).stem: parse_vcf(str(v)) for v in vcfs}
        metadata = _read_metadata(population_metadata) if population_metadata else {}

    # Per-population allele presence (for private-allele counts) on aligned sites.
    alt_present = {name: _alt_present(gm) for name, gm in pops.items()}

    metrics = {}
    for name, gm in pops.items():
        metrics[name] = _population_metrics(name, gm, metadata.get(name, {}),
                                            alt_present)

    max_div = max((m["adaptive_diversity_score"] for m in metrics.values()), default=1.0) or 1.0
    ranked = [_score(m, max_div) for m in metrics.values()]
    ranked.sort(key=lambda r: r["composite_score"], reverse=True)

    output_files = write_outputs(output_dir, ranked, no_plot)
    return {
        "ranked_populations": ranked,
        "output_files": output_files,
        "pipeline_version": __version__,
    }


def _alt_present(gm) -> np.ndarray:
    """Boolean per site: does this population carry the alt allele at all?"""
    d = gm.dosages
    return (np.where(d >= 0, d, 0).sum(axis=0) > 0)


def _population_metrics(name, gm, meta, alt_present) -> dict:
    mat = pg.as_float_matrix(gm.dosages)
    try:
        div = pg.diversity(mat)
        fis = 0.0 if np.isnan(div.fis) else max(0.0, float(div.fis))
        exp_het = float(div.expected_heterozygosity)
    except ValueError:
        fis, exp_het = 0.0, 0.0

    # Private-allele fraction: sites where only this population carries alt.
    mine = alt_present[name]
    others = np.zeros_like(mine)
    for other, present in alt_present.items():
        if other != name:
            others |= present
    private = mine & ~others
    n_poly = int(mine.sum())
    unique_fraction = float(private.sum() / n_poly) if n_poly else 0.0

    census = meta.get("census_size")
    ne = _estimate_ne(mat, census)

    return {
        "population_id": name,
        "effective_population_size": None if ne is None else round(ne, 1),
        "inbreeding_coefficient": round(fis, 4),
        "adaptive_diversity_score": round(exp_het, 4),
        "unique_allele_fraction": round(unique_fraction, 4),
        "threat_status": meta.get("threat_status"),
        "population_size_census": census,
    }


def _estimate_ne(mat, census) -> float | None:
    try:
        res = pg.ne_from_ld(mat)
        if np.isfinite(res["ne"]):
            return float(res["ne"])
    except ValueError:
        pass
    if census is not None:
        return float(census) * CENSUS_TO_NE
    return None


def _score(m: dict, max_div: float) -> dict:
    s_inb = _clip(m["inbreeding_coefficient"] / CRITICAL_INBREEDING_THRESHOLD)
    ne = m["effective_population_size"]
    if ne is None:
        s_ne = 0.5
    else:
        s_ne = _clip((NE_UPPER - ne) / (NE_UPPER - CRITICAL_NE_THRESHOLD))
    s_div = _clip(1.0 - m["adaptive_diversity_score"] / max_div)
    s_uniq = _clip(m["unique_allele_fraction"])
    s_threat = THREAT_SCORE.get(m["threat_status"], 0.3)

    composite = (SCORE_WEIGHTS["inbreeding"] * s_inb
                 + SCORE_WEIGHTS["ne_size"] * s_ne
                 + SCORE_WEIGHTS["adaptive_diversity"] * s_div
                 + SCORE_WEIGHTS["unique_alleles"] * s_uniq
                 + SCORE_WEIGHTS["threat_status"] * s_threat)
    composite = round(float(composite), 4)
    tier = _tier(composite)
    urgency = int(round((1 - composite) * 50)) if tier in (
        PriorityTier.CRITICAL, PriorityTier.HIGH) else None
    return {
        "population": m,
        "composite_score": composite,
        "tier": tier.value,
        "urgency_years": urgency,
        "recommended_actions": _actions(s_inb, s_ne, s_div, s_uniq, s_threat),
        "components": {"inbreeding": round(s_inb, 3), "ne_size": round(s_ne, 3),
                       "adaptive_diversity": round(s_div, 3),
                       "unique_alleles": round(s_uniq, 3), "threat_status": round(s_threat, 3)},
    }


def _tier(score: float) -> PriorityTier:
    if score >= 0.6:
        return PriorityTier.CRITICAL
    if score >= 0.4:
        return PriorityTier.HIGH
    if score >= 0.2:
        return PriorityTier.MEDIUM
    return PriorityTier.LOW


def _actions(s_inb, s_ne, s_div, s_uniq, s_threat) -> list[str]:
    acts = []
    if s_inb >= 0.5 or s_ne >= 0.5:
        acts.append("Prioritise genetic rescue / assisted gene flow to raise Ne "
                    "and relieve inbreeding.")
    if s_div >= 0.5:
        acts.append("Protect and expand remaining genetic diversity; avoid further "
                    "bottlenecks.")
    if s_uniq >= 0.4:
        acts.append("High irreplaceability (private alleles) — safeguard as an "
                    "evolutionarily distinct unit.")
    if s_threat >= 0.75:
        acts.append("Threat listing demands urgent in-situ and ex-situ action.")
    if not acts:
        acts.append("Routine genetic monitoring; no immediate intervention indicated.")
    return acts


def _clip(x: float) -> float:
    return float(min(1.0, max(0.0, x)))


def _read_metadata(path: Path) -> dict[str, dict]:
    import csv
    meta = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            pid = row.get("population") or row.get("population_id")
            if not pid:
                continue
            census = row.get("census_size") or row.get("population_size")
            meta[pid] = {
                "census_size": int(census) if census and census.isdigit() else None,
                "threat_status": row.get("threat_status") or None,
            }
    return meta


def main(argv: list[str] | None = None) -> int:
    import importlib.util
    run_path = Path(__file__).parent.parent / "run_ranker.py"
    spec = importlib.util.spec_from_file_location("run_ranker", run_path)
    if spec is None or spec.loader is None:
        print(f"ERROR: Cannot find run_ranker.py at {run_path}", file=sys.stderr)
        return 1
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # type: ignore[union-attr]
    return module.main(argv)
