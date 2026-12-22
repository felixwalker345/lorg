"""Genetic Rescue Candidate Selector — pipeline orchestrator.

A composite rescue score that balances the *benefit* of a
cross — the heterozygosity (and inbreeding-depression relief) a donor would add
to an inbred recipient — against the *risk* of outbreeding depression that grows
with genetic distance, ecotype mismatch and geographic separation. Donors too
closely related add little; donors too divergent risk breaking up co-adapted
gene complexes. The tool ranks the donors that sit in between.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import numpy as np

from src import __version__
from src import pipeline_popgen as pg
from src.config import (MAX_KINSHIP_FOR_RESCUE, MIN_HETEROZYGOSITY_GAIN,
                        ECOTYPE_MISMATCH_PENALTY, GEOGRAPHIC_DISTANCE_DECAY_KM,
                        FST_OUTBREEDING_SCALE)
from src.models import CompatibilityRisk
from src.report import write_outputs

logger = logging.getLogger(__name__)


def run_pipeline(
    recipient_vcf: Path | None,
    donor_vcfs: list[Path] | None,
    population_map: Path | None,
    output_dir: Path,
    demo: bool = False,
    recipient_pop: str = "recipient",
    no_plot: bool = False,
    fst_scale: float = FST_OUTBREEDING_SCALE,
) -> dict:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info("=== Genetic Rescue Candidate Selector v%s ===", __version__)

    if demo:
        from src.simulate import make_demo
        recipient, donors, meta = make_demo()
        recipient_pop = "recipient"
    else:
        if recipient_vcf is None or not donor_vcfs:
            raise ValueError("provide --recipient and --donors unless --demo")
        from src.vcf_parser import align_sites, parse_vcf
        names = [Path(v).name.split(".vcf")[0] for v in donor_vcfs]
        if len(set(names)) < len(names):
            raise ValueError("donor VCF file names must differ: they name the donors")
        recipient, *aligned = align_sites(
            [parse_vcf(str(v)) for v in [recipient_vcf, *donor_vcfs]])
        donors = dict(zip(names, aligned))
        meta = _read_meta(population_map, recipient_pop) if population_map else {}
        missing = [n for n in names if n not in meta]
        if population_map and missing:
            logger.warning("No metadata row for: %s", ", ".join(missing))

    recip_het = _expected_het(recipient)

    candidates = []
    for name, gm in donors.items():
        candidates.append(_evaluate(name, gm, recipient, recip_het,
                                    meta.get(name, {}), fst_scale))
    candidates.sort(key=lambda c: c["rescue_score"], reverse=True)

    output_files = write_outputs(output_dir, recipient_pop, candidates, no_plot)
    return {
        "candidates": candidates,
        "recipient_population_id": recipient_pop,
        "output_files": output_files,
        "pipeline_version": __version__,
    }


def _evaluate(name, donor_gm, recipient, recip_het, meta, fst_scale) -> dict:
    donor_het = _expected_het(donor_gm)
    p_r = _alt_freq(recipient)
    p_d = _alt_freq(donor_gm)
    # Expected heterozygosity of an equal recipient-donor mix at random mating.
    pbar = (p_r + p_d) / 2.0
    he_post = float(np.nanmean(2 * pbar * (1 - pbar)))
    het_gain = max(0.0, he_post - recip_het)

    kinship = _cross_kinship(recipient, donor_gm)
    fst = _fst(recipient, donor_gm)

    ecotype_match = meta.get("ecotype_match")   # None: not known, no penalty
    distance = meta.get("geographic_distance_km")

    # Outbreeding-depression risk grows with divergence, mismatch and distance.
    risk = _clip(fst / fst_scale)
    if ecotype_match is False:
        risk = _clip(risk + ECOTYPE_MISMATCH_PENALTY)
    if distance is not None:
        risk = _clip(risk + 0.2 * (1 - np.exp(-distance / (GEOGRAPHIC_DISTANCE_DECAY_KM * 4))))
    risk = round(float(risk), 3)

    # Benefit, normalised against a 0.2 reference gain, discounted by risk.
    gain_norm = _clip(het_gain / 0.2)
    rescue_score = round(float(gain_norm * (1 - risk)), 4)
    # Too closely related: little to gain and inbreeding not relieved.
    if kinship > MAX_KINSHIP_FOR_RESCUE:
        rescue_score = round(rescue_score * 0.3, 4)

    relief = round(float(min(1.0, het_gain / max(recip_het, 1e-6))), 3)
    compat = _risk_tier(risk, kinship)

    return {
        "donor": {
            "population_id": name,
            "n_samples": donor_gm.n_samples,
            "mean_heterozygosity": round(donor_het, 4),
            "kinship_to_recipient": round(float(kinship), 4),
            "geographic_distance_km": distance,
            "ecotype_match": ecotype_match,
            "fst_to_recipient": round(float(fst), 4),
        },
        "rescue_score": rescue_score,
        "expected_heterozygosity_gain": round(het_gain, 4),
        "inbreeding_depression_relief": relief,
        "compatibility_risk": compat.value,
        "outbreeding_depression_risk": risk,
        "recommendation": _recommend(name, rescue_score, het_gain, risk, kinship, compat),
    }


def _risk_tier(risk: float, kinship: float) -> CompatibilityRisk:
    if risk >= 0.6 or kinship > MAX_KINSHIP_FOR_RESCUE:
        return CompatibilityRisk.HIGH
    if risk >= 0.3:
        return CompatibilityRisk.MODERATE
    return CompatibilityRisk.LOW


def _recommend(name, score, gain, risk, kinship, compat) -> str:
    if kinship > MAX_KINSHIP_FOR_RESCUE:
        return ("Too closely related to the recipient — little heterozygosity to "
                "gain and inbreeding would not be relieved. Not recommended.")
    if compat == CompatibilityRisk.HIGH:
        return ("Strong divergence/ecotype mismatch — meaningful outbreeding-"
                "depression risk. Use only with a cautious, monitored cross design.")
    if gain < MIN_HETEROZYGOSITY_GAIN:
        return "Marginal heterozygosity gain; lower priority as a rescue source."
    return ("Recommended rescue donor: substantial heterozygosity gain at "
            "acceptable outbreeding risk.")


# --------------------------------------------------------------------------- #

def _alt_freq(gm) -> np.ndarray:
    return gm.allele_frequencies()   # nan where nobody is called


def _expected_het(gm) -> float:
    p = gm.allele_frequencies()
    return float(np.nanmean(2 * p * (1 - p)))


def _read_meta(path: Path, recipient_pop: str) -> dict[str, dict]:
    """Per-population metadata, keyed by population (the donor VCF's file stem).

    Columns: ``population``, then either ``ecotype_match`` and
    ``geographic_distance_km`` relative to the recipient, or ``ecotype``,
    ``latitude`` and ``longitude`` with a row for the recipient too.
    """
    import csv
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows or "population" not in rows[0]:
        raise ValueError(f"{path}: need a tab-separated header with a 'population' column")
    by_pop = {r["population"]: {k: (v or "").strip() for k, v in r.items() if k}
              for r in rows}
    home = by_pop.get(recipient_pop, {})
    flags = {"true": True, "1": True, "yes": True, "false": False, "0": False, "no": False}
    meta = {}
    for pop, r in by_pop.items():
        match, distance = None, None
        if r.get("ecotype_match"):
            if r["ecotype_match"].lower() not in flags:
                raise ValueError(f"{path}: ecotype_match for {pop} must be true or false")
            match = flags[r["ecotype_match"].lower()]
        elif r.get("ecotype") and home.get("ecotype"):
            match = r["ecotype"].lower() == home["ecotype"].lower()
        if r.get("geographic_distance_km"):
            distance = float(r["geographic_distance_km"])
        elif all(x.get(k) for x in (r, home) for k in ("latitude", "longitude")):
            distance = _great_circle_km(*(float(x[k]) for x in (r, home)
                                          for k in ("latitude", "longitude")))
        meta[pop] = {"ecotype_match": match, "geographic_distance_km": distance}
    return meta


def _great_circle_km(lat1, lon1, lat2, lon2) -> float:
    a1, o1, a2, o2 = np.radians([lat1, lon1, lat2, lon2])
    h = np.sin((a2 - a1) / 2) ** 2 + np.cos(a1) * np.cos(a2) * np.sin((o2 - o1) / 2) ** 2
    return round(float(2 * 6371.0 * np.arcsin(np.sqrt(h))), 1)


def _cross_kinship(recipient, donor) -> float:
    """Mean KING-robust kinship between every recipient-donor individual pair."""
    combined = np.concatenate([recipient.dosages, donor.dosages], axis=0)
    mat = pg.as_float_matrix(combined)
    names = list(recipient.sample_ids) + list(donor.sample_ids)
    kin, _ = pg.king_kinship(mat, names)
    nr = recipient.n_samples
    cross = kin[:nr, nr:]
    return float(np.nanmean(cross))


def _fst(recipient, donor) -> float:
    combined = np.concatenate([recipient.dosages, donor.dosages], axis=0)
    mat = pg.as_float_matrix(combined)
    labels = ["R"] * recipient.n_samples + ["D"] * donor.n_samples
    res = pg.hudson_fst(mat, labels)
    fst = res["fst"]
    return max(0.0, float(fst)) if np.isfinite(fst) else 0.0


def _clip(x) -> float:
    return float(min(1.0, max(0.0, x)))


def main(argv: list[str] | None = None) -> int:
    import importlib.util
    run_path = Path(__file__).parent.parent / "run_selector.py"
    spec = importlib.util.spec_from_file_location("run_selector", run_path)
    if spec is None or spec.loader is None:
        print(f"ERROR: Cannot find run_selector.py at {run_path}", file=sys.stderr)
        return 1
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # type: ignore[union-attr]
    return module.main(argv)
