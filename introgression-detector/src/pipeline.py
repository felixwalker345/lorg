"""Introgression Detector — pipeline orchestrator.

Baseline: Dsuite / ADMIXTOOLS implement the D-statistic and f4-ratio. This tool
adds a correction for ancient-DNA damage (see ``src.damage``): C->T deamination
makes a damaged population look closer to whichever carries the T.

Primary test is Patterson's D (ABBA-BABA, Durand et al. 2011) with a
block-jackknife standard error. f4_ratio adds the f_G admixture fraction, which
needs at least two P3 samples. RND_min and Dfoil are not implemented.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import numpy as np

from src import __version__
from src import damage as dmg
from src import dstat
from src.config import Z_SCORE_THRESHOLD, SEGMENT_FAMILYWISE_ALPHA, DAMAGE_AGREEMENT_Z
from src.models import IntrogressionTest
from src.report import write_outputs

logger = logging.getLogger(__name__)



def run_pipeline(
    vcf_path: Path | None,
    population_map: Path | None,
    output_dir: Path,
    demo: bool = False,
    p1: str = "pop1",
    p2: str = "pop2",
    p3: str = "pop3",
    outgroup: str = "outgroup",
    test: str = "D_statistic",
    window_kb: int = 50,
    no_plot: bool = False,
    damage_table: Path | None = None,
    transversions_only: bool = False,
    fixed_sites: bool = False,
    demo_damage: bool = False,
) -> dict:
    if test in ("RND_min", "Dfoil"):
        raise ValueError(f"{test} is not implemented; use D_statistic or f4_ratio")
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info("=== Introgression Detector v%s ===", __version__)

    rates: dict[str, float] = {}
    if demo_damage:
        from src.simulate import make_damaged
        gm, truth = make_damaged()
        pop_map, rates = truth["pop_map"], truth["damage_rates"]
        p1, p2, p3, outgroup = "pop1", "pop2", "pop3", "outgroup"
    elif demo:
        from src.simulate import make_demo
        gm, truth = make_demo()
        pop_map = truth["pop_map"]
        p1, p2, p3, outgroup = "pop1", "pop2", "pop3", "outgroup"
    else:
        if vcf_path is None or population_map is None:
            raise ValueError("a VCF and a --pop-map are required unless --demo")
        from src.vcf_parser import parse_vcf
        gm = parse_vcf(str(vcf_path), haploid_ok=True)
        pop_map = _read_pop_map(population_map)
        if damage_table is not None:
            rates = dmg.read_damage_table(damage_table)
            unknown = sorted(set(rates) - set(gm.sample_ids))
            if unknown:
                raise ValueError(f"damage table samples not in the VCF: {', '.join(unknown)}")

    present = {pop_map.get(s) for s in gm.sample_ids}
    for pop in (p1, p2, p3, outgroup):
        if pop not in present:
            raise ValueError(f"population '{pop}' not found in the sample map")

    pops = (p1, p2, p3, outgroup)
    dosages, weights, keep, damage_info = _handle_damage(
        gm, pop_map, pops, rates, transversions_only, fixed_sites)
    freqs = _pop_frequencies(dosages, gm.sample_ids, pop_map, weights)

    abba, baba = dstat.abba_baba(freqs[p1], freqs[p2], freqs[p3], freqs[outgroup])
    # Drops sites that contribute nothing and, since nan > x is False, sites with
    # no calls in one of the populations. Damage correction can make a site's
    # terms negative; dropping those would bias D.
    usable = keep & (np.abs(abba) + np.abs(baba) > 1e-9)
    if not usable.any():
        raise ValueError("no informative sites (called in all four populations)")
    abba_u, baba_u = abba[usable], baba[usable]
    jack = dstat.block_jackknife_d(abba_u, baba_u)

    f4 = f4_se = None
    if test == "f4_ratio":
        f4, f4_se = _admixture_fraction(
            dosages, gm.sample_ids, pop_map, freqs, pops, weights,
            keep & ~damage_info["f_g_excluded"])

    # With corrected transitions in play, transversions must point the same way.
    significant = (abs(jack["z"]) >= Z_SCORE_THRESHOLD
                   and damage_info["transversions_support"] is not False)
    del damage_info["f_g_excluded"]
    genome_wide = {
        "test": IntrogressionTest(test).value,
        "d_statistic": None if np.isnan(jack["d"]) else round(jack["d"], 4),
        "f4_ratio": None if f4 is None or np.isnan(f4) else round(f4, 6),
        "f4_ratio_se": None if f4_se is None or np.isnan(f4_se) else round(f4_se, 6),
        "z_score": round(jack["z"], 3),
        "p_value": float(f"{jack['p']:.3g}"),
        "n_abba": int(round(float(np.sum(abba_u)))),
        "n_baba": int(round(float(np.sum(baba_u)))),
        "significant": bool(significant),
        "damage": damage_info,
        "population_config": {"p1": p1, "p2": p2, "p3": p3, "outgroup": outgroup},
    }

    windows = dstat.windowed_d(gm.chroms[usable], gm.positions[usable], abba_u, baba_u,
                               window_bp=window_kb * 1000)
    segments = _segments(windows, abba_u, baba_u, p1, p2, p3, jack["d"])
    for w in windows:
        del w["sites"]

    output_files = write_outputs(output_dir, genome_wide, segments, windows, no_plot)
    return {
        "genome_wide_result": genome_wide,
        "segments": segments,
        "output_files": output_files,
        "pipeline_version": __version__,
    }


def _handle_damage(gm, pop_map, pops, rates, transversions_only, fixed_sites):
    """Correct or exclude damage-prone sites.

    Returns the dosages, call weights and mask of sites to use, and a record of
    what was done with D computed each way for comparison.
    """
    raw = gm.dosages.astype(float)
    raw[raw < 0] = np.nan
    everything = np.ones(gm.n_sites, dtype=bool)
    nothing = np.zeros(gm.n_sites, dtype=bool)
    damaged = {pop for s, pop in pop_map.items() if rates.get(s, 0) > 0 and pop in pops}
    info = {"mode": "none", "reason": None, "uncorrected_d": None, "uncorrected_z": None,
            "corrected_d": None, "corrected_z": None,
            "transversions_d": None, "transversions_z": None,
            "agreement_z": None, "transversions_support": None,
            "f_g_excluded": nothing}
    if not damaged and not transversions_only:
        return raw, None, everything, info
    if gm.refs is None or gm.alts is None:
        raise ValueError("damage handling needs REF and ALT alleles")
    ts = dmg.is_transition(gm.refs, gm.alts)
    if transversions_only and ts.all():
        raise ValueError("--transversions-only leaves no sites")

    rate = np.array([rates.get(s, 0.0) for s in gm.sample_ids])
    weights = dmg.dropout_weights(gm.refs, gm.alts, rate)

    def d_of(dosages, keep, weights=weights):
        f = _pop_frequencies(dosages, gm.sample_ids, pop_map, weights)
        abba, baba = dstat.abba_baba(*(f[p] for p in pops))
        use = keep & (np.abs(abba) + np.abs(baba) > 1e-9)
        return dstat.block_jackknife_d(abba[use], baba[use])

    def record(name, jack):
        if np.isfinite(jack["d"]):
            info[f"{name}_d"], info[f"{name}_z"] = round(jack["d"], 4), round(jack["z"], 3)

    record("uncorrected", d_of(raw, everything, None))
    tv_jack = d_of(raw, ~ts)
    record("transversions", tv_jack)

    def use_transversions(reason):
        info.update(mode="transversions", reason=reason)
        if not np.isfinite(tv_jack["d"]):
            raise ValueError(f"only transversions are usable ({reason}) and none is informative")
        return raw, weights, ~ts, info

    if transversions_only:
        return use_transversions("requested")

    p1, p2, p3, outgroup = pops
    both_sides = bool(damaged & {p1, p2}) and bool(damaged & {p3, outgroup})
    if both_sides and not fixed_sites:
        logger.warning("Damage on both sides of the test (%s): using transversions only. If "
                       "the sites were chosen without reference to these samples, "
                       "--fixed-sites allows the correction.", ", ".join(sorted(damaged)))
        return use_transversions("damage on both sides of the test")

    fixed = dmg.correct_dosages(gm.dosages, gm.refs, gm.alts, rate)
    both = d_of(fixed, everything)
    record("corrected", both)
    ts_jack = d_of(fixed, ts)
    # The damage rate is an input, so check it: once corrected, transitions
    # should tell the same story as transversions. On a panel the two classes may
    # have been ascertained differently and disagree without any damage (Yoruba
    # against French on the 1240k panel does), so there it is only a warning.
    if np.isfinite([ts_jack["se"], tv_jack["se"]]).all():
        gap = (ts_jack["d"] - tv_jack["d"]) / np.hypot(ts_jack["se"], tv_jack["se"])
        info["agreement_z"] = round(float(gap), 3)
        if abs(gap) >= DAMAGE_AGREEMENT_Z:
            if not fixed_sites:
                logger.warning("Corrected transitions disagree with transversions (Z = %.1f): "
                               "the damage rates may be wrong. Using transversions only.", gap)
                return use_transversions("corrected transitions disagree with transversions")
            logger.warning("Corrected transitions disagree with transversions (Z = %.1f): the "
                           "damage rates may be wrong, or the panel chose the two classes "
                           "differently.", gap)
        info["transversions_support"] = bool(
            tv_jack["z"] * np.sign(both["z"]) >= DAMAGE_AGREEMENT_Z)
        if abs(both["z"]) >= Z_SCORE_THRESHOLD and not info["transversions_support"]:
            logger.warning("Not calling this significant: transversions alone do not support it "
                           "(Z = %.1f), and a wrong damage rate would look the same.", tv_jack["z"])
    else:
        logger.warning("Too few transversions to check the damage rates.")
    info["mode"] = "corrected"
    if p3 in damaged and not fixed_sites:
        info["f_g_excluded"] = ts     # f_G multiplies the two halves of P3
    return fixed, weights, everything, info


def _segments(windows, abba, baba, p1, p2, p3, genome_d: float,
              span: int = 5) -> list[dict]:
    """Regions whose D departs from both zero and the genome-wide D.

    Every run of ``span`` consecutive windows on a chromosome is tested, with a
    Bonferroni correction over the runs tested; overlapping hits in the same
    direction are merged. Positive D is excess P2-P3 sharing, negative is excess
    P1-P3 sharing.
    """
    tested = []
    for i in range(len(windows) - span + 1):
        group = windows[i:i + span]
        if group[0]["chrom"] != group[-1]["chrom"]:
            continue
        sites = np.concatenate([w["sites"] for w in group])
        t, p = dstat.local_excess(abba[sites], baba[sites], genome_d)
        # Also require D itself to be non-zero: where gene flow elsewhere lifts
        # the genome-wide D, unaffected regions sit below it.
        t0, p0 = dstat.local_excess(abba[sites], baba[sites], 0.0)
        tested.append((i, t, max(p, p0) if t * t0 > 0 else 1.0))
    alpha = SEGMENT_FAMILYWISE_ALPHA / max(len(tested), 1)

    runs = []   # [first window, last window, sign, smallest p]
    for i, t, p in tested:
        if p >= alpha:
            continue
        sign = 1 if t > 0 else -1
        last = runs[-1] if runs else None
        if last and i <= last[1] and sign == last[2] \
                and windows[i]["chrom"] == windows[last[0]]["chrom"]:
            last[1], last[3] = i + span - 1, min(last[3], p)
        else:
            runs.append([i, i + span - 1, sign, p])

    out = []
    for first, last, sign, p in runs:
        sites = np.concatenate([w["sites"] for w in windows[first:last + 1]])
        d = dstat.d_statistic(abba[sites], baba[sites])
        start, end = windows[first]["start"], windows[last]["end"]
        out.append({
            "chrom": windows[first]["chrom"], "start": int(start), "end": int(end),
            "recipient_population": p2 if sign > 0 else p1,
            "donor_population": p3,
            "length_kb": round((end - start) / 1000, 1),
            "mean_d": round(d, 4),
            "p_adjusted": float(f"{min(1.0, p * len(tested)):.3g}"),
        })
    return out


def _admixture_fraction(dosages, sample_ids, pop_map, freqs, pops, weights,
                        keep) -> tuple[float, float]:
    p1, p2, p3, outgroup = pops
    members = [s for s in sample_ids if pop_map.get(s) == p3]
    if len(members) < 2:
        raise ValueError(f"f4_ratio needs at least two '{p3}' samples")
    half = {s: ("a" if i % 2 else "b") for i, s in enumerate(members)}
    split = _pop_frequencies(dosages, sample_ids, half, weights)
    stack = np.vstack([freqs[p1], freqs[p2], split["a"], split["b"], freqs[outgroup]])
    ok = keep & ~np.isnan(stack).any(axis=0)
    return dstat.f_g(*stack[:, ok])


def _pop_frequencies(dosages, sample_ids, pop_map: dict[str, str],
                     weights=None) -> dict[str, np.ndarray]:
    """Alt frequency per population; ``weights`` are per-call (ref, alt) weights."""
    pops: dict[str, list[int]] = {}
    for i, sid in enumerate(sample_ids):
        pop = pop_map.get(sid)
        if pop is not None:
            pops.setdefault(pop, []).append(i)
    freqs = {}
    for pop, idx in pops.items():
        sub = dosages[idx, :]
        called = np.sum(~np.isnan(sub), axis=0)
        w_ref, w_alt = (1.0, 1.0) if weights is None else (w[idx, :] for w in weights)
        n_alt = np.nansum(w_alt * sub, axis=0)
        n_ref = np.nansum(w_ref * (2 - sub), axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            f = n_alt / (n_alt + n_ref)
        f[called == 0] = np.nan
        freqs[pop] = f
    return freqs


def _read_pop_map(path: Path) -> dict[str, str]:
    import csv
    mapping = {}
    with open(path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None)
        if header and header[0].lower() in ("sample", "sample_id", "id"):
            pass  # header consumed
        elif header:
            mapping[header[0]] = header[1]
        for row in reader:
            if len(row) >= 2:
                mapping[row[0]] = row[1]
    return mapping


def main(argv: list[str] | None = None) -> int:
    import importlib.util
    run_path = Path(__file__).parent.parent / "run_detector.py"
    spec = importlib.util.spec_from_file_location("run_detector", run_path)
    if spec is None or spec.loader is None:
        print(f"ERROR: Cannot find run_detector.py at {run_path}", file=sys.stderr)
        return 1
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # type: ignore[union-attr]
    return module.main(argv)
