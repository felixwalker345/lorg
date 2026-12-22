"""Introgression Detector — pipeline orchestrator.

Baseline: Dsuite / ADMIXTOOLS implement the D-statistic and f4-ratio. This tool
does NOT model ancient-DNA damage: C->T deamination can inflate D, so exclude
transitions or mask damage before using it on ancient samples.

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
from src import dstat
from src.config import WINDOW_SIZE_KB, Z_SCORE_THRESHOLD, SEGMENT_FAMILYWISE_ALPHA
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
) -> dict:
    if test in ("RND_min", "Dfoil"):
        raise ValueError(f"{test} is not implemented; use D_statistic or f4_ratio")
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info("=== Introgression Detector v%s ===", __version__)

    if demo:
        from src.simulate import make_demo
        gm, truth = make_demo()
        pop_map = truth["pop_map"]
        p1, p2, p3, outgroup = "pop1", "pop2", "pop3", "outgroup"
    else:
        if vcf_path is None or population_map is None:
            raise ValueError("a VCF and a --pop-map are required unless --demo")
        from src.vcf_parser import parse_vcf
        gm = parse_vcf(str(vcf_path))
        pop_map = _read_pop_map(population_map)

    freqs = _pop_frequencies(gm, pop_map)
    for pop in (p1, p2, p3, outgroup):
        if pop not in freqs:
            raise ValueError(f"population '{pop}' not found in the sample map")

    abba, baba = dstat.abba_baba(freqs[p1], freqs[p2], freqs[p3], freqs[outgroup])
    # Drops uninformative sites and, since nan > x is False, sites with no calls
    # in one of the populations.
    usable = (abba + baba) > 1e-9
    if not usable.any():
        raise ValueError("no informative sites (called in all four populations)")
    abba_u, baba_u = abba[usable], baba[usable]
    jack = dstat.block_jackknife_d(abba_u, baba_u)

    f4 = None
    if test == "f4_ratio":
        f4 = _admixture_fraction(gm, pop_map, freqs, p1, p2, p3, outgroup)

    significant = abs(jack["z"]) >= Z_SCORE_THRESHOLD
    genome_wide = {
        "test": IntrogressionTest(test).value,
        "d_statistic": None if np.isnan(jack["d"]) else round(jack["d"], 4),
        "f4_ratio": None if f4 is None else round(f4, 6),
        "z_score": round(jack["z"], 3),
        "p_value": float(f"{jack['p']:.3g}"),
        "n_abba": int(round(float(np.sum(abba_u)))),
        "n_baba": int(round(float(np.sum(baba_u)))),
        "significant": bool(significant),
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


def _admixture_fraction(gm, pop_map, freqs, p1, p2, p3, outgroup) -> float:
    members = [s for s in gm.sample_ids if pop_map.get(s) == p3]
    if len(members) < 2:
        raise ValueError(f"f4_ratio needs at least two '{p3}' samples")
    half = {s: ("a" if i % 2 else "b") for i, s in enumerate(members)}
    split = _pop_frequencies(gm, half)
    stack = np.vstack([freqs[p1], freqs[p2], split["a"], split["b"], freqs[outgroup]])
    ok = ~np.isnan(stack).any(axis=0)
    return dstat.f_g(*stack[:, ok])


def _pop_frequencies(gm, pop_map: dict[str, str]) -> dict[str, np.ndarray]:
    pops: dict[str, list[int]] = {}
    for i, sid in enumerate(gm.sample_ids):
        pop = pop_map.get(sid)
        if pop is not None:
            pops.setdefault(pop, []).append(i)
    freqs = {}
    for pop, idx in pops.items():
        sub = gm.dosages[idx, :].astype(float)
        sub[sub < 0] = np.nan
        called = np.sum(~np.isnan(sub), axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            f = np.nansum(sub, axis=0) / (2 * called)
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
