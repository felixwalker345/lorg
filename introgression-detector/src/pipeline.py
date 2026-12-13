"""Introgression Detector — pipeline orchestrator.

Baseline: Dsuite / ADMIXTOOLS implement the D-statistic and f4-ratio. The novel
angle kept here is *ancient* introgression: a block-jackknife null suited to
degraded, low-coverage data and a decision output (genome-wide verdict plus the
introgressed windows), rather than a generic sweep scan.

Primary test is Patterson's D (ABBA-BABA, Durand et al. 2011) with a
block-jackknife standard error. f4_ratio reports the f4 admixture numerator;
RND_min and Dfoil are out of scope and fall back to D with a note.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import numpy as np

from src import __version__
from src import dstat
from src.config import WINDOW_SIZE_KB, Z_SCORE_THRESHOLD, SIGNIFICANCE_THRESHOLD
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
    # Keep only sites with signal (non-zero ABBA+BABA).
    usable = (abba + baba) > 1e-9
    abba_u, baba_u = abba[usable], baba[usable]
    jack = dstat.block_jackknife_d(abba_u, baba_u)

    f4 = None
    if test == "f4_ratio":
        f4 = float(np.mean((freqs[p1] - freqs[p2]) * (freqs[p3] - freqs[outgroup])))
    note = None
    if test in ("RND_min", "Dfoil"):
        note = f"{test} not implemented; genome-wide Patterson's D reported instead"

    significant = (abs(jack["z"]) >= Z_SCORE_THRESHOLD) or (jack["p"] < SIGNIFICANCE_THRESHOLD)
    genome_wide = {
        "test": IntrogressionTest(test).value,
        "d_statistic": None if np.isnan(jack["d"]) else round(jack["d"], 4),
        "f4_ratio": None if f4 is None else round(f4, 6),
        "z_score": round(jack["z"], 3),
        "p_value": round(jack["p"], 6),
        "n_abba": int(round(float(np.sum(abba_u)))),
        "n_baba": int(round(float(np.sum(baba_u)))),
        "significant": bool(significant),
        "population_config": {"p1": p1, "p2": p2, "p3": p3, "outgroup": outgroup},
        "note": note,
    }

    windows = dstat.windowed_d(gm.positions[usable], abba_u, baba_u,
                               window_bp=window_kb * 1000)
    segments = _segments(windows, p1, p2, p3, gm, genome_wide["d_statistic"] or 0.0)

    output_files = write_outputs(output_dir, genome_wide, segments, windows, no_plot)
    return {
        "genome_wide_result": genome_wide,
        "segments": segments,
        "output_files": output_files,
        "pipeline_version": __version__,
    }


def _segments(windows, p1, p2, p3, gm, genome_wide_d: float,
              smooth: int = 5, min_windows: int = 3) -> list[dict]:
    """Flag regions where a smoothed local D is sustained above the background.

    D-statistics are small in magnitude, so a fixed cutoff is meaningless. Each
    window's D is smoothed with a centred rolling mean and compared to an
    adaptive threshold set above the genome-wide background; contiguous windows
    over the threshold are merged into an introgressed segment.
    """
    if len(windows) < min_windows:
        return []
    chrom = str(gm.chroms[0]) if gm.n_sites else "chr1"
    d = np.array([w["d"] for w in windows], dtype=float)
    k = max(1, smooth // 2)
    smoothed = np.array([d[max(0, i - k):i + k + 1].mean() for i in range(len(d))])
    background = float(np.median(d))
    thr = max(background + 0.02, 2.0 * abs(genome_wide_d), 0.02)

    segs, run = [], None
    for i, w in enumerate(windows):
        if smoothed[i] >= thr:
            run = [w["start"], w["end"], [w["d"]]] if run is None else \
                  [run[0], w["end"], run[2] + [w["d"]]]
        elif run is not None:
            segs.append(run); run = None
    if run is not None:
        segs.append(run)

    out = []
    for s, e, ds in segs:
        if len(ds) < min_windows:
            continue
        mean_d = float(np.mean(ds))
        out.append({
            "chrom": chrom, "start": int(s), "end": int(e),
            "recipient_population": p2,          # D>0 -> excess P2-P3 sharing
            "donor_population": p3,
            "length_kb": round((e - s) / 1000, 1),
            "mean_d": round(mean_d, 4),
            "confidence": round(min(1.0, mean_d / thr / 2), 3),
        })
    return out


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
        freqs[pop] = np.nan_to_num(f, nan=0.0)
    return freqs


def _read_pop_map(path: Path) -> dict[str, str]:
    import csv
    mapping = {}
    with open(path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None)
        start = 0
        if header and header[0].lower() in ("sample", "sample_id", "id"):
            start = 0  # header consumed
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
