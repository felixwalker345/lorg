"""Runs of homozygosity: the demo, and faults found on published genomes."""

import csv
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.ne_estimator import estimate_ne_from_roh          # noqa: E402
from src.roh_detector import detect_roh                    # noqa: E402
from src.vcf_parser import GenotypeData                    # noqa: E402

TOOL_DIR = Path(__file__).resolve().parent.parent


def _gdata(flags, spacing=50_000, gap_after=None, gap=0, start=1_000_000):
    pos, here = [], start
    for i, _ in enumerate(flags):
        if gap_after is not None and i == gap_after:
            here += gap
        pos.append(here)
        here += spacing
    return GenotypeData("IND", "chr1", pos, list(flags))


def test_run_does_not_span_a_gap_without_sites():
    """A centromere is not a run of homozygosity (found on published genomes)."""
    flags = [True] * 60 + [False] * 5 + [True] * 60
    spanning = _gdata(flags, gap_after=60, gap=20_000_000)
    assert max(s.length_bp for s in detect_roh(spanning)) < 4_000_000
    assert max(s.length_bp for s in detect_roh(_gdata(flags))) > 5_000_000


def test_long_homozygous_stretch_is_found():
    segments = detect_roh(_gdata([True] * 200))
    assert len(segments) == 1 and segments[0].length_bp > 9_000_000
    assert segments[0].length_class == "long"


def test_short_stretch_is_not_reported():
    assert detect_roh(_gdata([True] * 60, spacing=1_000)) == []    # 60 kb only


def test_scattered_errors_do_not_cut_a_run():
    flags = [True] * 200
    for i in (40, 41, 100, 101, 160):
        flags[i] = False
    segments = detect_roh(_gdata(flags))
    assert len(segments) == 1 and segments[0].length_bp > 9_000_000


def test_heterozygous_sample_gives_nothing():
    assert detect_roh(_gdata([False] * 400)) == []


def test_ne_falls_as_inbreeding_rises():
    """Ne comes from F by the standard recurrence, so it must decrease with F."""
    def ne(n_runs):
        runs = detect_roh(_gdata([True] * 200)) * n_runs
        return estimate_ne_from_roh(runs, individual_id="IND").ne_recent
    assert ne(1) > ne(4) > ne(16) > 1


def test_demo_ranks_the_three_individuals(tmp_path):
    out = tmp_path / "results"
    r = subprocess.run([sys.executable, "run_interpreter.py", "--demo", "-o", str(out),
                        "--no-plot"], cwd=TOOL_DIR, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    froh = {row["individual_id"]: float(row["froh_long"])
            for row in csv.DictReader(open(out / "froh_summary.csv"))}
    assert froh["IND_01"] > froh["IND_02"] > 0 and froh["IND_03"] == 0
