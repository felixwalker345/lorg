"""Demo: planted P3->P2 gene flow gives a significant positive D and segments."""

import json
import subprocess
import sys
from pathlib import Path

TOOL_DIR = Path(__file__).resolve().parent.parent


def _run(tmp_path, *extra):
    out = tmp_path / "results"
    r = subprocess.run(
        [sys.executable, "run_detector.py", "--demo", "-o", str(out), "--no-plot", *extra],
        cwd=TOOL_DIR, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    return json.loads((out / "introgression_result.json").read_text())


def test_genome_wide_d_significant_and_positive(tmp_path):
    g = _run(tmp_path)["genome_wide"]
    assert g["d_statistic"] > 0
    assert g["significant"] is True
    assert g["z_score"] >= 3.0
    assert g["n_abba"] > g["n_baba"]


def test_segments_in_planted_region(tmp_path):
    d = _run(tmp_path)
    segs = d["segments"]
    assert len(segs) >= 1
    for s in segs:
        assert s["donor_population"] == "pop3"
        assert s["recipient_population"] == "pop2"
        mid = (s["start"] + s["end"]) / 2
        assert 1_000_000 <= mid <= 2_000_000   # planted introgressed region


def test_f4_mode_reports_f4(tmp_path):
    g = _run(tmp_path, "--test", "f4_ratio")["genome_wide"]
    assert g["f4_ratio"] is not None and g["test"] == "f4_ratio"
