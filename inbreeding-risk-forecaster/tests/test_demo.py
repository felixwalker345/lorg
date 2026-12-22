"""Demo: an inbred population is flagged, and F is projected upward."""

import json
import subprocess
import sys
from pathlib import Path

TOOL_DIR = Path(__file__).resolve().parent.parent


def _run(tmp_path):
    out = tmp_path / "results"
    r = subprocess.run(
        [sys.executable, "run_forecaster.py", "--demo", "-o", str(out), "--no-plot"],
        cwd=TOOL_DIR, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    return json.loads((out / "inbreeding_forecast.json").read_text())


def test_detects_inbreeding(tmp_path):
    d = _run(tmp_path)
    assert 0.10 < d["forecast"]["current_f"] < 0.35
    assert d["forecast"]["risk_level"] in ("critical", "high")
    assert d["stats"]["mean_roh_length_mb"] > 1.0


def test_projection_increases(tmp_path):
    d = _run(tmp_path)
    traj = d["trajectory"]
    assert traj[0]["projected_f"] <= traj[10]["projected_f"] <= traj[-1]["projected_f"]
    assert d["forecast"]["projected_f_50gen"] > d["forecast"]["current_f"]


def test_time_to_critical_is_finite(tmp_path):
    d = _run(tmp_path)
    gtc = d["forecast"]["generations_to_critical"]
    assert gtc is not None and gtc >= 0
