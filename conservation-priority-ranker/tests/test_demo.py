"""Demo: the small, inbred, listed population ranks top; the stable one bottom."""

import json
import subprocess
import sys
from pathlib import Path

TOOL_DIR = Path(__file__).resolve().parent.parent


def _run(tmp_path):
    out = tmp_path / "results"
    r = subprocess.run(
        [sys.executable, "run_ranker.py", "--demo", "-o", str(out), "--no-plot"],
        cwd=TOOL_DIR, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    return json.loads((out / "conservation_priorities.json").read_text())["ranked_populations"]


def test_ranking_order(tmp_path):
    ranked = _run(tmp_path)
    assert len(ranked) == 4
    ids = [r["population"]["population_id"] for r in ranked]
    assert ids[0] == "POP_CRITICAL"
    assert ids[-1] == "POP_STABLE"


def test_scores_descending(tmp_path):
    ranked = _run(tmp_path)
    scores = [r["composite_score"] for r in ranked]
    assert scores == sorted(scores, reverse=True)
    assert ranked[0]["tier"] == "high"   # scores 0.74; critical is above 0.75
    assert ranked[-1]["tier"] == "low"


def test_critical_population_profile(tmp_path):
    top = _run(tmp_path)[0]["population"]
    assert top["inbreeding_coefficient"] > 0.15
    assert top["effective_population_size"] < 50
    assert top["threat_status"] == "CR"
