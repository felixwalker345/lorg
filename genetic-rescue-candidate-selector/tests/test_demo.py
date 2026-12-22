"""Demo: a well-matched donor wins; the near-clone and the too-divergent lose."""

import json
import subprocess
import sys
from pathlib import Path

TOOL_DIR = Path(__file__).resolve().parent.parent


def _run(tmp_path):
    out = tmp_path / "results"
    r = subprocess.run(
        [sys.executable, "run_selector.py", "--demo", "-o", str(out), "--no-plot"],
        cwd=TOOL_DIR, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    return json.loads((out / "rescue_candidates.json").read_text())["candidates"]


def test_well_matched_donor_wins(tmp_path):
    cands = _run(tmp_path)
    assert len(cands) == 4
    assert cands[0]["donor"]["population_id"] in ("DONOR_IDEAL", "DONOR_GOOD")
    scores = [c["rescue_score"] for c in cands]
    assert scores == sorted(scores, reverse=True)


def test_divergent_donor_flagged(tmp_path):
    cands = {c["donor"]["population_id"]: c for c in _run(tmp_path)}
    div = cands["DONOR_DIVERGENT"]
    assert div["compatibility_risk"] == "high"
    assert div["outbreeding_depression_risk"] >= 0.6
    assert div["donor"]["ecotype_match"] is False


def test_too_close_donor_low_gain(tmp_path):
    cands = {c["donor"]["population_id"]: c for c in _run(tmp_path)}
    tc = cands["DONOR_TOOCLOSE"]
    ideal = cands["DONOR_IDEAL"]
    assert tc["expected_heterozygosity_gain"] < ideal["expected_heterozygosity_gain"]
    assert tc["rescue_score"] < ideal["rescue_score"]
