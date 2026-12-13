"""Demo must recover the planted Ne via the theta-based estimators."""

import json
import subprocess
import sys
from pathlib import Path

TOOL_DIR = Path(__file__).resolve().parent.parent
TRUE_NE = 8000


def _run(tmp_path, *extra):
    out = tmp_path / "results"
    r = subprocess.run(
        [sys.executable, "run_estimator.py", "--demo", "-o", str(out),
         "--no-plot", *extra],
        cwd=TOOL_DIR, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    return json.loads((out / "ne_summary.json").read_text())


def _by_method(summary):
    return {e["method"]: e for e in summary["estimates"]}


def test_watterson_recovers_ne(tmp_path):
    est = _by_method(_run(tmp_path))["watterson"]
    assert est["ne"] is not None
    assert abs(est["ne"] - TRUE_NE) / TRUE_NE < 0.25
    assert est["ne_lower_ci"] < est["ne"] < est["ne_upper_ci"]


def test_tajima_recovers_ne(tmp_path):
    est = _by_method(_run(tmp_path))["tajima"]
    assert abs(est["ne"] - TRUE_NE) / TRUE_NE < 0.25


def test_ld_unresolved_on_unlinked_demo(tmp_path):
    # The demo sites are unlinked, so the LD estimator should decline to report.
    est = _by_method(_run(tmp_path))["ld_based"]
    assert est["ne"] is None and "unresolved" in est["note"]


def test_all_methods_present(tmp_path):
    methods = {e["method"] for e in _run(tmp_path)["estimates"]}
    assert methods == {"watterson", "tajima", "ld_based", "psmc"}
