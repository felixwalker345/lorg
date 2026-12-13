"""End-to-end demo tests: the planted pedigree must be recovered by each method."""

import json
import subprocess
import sys
from pathlib import Path

TOOL_DIR = Path(__file__).resolve().parent.parent


def _run(tmp_path, *extra):
    out = tmp_path / "results"
    r = subprocess.run(
        [sys.executable, "run_calculator.py", "--demo", "-o", str(out),
         "--no-plot", *extra],
        cwd=TOOL_DIR, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    return out


def _matrix(out_dir):
    import csv
    rows = list(csv.reader((out_dir / "kinship_matrix.tsv").open(), delimiter="\t"))
    names = rows[0][1:]
    idx = {n: i for i, n in enumerate(names)}
    vals = {}
    for row in rows[1:]:
        a = row[0]
        for j, n in enumerate(names):
            vals[(a, n)] = float(row[j + 1])
    return vals, idx


def test_king_recovers_pedigree(tmp_path):
    out = _run(tmp_path)
    vals, _ = _matrix(out)
    assert abs(vals[("FOUNDER_A", "DUP_A")] - 0.5) < 0.03      # duplicate
    assert abs(vals[("FOUNDER_A", "CHILD_AB")] - 0.25) < 0.05  # parent-child
    assert abs(vals[("FOUNDER_B", "CHILD_AB")] - 0.25) < 0.05  # parent-child
    assert vals[("FOUNDER_A", "FOUNDER_B")] < 0.05             # unrelated


def test_ibd_proportions(tmp_path):
    out = _run(tmp_path, "--method", "IBD")
    summary = json.loads((out / "kinship_summary.json").read_text())
    pairs = {(p["sample_a"], p["sample_b"]): p for p in summary["related_pairs"]}
    pc = pairs[("FOUNDER_A", "CHILD_AB")]
    assert pc["ibd1"] > 0.9 and pc["relationship_class"] == "first_degree"
    dup = pairs[("FOUNDER_A", "DUP_A")]
    assert dup["ibd2"] > 0.9 and dup["relationship_class"] == "identical"


def test_relationship_classes_present(tmp_path):
    out = _run(tmp_path)
    summary = json.loads((out / "kinship_summary.json").read_text())
    classes = {p["relationship_class"] for p in summary["related_pairs"]}
    assert "identical" in classes and "first_degree" in classes
