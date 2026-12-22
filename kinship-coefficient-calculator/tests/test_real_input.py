"""Runs on real VCF input, not --demo."""

import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

TOOL_DIR = Path(__file__).resolve().parent.parent


def _vcf(path, dosages, sites=None, samples=None, gts=("0/0", "0/1", "1/1")):
    """Write (samples, sites) dosages; -1 is missing."""
    dosages = np.asarray(dosages)
    n, m = dosages.shape
    sites = sites or [(f"chr{1 + j * 4 // m}", 1000 * (j + 1), "A", "G") for j in range(m)]
    samples = samples or [f"s{i}" for i in range(n)]
    lines = ["##fileformat=VCFv4.2",
             "\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + samples)]
    for j, (chrom, pos, ref, alt) in enumerate(sites):
        calls = [gts[d] if d >= 0 else "./." for d in dosages[:, j]]
        lines.append("\t".join([chrom, str(pos), ".", ref, alt, ".", "PASS", ".", "GT", *calls]))
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def _run(out, script, *args, ok=True):
    r = subprocess.run([sys.executable, script, *map(str, args), "-o", str(out), "--no-plot"],
                       cwd=TOOL_DIR, capture_output=True, text=True)
    assert (r.returncode == 0) is ok, r.stderr
    return r


def _tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def test_vcf_input_and_threshold(tmp_path):
    rng = np.random.default_rng(0)
    p = rng.uniform(0.1, 0.5, 3000)
    a, b = rng.binomial(2, p), rng.binomial(2, p)
    child = rng.binomial(1, a / 2) + rng.binomial(1, b / 2)
    vcf = _vcf(tmp_path / "x.vcf", [a, b, child], samples=["a", "b", "child"])
    _run(tmp_path / "o", "run_calculator.py", vcf)
    rows = _tsv(tmp_path / "o" / "kinship_pairs.tsv")
    assert {(r["sample_a"], r["sample_b"]) for r in rows} == {("a", "child"), ("b", "child")}
    assert all(r["relationship_class"] == "first_degree" for r in rows)


def test_pseudo_haploid_is_not_estimated(tmp_path):
    rng = np.random.default_rng(1)
    d = 2 * rng.integers(0, 2, (3, 200))
    r = _run(tmp_path / "o", "run_calculator.py", _vcf(tmp_path / "x.vcf", d))
    assert "could not be estimated" in r.stderr
    s = json.loads((tmp_path / "o" / "kinship_summary.json").read_text())
    assert s["n_pairs_not_estimated"] == 3 and s["related_pairs"] == []


def test_haploid_calls_are_missing_and_indels_skipped(tmp_path):
    sys.path.insert(0, str(TOOL_DIR))
    try:
        from src.vcf_parser import parse_vcf
    finally:
        sys.path.pop(0)
    sites = [("1", 10, "A", "G"), ("1", 20, "AT", "G"), ("1", 30, "A", "G,T")]
    m = parse_vcf(_vcf(tmp_path / "x.vcf", [[0, 0, 0], [1, 1, 1]], sites, gts=("0", "1", "1/1")))
    assert m.n_sites == 1 and (m.dosages == -1).all()
