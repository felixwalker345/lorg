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


def _wright_fisher(ne, n_loci, n_sampled, seed):
    """Random mating at constant Ne; loci are unlinked."""
    rng = np.random.default_rng(seed)
    a, b = rng.integers(0, 2, (2, ne, n_loci))
    for _ in range(12):
        f, m = rng.integers(0, ne, (2, ne))
        a, b = (np.where(rng.random((ne, n_loci)) < 0.5, x[k], y[k])
                for x, y, k in ((a, b, f), (a, b, m)))
    return (a + b)[rng.choice(ne, n_sampled, replace=False)]


def _estimates(out):
    return {e["method"]: e for e in json.loads((out / "ne_summary.json").read_text())["estimates"]}


def test_ld_ne_recovers_drift(tmp_path):
    vcf = _vcf(tmp_path / "x.vcf", _wright_fisher(60, 800, 50, seed=3))
    _run(tmp_path / "o", "run_estimator.py", vcf)
    e = _estimates(tmp_path / "o")["ld_based"]
    assert e["ne_lower_ci"] < 60 < e["ne_upper_ci"]
    assert 40 < e["ne"] < 90


def test_callable_length_scales_theta_ne(tmp_path):
    vcf = _vcf(tmp_path / "x.vcf", np.random.default_rng(0).binomial(2, 0.3, (10, 100)))
    ne = {}
    for length in (100_000, 200_000):
        _run(tmp_path / str(length), "run_estimator.py", vcf, "--callable-length", length)
        ne[length] = _estimates(tmp_path / str(length))["watterson"]["ne"]
    assert abs(ne[100_000] / ne[200_000] - 2) < 0.01


def test_span_is_summed_within_chromosomes(tmp_path):
    sites = [("1", 1, "A", "G"), ("1", 100, "A", "G"), ("2", 9_000_001, "A", "G"),
             ("2", 9_000_100, "A", "G")]
    vcf = _vcf(tmp_path / "x.vcf", [[0, 1, 1, 0], [1, 0, 1, 1]], sites)
    assert "variant span (200 bp)" in _run(tmp_path / "o", "run_estimator.py", vcf).stderr
