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


def test_per_individual_roh_and_heuristic_ne(tmp_path):
    rng = np.random.default_rng(0)
    d = rng.binomial(2, 0.4, (4, 800))
    d[0, :200] = 2 * rng.integers(0, 2, 200)      # one individual homozygous on chr1
    sites = [(f"chr{1 + j // 200}", 50_000 * (j % 200 + 1), "A", "G") for j in range(800)]
    _run(tmp_path / "o", "run_forecaster.py", _vcf(tmp_path / "x.vcf", d, sites),
         "--generation-time", 4)
    froh = {r["sample"]: float(r["froh"]) for r in _tsv(tmp_path / "o" / "inbreeding_stats.tsv")}
    assert 0.2 < froh["s0"] < 0.3 and max(froh[s] for s in ("s1", "s2", "s3")) < 0.1
    f = json.loads((tmp_path / "o" / "inbreeding_forecast.json").read_text())["forecast"]
    assert f["ne_source"] in ("ld", "roh_heuristic")
    if f["generations_to_critical"] is not None:
        assert f["years_to_critical"] == 4 * f["generations_to_critical"]


def test_no_ne_gives_flat_projection(tmp_path):
    d = np.ones((4, 100), dtype=int)               # every call heterozygous: no ROH, no LD
    r = _run(tmp_path / "o", "run_forecaster.py", _vcf(tmp_path / "x.vcf", d))
    f = json.loads((tmp_path / "o" / "inbreeding_forecast.json").read_text())["forecast"]
    assert f["effective_population_size"] is None and f["projected_f_50gen"] == f["current_f"]
    assert "No Ne estimate" in r.stderr
