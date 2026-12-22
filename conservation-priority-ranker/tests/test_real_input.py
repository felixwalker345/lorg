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


def _sites(n, offset=0):
    return [(f"chr{1 + j % 2}", 1000 * (j + 1 + offset), "A", "G") for j in range(n)]


def test_files_with_different_sites_are_aligned(tmp_path):
    d = np.random.default_rng(0).binomial(2, 0.4, (8, 300))
    a = _vcf(tmp_path / "a.vcf", d, _sites(300))
    b = _vcf(tmp_path / "b.vcf", d[:, 100:], _sites(200, 100))
    r = _run(tmp_path / "o", "run_ranker.py", "--vcfs", a, b)
    assert "Using 200 sites shared" in r.stderr
    x, y = _tsv(tmp_path / "o" / "conservation_priorities.tsv")
    # Identical genotypes at the shared sites, so identical metrics.
    assert x["composite_score"] == y["composite_score"]
    assert x["unique_allele_fraction"] == "0.0"


def test_same_length_but_different_positions_is_refused(tmp_path):
    d = np.random.default_rng(0).binomial(2, 0.4, (8, 50))
    a = _vcf(tmp_path / "a.vcf", d, _sites(50))
    b = _vcf(tmp_path / "b.vcf", d, _sites(50, 1000))
    assert "share no sites" in _run(tmp_path / "o", "run_ranker.py", "--vcfs", a, b, ok=False).stderr


def test_census_fallback_is_labelled(tmp_path):
    d = np.random.default_rng(0).binomial(2, 0.4, (6, 200))
    a = _vcf(tmp_path / "a.vcf", d, [("1", j + 1, "A", "G") for j in range(200)])
    (tmp_path / "m.tsv").write_text("population\tcensus_size\tthreat_status\na\t100\tEN\nzz\t5\tCR\n")
    r = _run(tmp_path / "o", "run_ranker.py", "--vcfs", a, "--metadata", tmp_path / "m.tsv")
    row, = _tsv(tmp_path / "o" / "conservation_priorities.tsv")
    assert (row["ne_source"], float(row["effective_population_size"])) == ("census_fraction", 20)
    assert "match no VCF name: zz" in r.stderr
