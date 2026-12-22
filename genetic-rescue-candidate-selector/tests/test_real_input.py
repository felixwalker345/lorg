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


def _populations(tmp_path):
    rng = np.random.default_rng(0)
    p = rng.uniform(0.1, 0.5, 400)
    rec = _vcf(tmp_path / "rec.vcf", rng.binomial(2, p * 0.5, (8, 400)))
    donors = [_vcf(tmp_path / f"{n}.vcf", rng.binomial(2, p, (8, 400))) for n in ("d1", "d2")]
    return rec, donors


def _rows(out):
    return {r["donor"]: r for r in _tsv(out / "rescue_candidates.tsv")}


def test_relative_metadata(tmp_path):
    rec, donors = _populations(tmp_path)
    m = tmp_path / "m.tsv"
    m.write_text("population\tecotype_match\tgeographic_distance_km\nd1\ttrue\t10\nd2\tFalse\t10\n")
    _run(tmp_path / "o", "run_selector.py", "--recipient", rec, "--donors", *donors, "--pop-map", m)
    rows = _rows(tmp_path / "o")
    assert (rows["d1"]["ecotype_match"], rows["d2"]["ecotype_match"]) == ("True", "False")
    gap = float(rows["d2"]["outbreeding_depression_risk"]) - float(rows["d1"]["outbreeding_depression_risk"])
    assert 0.2 < gap < 0.4                         # the 0.3 mismatch penalty


def test_ecotype_and_coordinates(tmp_path):
    rec, donors = _populations(tmp_path)
    m = tmp_path / "m.tsv"
    m.write_text("population\tecotype\tlatitude\tlongitude\nrecipient\talpine\t0\t0\n"
                 "d1\tAlpine\t0\t1\n")
    r = _run(tmp_path / "o", "run_selector.py", "--recipient", rec, "--donors", *donors, "--pop-map", m)
    rows = _rows(tmp_path / "o")
    assert rows["d1"]["ecotype_match"] == "True"
    assert abs(float(rows["d1"]["distance_km"]) - 111.2) < 0.5   # one degree at the equator
    assert rows["d2"]["ecotype_match"] == "" and "No metadata row for: d2" in r.stderr


def test_different_site_sets_are_aligned(tmp_path):
    rng = np.random.default_rng(1)
    d = rng.binomial(2, 0.4, (8, 300))
    sites = [("1", 10 * (j + 1), "A", "G") for j in range(300)]
    rec = _vcf(tmp_path / "rec.vcf", d, sites)
    donor = _vcf(tmp_path / "d.vcf", d[:, 100:], sites[100:])
    _run(tmp_path / "o", "run_selector.py", "--recipient", rec, "--donors", donor)
    row = _rows(tmp_path / "o")["d"]
    assert float(row["heterozygosity_gain"]) == 0  # same genotypes: nothing to gain


def test_same_length_but_different_alleles_is_refused(tmp_path):
    d = np.random.default_rng(1).binomial(2, 0.4, (8, 50))
    rec = _vcf(tmp_path / "rec.vcf", d)
    donor = _vcf(tmp_path / "d.vcf", d, [(f"chr{1 + j * 4 // 50}", 1000 * (j + 1), "C", "T") for j in range(50)])
    r = _run(tmp_path / "o", "run_selector.py", "--recipient", rec, "--donors", donor, ok=False)
    assert "share no sites" in r.stderr
