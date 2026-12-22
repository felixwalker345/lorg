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


sys.path.insert(0, str(TOOL_DIR))
from src import simulate  # noqa: E402
from src.pipeline import run_pipeline  # noqa: E402
from src.vcf_parser import write_vcf  # noqa: E402

sys.path.pop(0)


def _demo_run(tmp_path, monkeypatch, background, region, seed):
    monkeypatch.setattr(simulate, "ALPHA_BACKGROUND", background)
    monkeypatch.setattr(simulate, "ALPHA_REGION", region)
    make = simulate.make_demo
    with monkeypatch.context() as m:
        m.setattr(simulate, "make_demo", lambda: make(seed=seed))
        return run_pipeline(None, None, tmp_path, demo=True, no_plot=True, test="f4_ratio")


def test_no_gene_flow_is_not_called(tmp_path, monkeypatch):
    runs = [_demo_run(tmp_path, monkeypatch, 0, 0, seed) for seed in range(100, 115)]
    assert sum(r["genome_wide_result"]["significant"] for r in runs) == 0
    assert sum(bool(r["segments"]) for r in runs) <= 3


def test_local_flow_is_localised_and_measured(tmp_path, monkeypatch):
    strays = 0      # segments are called at a 5 % familywise error rate
    for seed in range(100, 105):
        r = _demo_run(tmp_path, monkeypatch, 0, 0.85, seed)
        assert r["genome_wide_result"]["significant"]
        assert abs(r["genome_wide_result"]["f4_ratio"] - 0.85 / 3) < 0.06
        planted = [s for s in r["segments"] if s["recipient_population"] == "pop2"
                   and s["start"] < 1_100_000 and s["end"] > 1_900_000]
        assert len(planted) == 1
        strays += len(r["segments"]) - 1
    assert strays <= 1


def test_real_vcf_with_two_chromosomes_and_missing_population(tmp_path):
    gm, truth = simulate.make_demo()
    half = gm.n_sites // 2
    gm.chroms[half:] = "chr2"
    gm.positions[half:] -= gm.positions[half] - 1000
    gm.dosages[:10, :50] = -1                      # pop1 uncalled at 50 sites
    write_vcf(str(tmp_path / "x.vcf"), gm)
    (tmp_path / "p.tsv").write_text("sample\tpopulation\n" + "".join(
        f"{s}\t{p}\n" for s, p in truth["pop_map"].items()))
    _run(tmp_path / "o", "run_detector.py", tmp_path / "x.vcf", "--pop-map", tmp_path / "p.tsv")
    windows = _tsv(tmp_path / "o" / "introgression_windows.tsv")
    assert {w["chrom"] for w in windows} == {"chr1", "chr2"}
    assert sum(int(w["n_snps"]) for w in windows) <= gm.n_sites - 50
    assert _tsv(tmp_path / "o" / "introgression_summary.tsv")[0]["significant"] == "True"


def test_pop_map_is_required(tmp_path):
    vcf = _vcf(tmp_path / "x.vcf", [[0, 1]])
    assert "--pop-map" in _run(tmp_path / "o", "run_detector.py", vcf, ok=False).stderr
