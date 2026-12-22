"""Damage correction: arithmetic, and behaviour on simulated damaged samples."""

import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

TOOL_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TOOL_DIR))
from src import damage, simulate  # noqa: E402
from src.pipeline import run_pipeline  # noqa: E402
from src.vcf_parser import write_vcf  # noqa: E402

sys.path.pop(0)


def _run(tmp_path, monkeypatch, told=None, fixed_sites=False, **kw):
    gm, truth = simulate.make_damaged(**kw)
    if told is not None:
        truth["damage_rates"] = {s: told for s in truth["damage_rates"]}
    with monkeypatch.context() as m:
        m.setattr(simulate, "make_damaged", lambda: (gm, truth))
        r = run_pipeline(None, None, tmp_path, demo_damage=True, no_plot=True,
                         test="f4_ratio", fixed_sites=fixed_sites)
    return r["genome_wide_result"]


def test_correction_inverts_damage_in_expectation():
    e, p = 0.1, 0.3
    # p is the frequency of T at C>T (alt) and T>C (ref); columns are the two sites.
    seen = p + (1 - p) * e
    expected = np.array([[2 * seen, 2 * (1 - seen)]])
    fixed = damage.correct_dosages(expected, np.array(["C", "T"]), np.array(["T", "C"]), [e])
    assert np.allclose(fixed, [[2 * p, 2 * (1 - p)]])


def test_transversions_and_missing_calls_are_untouched():
    g = np.array([[0, 1, 2, -1]], dtype=np.int8)
    fixed = damage.correct_dosages(g, np.array(list("ACGC")), np.array(list("CATT")), [0.1])
    assert fixed[0, :3].tolist() == [0, 1, 2] and np.isnan(fixed[0, 3])


def test_rate_from_both_profile_formats():
    rate = damage.rate_from_profile({"ct_rate_5prime": [0.2, 0.1], "ga_rate_3prime": [0.2, 0.1],
                                     "mean_fragment_length": 50})
    assert rate == pytest.approx(0.3 / 50)
    end = {"amplitude": 0.24, "rate": 0.3, "background": 0.001}
    rate = damage.rate_from_profile({"damage_model": {"five_prime": end, "three_prime": end},
                                     "fragment_length": {"mean": 80}})
    assert rate == pytest.approx(0.24 / 0.3 / 80)
    with pytest.raises(ValueError):
        damage.rate_from_profile({"ct_rate_5prime": [0.2]})


@pytest.fixture
def few_invariant(monkeypatch):
    """Invariant sites contribute nothing when damage is on one side; keep it quick."""
    with monkeypatch.context() as m:
        m.setattr(simulate, "N_INVARIANT", 10_000)
        yield


def test_damaged_p2_without_gene_flow(tmp_path, monkeypatch, few_invariant):
    runs = [_run(tmp_path, monkeypatch, seed=s, rate=0.1) for s in (1, 2, 3)]
    assert all(r["damage"]["uncorrected_z"] >= 3 for r in runs)      # the problem
    assert not any(r["significant"] for r in runs)                   # the fix


def test_gene_flow_survives_correction(tmp_path, monkeypatch, few_invariant):
    r = _run(tmp_path, monkeypatch, seed=1, rate=0.1, flow=0.15)
    assert r["significant"] and abs(r["f4_ratio"] - 0.15) < 3 * r["f4_ratio_se"] < 0.12


def test_damage_on_both_sides_uses_transversions(tmp_path, monkeypatch):
    kw = dict(seed=1, rate=0.03, damaged_pops=("pop2", "pop3"))
    r = _run(tmp_path, monkeypatch, **kw)
    assert r["damage"]["mode"] == "transversions" and not r["significant"]
    assert r["damage"]["uncorrected_z"] > 10
    r = _run(tmp_path, monkeypatch, all_sites=True, fixed_sites=True, **kw)
    assert r["damage"]["mode"] == "corrected" and not r["significant"]
    # Claiming fixed sites for a variants-only file is caught by the transversions.
    r = _run(tmp_path, monkeypatch, fixed_sites=True, **kw)
    assert abs(r["damage"]["corrected_z"]) >= 3 and not r["significant"]


@pytest.mark.parametrize("coding", ["haploid", "diploid"])
def test_cli_with_damage_table(tmp_path, coding, few_invariant):
    gm, truth = simulate.make_damaged(seed=1, rate=0.1)
    write_vcf(str(tmp_path / "x.vcf"), gm)
    if coding == "haploid":      # the damaged samples (columns 19-28) as 0 and 1
        lines = (tmp_path / "x.vcf").read_text().splitlines()
        for i, line in enumerate(lines):
            if not line.startswith("#"):
                f = line.split("\t")
                f[19:29] = [c[0] for c in f[19:29]]
                lines[i] = "\t".join(f)
        (tmp_path / "x.vcf").write_text("\n".join(lines) + "\n")
    (tmp_path / "p.tsv").write_text("sample\tpopulation\n" + "".join(
        f"{s}\t{p}\n" for s, p in truth["pop_map"].items()))
    # 0.1 per base, as a flat profile over 50 bp fragments.
    (tmp_path / "prof.json").write_text(json.dumps({
        "ct_rate_5prime": [0.1] * 50, "ga_rate_3prime": [0.1] * 50, "mean_fragment_length": 50}))
    (tmp_path / "d.tsv").write_text("sample\tdamage_rate\tprofile\n" + "".join(
        f"{s}\t0.1\t\n" if i % 2 else f"{s}\t\tprof.json\n"
        for i, s in enumerate(truth["damage_rates"])))
    cmd = [sys.executable, "run_detector.py", tmp_path / "x.vcf", "--pop-map", tmp_path / "p.tsv",
           "--damage", tmp_path / "d.tsv", "-o", tmp_path / "o", "--no-plot"]
    r = subprocess.run(list(map(str, cmd)), cwd=TOOL_DIR, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    row, = csv.DictReader(open(tmp_path / "o" / "introgression_summary.tsv"), delimiter="\t")
    assert row["damage_mode"] == "corrected" and row["significant"] == "False"
    assert float(row["damage_uncorrected_z"]) >= 3

    (tmp_path / "d.tsv").write_text("sample\tdamage_rate\nnobody\t0.1\n")
    r = subprocess.run(list(map(str, cmd)), cwd=TOOL_DIR, capture_output=True, text=True)
    assert r.returncode == 1 and "nobody" in r.stderr
