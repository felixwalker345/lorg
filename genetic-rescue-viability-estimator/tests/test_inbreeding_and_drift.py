"""F must measure inbreeding, and replicates must actually differ."""
import os, sys
import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.vcf_parser import parse_vcf_legacy                       # noqa: E402
from src.wf_simulator import run_wf_simulation, run_baseline_simulation  # noqa: E402
from src.viability_scorer import compute_viability_score          # noqa: E402
from src.froh_calculator import froh_from_population_data         # noqa: E402

HDR = ("##fileformat=VCFv4.2\n"
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")


def _vcf(tmp_path, samples, rows):
    p = tmp_path / "t.vcf"
    body = "".join("chr1\t%d\t.\tA\tC\t.\tPASS\t.\tGT\t%s\n" % (i * 100 + 1, "\t".join(r))
                   for i, r in enumerate(rows))
    p.write_text(HDR + "\t".join(samples) + "\n" + body)
    return str(p)


def test_missing_calls_are_not_counted_as_inbreeding(tmp_path):
    # MISSY is heterozygous wherever it is called, and missing elsewhere; it
    # must not look more inbred than a sample called at every site.
    rows = [["0/1", "0/1", "0/1"], ["0/1", "0/1", "./."],
            ["0/1", "0/1", "./."], ["0/0", "0/1", "0/1"]]
    out = parse_vcf_legacy(_vcf(tmp_path, ["A", "HET", "MISSY"], rows))
    f = {d["individual"]: d["F_initial"] for d in out}
    assert f["MISSY"] == pytest.approx(f["HET"], abs=0.15)


def test_a_monomorphic_vcf_is_refused(tmp_path):
    rows = [["0/0", "0/0"], ["0/0", "0/0"]]
    with pytest.raises(ValueError, match="varies"):
        parse_vcf_legacy(_vcf(tmp_path, ["A", "B"], rows))


def test_a_vcf_with_no_calls_is_refused(tmp_path):
    with pytest.raises(ValueError, match="no genotype calls"):
        parse_vcf_legacy(_vcf(tmp_path, ["A", "B"], [["./.", "./."]]))


def test_a_fully_homozygous_sample_is_more_inbred_than_a_heterozygous_one(tmp_path):
    rows = [["1/1", "0/1"], ["0/0", "0/1"], ["1/1", "0/1"], ["0/0", "0/1"]]
    f = {d["individual"]: d["F_initial"]
         for d in parse_vcf_legacy(_vcf(tmp_path, ["HOM", "HET"], rows))}
    assert f["HOM"] > f["HET"]


def test_replicates_differ_so_the_interval_has_width():
    r = run_wf_simulation(initial_F=0.2, N_current=50, N_target=200, n_rescue=5,
                          n_generations=30, n_replicates=200, selection_coeff=0.1,
                          rng=np.random.default_rng(1))
    assert r["ci_upper"][-1] - r["ci_lower"][-1] > 0.01


def test_a_rescue_beats_no_rescue():
    kw = dict(initial_F=0.3, N_current=30, N_target=200, n_generations=40,
              n_replicates=300)
    rescued = run_wf_simulation(n_rescue=10, selection_coeff=0.1,
                                rng=np.random.default_rng(2), **kw)
    baseline = run_baseline_simulation(rng=np.random.default_rng(3), **kw)
    scored = compute_viability_score(rescued, kw["initial_F"],
                                     baseline_result=baseline)
    assert scored["score"] > 0


def test_froh_is_no_longer_invented():
    with pytest.raises(NotImplementedError):
        froh_from_population_data([{"F_initial": 0.1}])
