"""The selection test must not call neutral genes selected."""

import subprocess
import sys
from pathlib import Path

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.dnds_calculator import compute_gene_dnds           # noqa: E402
from src.fdr_corrector import apply_fdr                     # noqa: E402
from src.genetic_code import CODON_TABLE                     # noqa: E402
from src import lrt_tester                                    # noqa: E402
from src.lrt_tester import selection_pvalue                   # noqa: E402

TOOL_DIR = Path(__file__).resolve().parent.parent
SENSE = [c for c in CODON_TABLE if CODON_TABLE[c] != "*"]


def _gene(rng, n_species=6, n_codons=300, divergence=0.03, omega=1.0):
    """Mutate one ancestor down independent branches at a chosen dN/dS."""
    ancestor = [SENSE[i] for i in rng.integers(0, len(SENSE), n_codons)]
    out = {}
    for s in range(n_species):
        codons = list(ancestor)
        for _ in range(rng.poisson(divergence * 3 * n_codons)):
            i, k = rng.integers(n_codons), rng.integers(3)
            mutant = codons[i][:k] + "ACGT"[rng.integers(4)] + codons[i][k + 1:]
            if mutant == codons[i] or CODON_TABLE[mutant] == "*":
                continue
            synonymous = CODON_TABLE[mutant] == CODON_TABLE[codons[i]]
            keep = min(1.0, 1.0 / omega) if synonymous else min(1.0, omega)
            if rng.random() < keep:
                codons[i] = mutant
        out[f"species_{s}"] = "".join(codons)
    return out


def _run(omega, n_genes=30, seeds=(0, 1, 2)):
    tested = []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        genes = {f"gene_{k}": compute_gene_dnds(_gene(rng, omega=omega))
                 for k in range(n_genes)}
        tested += apply_fdr(lrt_tester.test_all_genes(genes))
    return tested


def test_neutral_genes_are_not_called_selected():
    tested = _run(omega=1.0)
    assert sum(g["lrt_pval"] < 0.05 for g in tested) <= 0.15 * len(tested)
    assert sum(g["significant"] for g in tested) <= 0.05 * len(tested)


def test_selected_genes_are_found():
    tested = _run(omega=3.0)
    assert sum(g["significant"] for g in tested) >= 0.7 * len(tested)


def test_p_value_needs_the_substitution_counts():
    """A p-value cannot come from omega alone: that was the original fault."""
    few = selection_pvalue(nd=9, sd=1, n_sites=750, s_sites=250, n_independent=1.0)[0]
    many = selection_pvalue(nd=900, sd=100, n_sites=750, s_sites=250, n_independent=1.0)[0]
    assert few > 0.2 and many < 1e-6      # same omega, different evidence


def test_purifying_selection_is_not_significant():
    assert not any(g["significant"] for g in _run(omega=0.2))


def test_demo_finds_the_planted_genes(tmp_path):
    r = subprocess.run([sys.executable, "run_detector.py", "--demo", "--output-dir",
                        str(tmp_path / "o"), "--no-plot"], cwd=TOOL_DIR,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rows = list(__import__("csv").DictReader(open(tmp_path / "o" / "dnds_table.csv")))
    planted = [r for r in rows if r["gene"] in ("gene_01", "gene_02", "gene_03")]
    assert all(float(r["omega"]) > 1 for r in planted)
    assert all(float(r["omega"]) < 1 for r in rows if r not in planted)
