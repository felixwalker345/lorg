"""The variant count must reflect the divergence, not the sampling."""
import os, sys, random
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.sequence_aligner import align_genomes          # noqa: E402
from src.impact_annotator import annotate_impact as annotate_variants  # noqa: E402


def _seq(n, seed=1):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_three_snvs_are_called_three_times_not_hundreds():
    p = _seq(2000)
    t = list(p)
    for i in (100, 1000, 1500):
        t[i] = "A" if p[i] != "A" else "C"
    v, _ = align_genomes({"chr1": p}, {"chr1": "".join(t)})
    assert len(v) == 3
    assert sorted(x["pos"] for x in v) == [100, 1000, 1500]


def test_count_does_not_depend_on_n_samples():
    p = _seq(2000)
    t = list(p); t[100] = "A" if p[100] != "A" else "C"
    counts = {len(align_genomes({"chr1": p}, {"chr1": "".join(t)},
                                n_samples=n)[0]) for n in (4, 40, 1000)}
    assert counts == {1}


def test_one_deletion_gives_one_variant_not_a_cascade():
    p = _seq(2000)
    t = p[:300] + p[306:]            # a single 6 bp deletion
    v, _ = align_genomes({"chr1": p}, {"chr1": t})
    assert len(v) == 1
    assert "DEL" in v[0]["type"] and v[0]["pos"] == 300


def test_identical_sequences_give_nothing():
    p = _seq(1500)
    v, _ = align_genomes({"chr1": p}, {"chr1": p})
    assert v == []


def test_a_synonymous_change_can_be_called_synonymous(tmp_path):
    # CDS 101-400 on the plus strand; TTA -> TTG at 1-based 103 is Leu -> Leu.
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\n"
                   "chr1\tt\tgene\t101\t400\t.\t+\t.\tID=g1\n"
                   "chr1\tt\tCDS\t101\t400\t.\t+\t0\tID=c1;Parent=g1\n")
    p = _seq(600)
    p = p[:100] + "TTA" + p[103:]
    t = p[:102] + "G" + p[103:]
    v, _ = align_genomes({"chr1": p}, {"chr1": t})
    ann = annotate_variants(v, str(gff))
    cats = [a["impact_category"] if isinstance(a, dict) else a.impact_category
            for a in ann]
    assert "coding_synonymous" in cats


def test_a_variant_on_a_cds_first_base_is_coding_not_regulatory(tmp_path):
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\n"
                   "chr1\tt\tgene\t450\t450\t.\t+\t.\tID=g2\n"
                   "chr1\tt\tCDS\t450\t450\t.\t+\t0\tID=c2;Parent=g2\n")
    p = _seq(600)
    t = list(p); t[449] = "A" if p[449] != "A" else "C"
    v, _ = align_genomes({"chr1": p}, {"chr1": "".join(t)})
    ann = annotate_variants(v, str(gff))
    cats = [a["impact_category"] if isinstance(a, dict) else a.impact_category
            for a in ann]
    assert any(c.startswith("coding") for c in cats), cats
