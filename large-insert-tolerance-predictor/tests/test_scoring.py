"""Absent loci must not outrank real ones, and insert size must matter."""
import os, sys, random
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.tolerance_scorer import _size_penalty                    # noqa: E402
from src.feature_annotator import regulatory_proximity_score      # noqa: E402
from src.pipeline import run_pipeline                             # noqa: E402


class _Args:
    def __init__(self, **kw):
        self.bed = None; self.fasta = None; self.gff3 = None
        self.demo = False; self.no_plot = True; self.output_dir = None
        self.insert_size = 10000
        self.__dict__.update(kw)


def _genome(tmp_path, n=20000, seed=3):
    rng = random.Random(seed)
    s = "".join(rng.choice("ACGT") for _ in range(n))
    p = tmp_path / "g.fa"
    p.write_text(">chr1\n" + "\n".join(s[i:i + 60] for i in range(0, n, 60)) + "\n")
    return str(p)


def test_each_doubling_of_insert_size_costs_about_the_same():
    steps = [_size_penalty(s) for s in (6250, 12500, 25000, 50000)]
    drops = [steps[i] - steps[i + 1] for i in range(len(steps) - 1)]
    assert max(drops) - min(drops) < 0.05, drops


def test_a_six_kb_insert_is_not_penalised_like_a_hundred_kb_one():
    assert _size_penalty(6000) - _size_penalty(100_000) > 0.5


def test_regulatory_distance_is_graded_and_unknown_without_annotation():
    assert regulatory_proximity_score({}, "chr1", 5000, 6000) is None
    near = regulatory_proximity_score({}, "chr1", 5000, 6000,
                                      regulatory_features=[{"chrom": "chr1",
                                                            "start": 5500,
                                                            "end": 5600}])
    far = regulatory_proximity_score({}, "chr1", 5000, 6000,
                                     regulatory_features=[{"chrom": "chr1",
                                                           "start": 206000,
                                                           "end": 206100}])
    assert near == 0 and far == 30


def test_a_locus_missing_from_the_genome_is_skipped_not_ranked_first(tmp_path):
    bed = tmp_path / "l.bed"
    bed.write_text("chr1\t5000\t6000\treal\nchrZZZ\t1000\t2000\tabsent\n"
                   "chr1\t900000\t901000\tpast_end\n")
    out = tmp_path / "out"
    run_pipeline(_Args(bed=str(bed), fasta=_genome(tmp_path),
                       output_dir=str(out)))
    rows = (out / "composite_ranked_sites.csv").read_text()
    assert "real" in rows
    assert "absent" not in rows and "past_end" not in rows


def test_insert_size_changes_the_score(tmp_path):
    bed = tmp_path / "l.bed"
    bed.write_text("chr1\t5000\t6000\treal\n")
    fa = _genome(tmp_path)
    got = []
    for size in (6000, 80000):
        out = tmp_path / ("o%d" % size)
        run_pipeline(_Args(bed=str(bed), fasta=fa, output_dir=str(out),
                           insert_size=size))
        got.append((out / "composite_ranked_sites.csv").read_text())
    assert got[0] != got[1]
