"""Blocks must not bridge an insertion, and identity must be measured."""
import os, sys, random
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.pipeline import run_pipeline        # noqa: E402


class _Args:
    def __init__(self, **kw):
        self.fasta1 = None; self.fasta2 = None; self.demo = False
        self.no_plot = True; self.output_dir = None
        self.kmer_size = 15; self.min_chain_score = 3
        self.min_block_length = 1000
        self.__dict__.update(kw)


def _fa(path, seq):
    path.write_text(">chr1\n" + "\n".join(seq[i:i + 60]
                                          for i in range(0, len(seq), 60)) + "\n")
    return str(path)


def _rnd(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _blocks(tmp_path, s2, name):
    s1 = _rnd(20000, 11)
    out = tmp_path / name
    run_pipeline(_Args(fasta1=_fa(tmp_path / (name + "1.fa"), s1),
                       fasta2=_fa(tmp_path / (name + "2.fa"), s2(s1)),
                       output_dir=str(out)))
    lines = (out / "synteny_blocks.csv").read_text().strip().split("\n")
    head = lines[0].split(",")
    return [dict(zip(head, l.split(","))) for l in lines[1:]]


def test_a_block_does_not_bridge_an_unrelated_insertion(tmp_path):
    filler = _rnd(10000, 99)
    rows = _blocks(tmp_path, lambda s: s[:2000] + filler + s[12000:], "ins")
    assert len(rows) >= 2
    assert not any(int(r["g1_end"]) - int(r["g1_start"]) > 15000 for r in rows)


def test_seed_coverage_reflects_divergence(tmp_path):
    def mutate(s):
        rng = random.Random(5)
        out = list(s)
        for i in range(0, len(s), 20):
            out[i] = rng.choice("ACGT")
        return "".join(out)
    rows = _blocks(tmp_path, mutate, "snp")
    cov = [float(r["seed_coverage"]) for r in rows]
    assert cov and all(c < 0.999 for c in cov), cov


def test_an_inversion_is_reported_at_its_true_coordinates(tmp_path):
    def invert(s):
        rc = s[5000:10000].translate(str.maketrans("ACGT", "TGCA"))[::-1]
        return s[:5000] + rc + s[10000:]
    rows = _blocks(tmp_path, invert, "inv")
    inv = [r for r in rows if r["type"] == "inversion"]
    assert len(inv) == 1
    r = inv[0]
    for key, truth in (("g1_start", 5000), ("g1_end", 10000),
                       ("g2_start", 5000), ("g2_end", 10000)):
        assert abs(int(r[key]) - truth) <= 20, (key, r[key])
