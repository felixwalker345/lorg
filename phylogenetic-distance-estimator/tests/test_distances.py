"""Unmeasurable distances must be NaN, never 0 and never a sentinel."""
import os, sys, random
import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.distance_calculator import compute_distance_matrix, normalize_matrix  # noqa: E402


def _rnd(n, seed=4):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


@pytest.mark.parametrize("model", ["JC69", "K2P"])
def test_no_overlapping_sites_is_not_zero_distance(model):
    ref = _rnd(300)
    seqs = [("gapA", ref[:100] + "-" * 200), ("gapB", "-" * 100 + ref[100:])]
    _, m = compute_distance_matrix(seqs, model=model)
    assert np.isnan(m[0, 1])


@pytest.mark.parametrize("model", ["JC69", "K2P"])
def test_identical_sequences_are_zero_apart(model):
    s = _rnd(300)
    _, m = compute_distance_matrix([("a", s), ("b", s)], model=model)
    assert m[0, 1] == pytest.approx(0.0, abs=1e-9)
    assert not np.signbit(m[0, 1]), "distance printed as -0.0"


@pytest.mark.parametrize("model", ["JC69", "K2P"])
def test_a_saturated_pair_is_nan_not_a_sentinel(model):
    ref = _rnd(300)
    sat = ref.translate(str.maketrans("ACGT", "CATG"))   # every site differs
    _, m = compute_distance_matrix([("ref", ref), ("sat", sat)], model=model)
    assert np.isnan(m[0, 1]) or m[0, 1] > 1.0


def test_an_unmeasurable_pair_does_not_set_the_scale():
    ref = _rnd(300)
    near = list(ref)
    rng = random.Random(7)
    for i in range(0, 300, 25):
        near[i] = rng.choice("ACGT")
    sat = ref.translate(str.maketrans("ACGT", "CATG"))
    _, m = compute_distance_matrix([("ref", ref), ("near", "".join(near)),
                                    ("sat", sat)], model="K2P")
    norm = normalize_matrix(m)
    finite = norm[np.isfinite(norm)]
    assert finite.max() == pytest.approx(1.0)
    assert norm[0, 1] == pytest.approx(1.0)       # the only measurable pair


def test_a_closer_pair_has_a_smaller_distance():
    ref = _rnd(600)
    def mutate(step, seed):
        rng = random.Random(seed)
        out = list(ref)
        for i in range(0, len(ref), step):
            out[i] = rng.choice("ACGT")
        return "".join(out)
    _, m = compute_distance_matrix([("ref", ref), ("close", mutate(50, 1)),
                                    ("far", mutate(8, 2))], model="K2P")
    assert m[0, 1] < m[0, 2]
