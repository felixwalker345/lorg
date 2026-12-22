"""Ages must be measured or absent, never invented; windows must obey the flag."""
import os, sys, random
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.age_estimator import estimate_age              # noqa: E402
from src.erv_detector import detect_erv_windows         # noqa: E402
from src.risk_scorer import score_hit                      # noqa: E402


def test_no_ltr_sequences_means_no_age():
    assert estimate_age({"chrom": "chr1", "start": 0, "end": 5000}) is None


def test_an_age_is_reproducible_and_grows_with_divergence():
    ltr = "".join(random.Random(2).choice("ACGT") for _ in range(400))
    def diverge(step):
        out = list(ltr)
        rng = random.Random(9)
        for i in range(0, len(ltr), step):
            out[i] = rng.choice("ACGT")
        return "".join(out)
    near = estimate_age({"ltr5_seq": ltr, "ltr3_seq": diverge(100)})
    far = estimate_age({"ltr5_seq": ltr, "ltr3_seq": diverge(20)})
    again = estimate_age({"ltr5_seq": ltr, "ltr3_seq": diverge(100)})
    assert near == again                    # same input, same answer
    assert 0 < near < far


def test_identical_ltrs_are_a_recent_insertion():
    ltr = "".join(random.Random(3).choice("ACGT") for _ in range(300))
    assert estimate_age({"ltr5_seq": ltr, "ltr3_seq": ltr}) == pytest.approx(0.0)


def test_too_short_an_ltr_gives_no_age():
    assert estimate_age({"ltr5_seq": "ACGT", "ltr3_seq": "ACGA"}) is None


def test_risk_is_scored_without_an_age():
    hit = {"chrom": "chr1", "start": 0, "end": 5000, "score": 0.5,
           "age_mya": None, "env_intact": True, "gag_intact": True,
           "pol_intact": False}
    out = score_hit(hit)
    assert out is not None


def test_window_size_changes_the_windows():
    from src.fasta_parser import make_demo_genome
    genome = make_demo_genome()
    wide = detect_erv_windows(genome, window_size=5000)
    narrow = detect_erv_windows(genome, window_size=1000)
    assert wide and narrow
    assert [(h["start"], h["end"]) for h in wide] != \
           [(h["start"], h["end"]) for h in narrow]
    assert all(h["end"] - h["start"] <= 1000 for h in narrow)


def test_short_kmer_signatures_fire_on_random_sequence():
    """Recorded, not desired: the detector's motifs are too short to be specific.

    Six-base motifs occur by chance every few hundred bases, so a long random
    window matches three of them readily. The README says the hits are a
    screen, not evidence; this pins the measurement behind that warning.
    """
    rng = random.Random(21)
    windows = [{"chr%d" % i: "".join(rng.choice("ACGT") for _ in range(5000))}
               for i in range(10)]
    positive = sum(1 for g in windows if detect_erv_windows(g, window_size=5000))
    assert positive >= 5, positive
