"""Malformed BED lines, missing contigs and both strands must be handled."""
import os, sys, random
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.bed_parser import parse_bed                      # noqa: E402
from src.pwm_scanner import scan_pwms                     # noqa: E402
from src.sequence_extractor import extract_element_sequence  # noqa: E402


def _fa(path, seqs):
    path.write_text("".join(">%s\n%s\n" % (k, v) for k, v in seqs.items()))
    return str(path)


def test_a_track_line_does_not_break_the_bed_parser(tmp_path):
    bed = tmp_path / "e.bed"
    bed.write_text('track name="x" description="y"\nbrowser position chr1\n'
                   "chr1\t100\t300\tel_one\t0\t+\n")
    out = parse_bed(str(bed))
    assert len(out) == 1 and out[0]["id"] == "el_one"


def test_an_element_on_a_missing_contig_is_absent_not_divergent(tmp_path, caplog):
    seqs = {"chr1": "".join(random.Random(1).choice("ACGT") for _ in range(500))}
    el = {"chrom": "chr2", "start": 100, "end": 300, "id": "el_two"}
    import logging
    with caplog.at_level(logging.WARNING):
        got = extract_element_sequence(seqs, el)
    assert got == ""
    assert "does not contain" in caplog.text


def test_a_truncated_element_is_flagged(tmp_path, caplog):
    seqs = {"chr1": "ACGT" * 30}
    el = {"chrom": "chr1", "start": 100, "end": 300, "id": "el_cut"}
    import logging
    with caplog.at_level(logging.WARNING):
        got = extract_element_sequence(seqs, el)
    assert len(got) < 200
    assert caplog.text


def test_a_motif_on_the_reverse_strand_is_found():
    """A transcription factor binds either strand, so both must be scanned."""
    import src.pwm_scanner as ps
    name = "SP1"
    best = ps.PWM_LIBRARY[name]["consensus"].replace("N", "A")
    rc = best.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    filler = "".join(random.Random(2).choice("ACGT") for _ in range(300))
    fwd = ps.scan_pwms(filler[:150] + best + filler[150:])
    rev = ps.scan_pwms(filler[:150] + rc + filler[150:])
    assert fwd[name]["found"] and rev[name]["found"]
    assert rev[name]["strand"] == "-"
    assert rev[name]["score"] == pytest.approx(fwd[name]["score"], abs=1e-9)
