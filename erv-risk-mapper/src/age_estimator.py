"""Estimate ERV insertion age from the divergence between an element's two LTRs."""

SUBSTITUTION_RATE = 2.2e-9  # substitutions per site per year (standard mammalian neutral rate)
MOTIF_LENGTH = 8  # expected LTR motif length used as divergence denominator
MIN_LTR_COMPARABLE = 50   # too few aligned bases to date the insertion
MAX_AGE_MYA = 200.0       # beyond this the clock is saturated anyway


def estimate_age(hit: dict, seed_offset: int = 0) -> float | None:
    """Insertion age in millions of years, or None when it cannot be estimated.

    A full-length ERV inserts with two identical LTRs, so the divergence between
    them is a molecular clock: age = divergence / (2 * substitution_rate). That
    needs both LTR sequences, which this tool's k-mer scan does not recover, so
    the age is None unless the caller supplies ``ltr5_seq`` and ``ltr3_seq`` of
    equal length.

    Earlier versions returned a random number here, seeded from the hash of the
    element's coordinates. Python salts string hashes per process, so the same
    genome gave a different age, and a different risk tier, on every run.
    """
    left, right = hit.get("ltr5_seq"), hit.get("ltr3_seq")
    if not left or not right or len(left) != len(right):
        return None
    compared = [(a, b) for a, b in zip(left.upper(), right.upper())
                if a in "ACGT" and b in "ACGT"]
    if len(compared) < MIN_LTR_COMPARABLE:
        return None
    divergence = sum(a != b for a, b in compared) / len(compared)
    age_mya = divergence / (2 * SUBSTITUTION_RATE) / 1_000_000
    return round(min(age_mya, MAX_AGE_MYA), 2)

