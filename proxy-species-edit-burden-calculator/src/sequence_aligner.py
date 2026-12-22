import difflib
from collections import namedtuple
import numpy as np

EDGE_PAD = 100   # context added to each window so its edges align truthfully


# ---------------------------------------------------------------------------
# Public namedtuple returned by align_sequences()
# ---------------------------------------------------------------------------
Alignment = namedtuple("Alignment", ["aligned_seq1", "aligned_seq2", "cigar"])


# ---------------------------------------------------------------------------
# CIGAR helpers
# ---------------------------------------------------------------------------

def _build_cigar(aligned1: str, aligned2: str) -> str:
    """Build a CIGAR string from two gapped alignment strings.

    Operations used:
        M — match or mismatch (both columns are bases)
        I — insertion in seq2 relative to seq1 (seq1 has a gap '-')
        D — deletion in seq2 relative to seq1 (seq2 has a gap '-')
    """
    if not aligned1:
        return ""
    ops = []
    for a, b in zip(aligned1, aligned2):
        if a == "-":
            ops.append("I")
        elif b == "-":
            ops.append("D")
        else:
            ops.append("M")

    # Run-length encode.
    cigar_parts = []
    current_op = ops[0]
    count = 1
    for op in ops[1:]:
        if op == current_op:
            count += 1
        else:
            cigar_parts.append(f"{count}{current_op}")
            current_op = op
            count = 1
    cigar_parts.append(f"{count}{current_op}")
    return "".join(cigar_parts)


# ---------------------------------------------------------------------------
# difflib-based pairwise aligner (fast, pure Python)
# ---------------------------------------------------------------------------

def _difflib_align(seq1: str, seq2: str):
    """Align two sequences using difflib.SequenceMatcher.

    Returns (aligned_seq1, aligned_seq2) with '-' gap characters.
    """
    sm = difflib.SequenceMatcher(None, seq1, seq2, autojunk=False)
    al1: list[str] = []
    al2: list[str] = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        s1 = seq1[i1:i2]
        s2 = seq2[j1:j2]
        if tag == "equal" or tag == "replace":
            # Pad the shorter side with gaps so lengths match.
            len1, len2 = len(s1), len(s2)
            max_len = max(len1, len2)
            al1.append(s1 + "-" * (max_len - len1))
            al2.append(s2 + "-" * (max_len - len2))
        elif tag == "insert":
            # seq2 has extra bases; seq1 gets gaps.
            al1.append("-" * len(s2))
            al2.append(s2)
        elif tag == "delete":
            # seq1 has extra bases; seq2 gets gaps.
            al1.append(s1)
            al2.append("-" * len(s1))
    return "".join(al1), "".join(al2)


# ---------------------------------------------------------------------------
# Public API: align_sequences()
# ---------------------------------------------------------------------------

CHUNK_SIZE = 100_000   # 100 kb windows for large-sequence chunking
CHUNK_OVERLAP = 500    # overlap to avoid missing variants at boundaries


def align_sequences(seq1: str, seq2: str) -> "Alignment":
    """Align two sequences and return an Alignment namedtuple.

    For sequences up to CHUNK_SIZE bp the alignment is computed directly.
    Longer sequences (up to ~10 Mb) are chunked into CHUNK_SIZE windows
    with CHUNK_OVERLAP overlap; alignments are concatenated (the overlapping
    tails from all but the last chunk are trimmed).

    Parameters
    ----------
    seq1 : str
        Proxy (reference) sequence — plain nucleotide string.
    seq2 : str
        Target (query) sequence — plain nucleotide string.

    Returns
    -------
    Alignment
        namedtuple with fields aligned_seq1, aligned_seq2, cigar.
    """
    # Short sequences: align directly.
    if len(seq1) <= CHUNK_SIZE and len(seq2) <= CHUNK_SIZE:
        a1, a2 = _difflib_align(seq1, seq2)
        return Alignment(aligned_seq1=a1, aligned_seq2=a2, cigar=_build_cigar(a1, a2))

    # Long sequences: chunk seq1 and find corresponding region in seq2.
    parts1: list[str] = []
    parts2: list[str] = []

    pos1 = 0
    pos2 = 0
    while pos1 < len(seq1):
        end1 = min(pos1 + CHUNK_SIZE, len(seq1))
        # Estimate the corresponding position in seq2 by proportional scaling.
        scale = len(seq2) / max(len(seq1), 1)
        est_end2 = min(int(end1 * scale) + CHUNK_OVERLAP, len(seq2))
        est_start2 = max(int(pos1 * scale) - CHUNK_OVERLAP, 0)

        chunk1 = seq1[pos1:end1]
        chunk2 = seq2[est_start2:est_end2]

        ca1, ca2 = _difflib_align(chunk1, chunk2)

        # Trim overlap from the end of all but the last chunk to avoid
        # double-counting boundary variants.
        if end1 < len(seq1):
            trim = CHUNK_OVERLAP // 2
            # Only trim if we have enough aligned columns.
            if len(ca1) > trim:
                ca1 = ca1[:-trim]
                ca2 = ca2[:-trim]

        parts1.append(ca1)
        parts2.append(ca2)

        pos1 = end1
        pos2 = est_end2

    aligned1 = "".join(parts1)
    aligned2 = "".join(parts2)
    return Alignment(
        aligned_seq1=aligned1,
        aligned_seq2=aligned2,
        cigar=_build_cigar(aligned1, aligned2),
    )


MATCH = 1
MISMATCH = -1
GAP_OPEN = -5      # cost of starting a gap
GAP_EXTEND = -1    # cost of each base in it


def needleman_wunsch(seq1, seq2):
    """Global alignment with affine gap penalties (Gotoh 1982).

    One gap of six bases costs GAP_OPEN + 6*GAP_EXTEND, which is cheaper than
    two shorter gaps of the same total length. With a single linear penalty, as
    before, the two score the same, so a deletion was liable to be reported as
    two separate events and the edit count came out too high.
    """
    n, m = len(seq1), len(seq2)
    NEG = -10 ** 9
    # M: ...i,j aligned to each other; X: gap in seq2; Y: gap in seq1.
    M = np.full((n + 1, m + 1), NEG, dtype=np.int64)
    X = np.full((n + 1, m + 1), NEG, dtype=np.int64)
    Y = np.full((n + 1, m + 1), NEG, dtype=np.int64)
    tM = np.zeros((n + 1, m + 1), dtype=np.int8)
    tX = np.zeros((n + 1, m + 1), dtype=np.int8)
    tY = np.zeros((n + 1, m + 1), dtype=np.int8)

    M[0, 0] = 0
    for i in range(1, n + 1):
        X[i, 0] = GAP_OPEN + GAP_EXTEND * i
        tX[i, 0] = 1 if i > 1 else 0
    for j in range(1, m + 1):
        Y[0, j] = GAP_OPEN + GAP_EXTEND * j
        tY[0, j] = 2 if j > 1 else 0

    for i in range(1, n + 1):
        si = seq1[i - 1]
        for j in range(1, m + 1):
            sub = MATCH if si == seq2[j - 1] else MISMATCH
            cands = (M[i - 1, j - 1], X[i - 1, j - 1], Y[i - 1, j - 1])
            best = max(cands)
            M[i, j] = best + sub
            tM[i, j] = cands.index(best)

            cands = (M[i - 1, j] + GAP_OPEN + GAP_EXTEND, X[i - 1, j] + GAP_EXTEND)
            X[i, j] = max(cands)
            tX[i, j] = 0 if cands[0] >= cands[1] else 1

            cands = (M[i, j - 1] + GAP_OPEN + GAP_EXTEND, Y[i, j - 1] + GAP_EXTEND)
            Y[i, j] = max(cands)
            tY[i, j] = 0 if cands[0] >= cands[1] else 2

    aligned1, aligned2 = [], []
    i, j = n, m
    ends = (M[n, m], X[n, m], Y[n, m])
    state = ends.index(max(ends))
    while i > 0 or j > 0:
        if state == 0:
            if i == 0:
                state = 2
                continue
            if j == 0:
                state = 1
                continue
            aligned1.append(seq1[i - 1]); aligned2.append(seq2[j - 1])
            state = int(tM[i, j]); i -= 1; j -= 1
        elif state == 1:
            aligned1.append(seq1[i - 1]); aligned2.append("-")
            state = int(tX[i, j]); i -= 1
        else:
            aligned1.append("-"); aligned2.append(seq2[j - 1])
            state = int(tY[i, j]); j -= 1

    return "".join(reversed(aligned1)), "".join(reversed(aligned2))

def call_variants_from_alignment(aligned_proxy, aligned_target, chrom, window_start):
    variants = []
    proxy_pos = window_start
    target_pos = window_start

    i = 0
    n = len(aligned_proxy)
    while i < n:
        pb = aligned_proxy[i]
        tb = aligned_target[i]

        if pb == "-":
            ins_seq = []
            j = i
            while j < n and aligned_proxy[j] == "-":
                ins_seq.append(aligned_target[j])
                j += 1
            variants.append({
                "chrom": chrom,
                "pos": proxy_pos,
                "ref": ".",
                "alt": "".join(ins_seq),
                "type": "INS",
                "length": len(ins_seq),
            })
            target_pos += len(ins_seq)
            i = j
            continue
        elif tb == "-":
            del_seq = []
            j = i
            while j < n and aligned_target[j] == "-":
                del_seq.append(aligned_proxy[j])
                j += 1
            variants.append({
                "chrom": chrom,
                "pos": proxy_pos,
                "ref": "".join(del_seq),
                "alt": ".",
                "type": "DEL",
                "length": len(del_seq),
            })
            proxy_pos += len(del_seq)
            i = j
            continue
        else:
            if pb != tb:
                # Flanking proxy bases, with the variant exactly at the centre, so
                # the impact annotator can read the codon it sits in. Without this
                # the context was empty and every coding SNV fell through to
                # "nonsynonymous", so nothing could ever be called synonymous.
                ungapped = aligned_proxy.replace("-", "")
                idx = proxy_pos - window_start
                left = ungapped[max(0, idx - 10):idx].rjust(10, "N")
                right = ungapped[idx + 1:idx + 11].ljust(10, "N")
                variants.append({
                    "chrom": chrom,
                    "pos": proxy_pos,
                    "ref": pb,
                    "alt": tb,
                    "type": "SNV",
                    "length": 1,
                    "context": left + pb + right,
                })
            proxy_pos += 1
            target_pos += 1
            i += 1

    return variants


def align_genomes(proxy_seqs, target_seqs, window_size=500, n_samples=None, rng=None):
    """Align each shared chromosome in contiguous windows and call the differences.

    Windows tile the chromosome end to end, and each one starts in the target at
    the offset the previous windows' indels have accumulated. Sampling random
    overlapping windows and slicing both genomes at the same offset, as this did,
    called the same difference many times over and invented an indel at every
    position after the first real one, because the two sequences were no longer
    in register.

    ``n_samples`` is accepted for compatibility and ignored: every window is
    aligned, so the variant list no longer depends on how many are drawn.
    """
    all_variants = []
    chrom_lengths = {}

    for chrom in proxy_seqs:
        if chrom not in target_seqs:
            continue
        pseq = proxy_seqs[chrom]
        tseq = target_seqs[chrom]
        chrom_lengths[chrom] = len(pseq)

        offset = 0          # target position - proxy position, from indels so far
        seen = set()
        for start in range(0, len(pseq), window_size):
            # Align a padded window but keep only variants inside its core. A
            # window aligned on its own has nothing beyond its edges to match, so
            # its first and last bases align badly and produce indels that are not
            # there; the padding gives those bases their real context.
            lo = max(0, start - EDGE_PAD)
            hi = min(len(pseq), start + window_size + EDGE_PAD)
            pw = pseq[lo:hi]
            t_lo = max(0, lo + offset)
            tw = tseq[t_lo:t_lo + (hi - lo)]
            if not pw or not tw:
                continue
            ap, at = needleman_wunsch(pw, tw)
            core_end = min(start + window_size, len(pseq))
            for v in call_variants_from_alignment(ap, at, chrom, lo):
                if not (start <= v["pos"] < core_end):
                    continue
                key = (v["chrom"], v["pos"], v["type"], v.get("ref"), v.get("alt"))
                if key in seen:
                    continue
                seen.add(key)
                all_variants.append(v)
                # Keep the running offset from accepted variants only, so the
                # padding is not counted twice.
                if v["type"] == "SMALL_DEL":
                    offset -= int(v.get("length", 0) or 0)
                elif v["type"] == "SMALL_INS":
                    offset += int(v.get("length", 0) or 0)

    return all_variants, chrom_lengths
