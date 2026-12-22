"""Sliding window ROH detection from per-individual genotype arrays."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from src.vcf_parser import GenotypeData


@dataclass
class ROHSegment:
    """A single Run of Homozygosity segment."""
    individual_id: str
    chrom: str
    start_pos: int
    end_pos: int
    n_snps: int
    length_bp: int
    length_class: str   # "short" | "medium" | "long"
    mean_homozygosity: float


# Length class boundaries (base pairs)
# short  : <  100 kb   — ancient signal (hundreds of generations ago)
# medium : 100 kb – 1 Mb — moderate inbreeding (tens of generations)
# long   : >  1 Mb     — recent inbreeding (last few generations)
SHORT_MAX_BP = 100_000       # upper boundary for "short"
MEDIUM_MAX_BP = 1_000_000    # upper boundary for "medium"


def detect_roh(
    gdata: GenotypeData,
    window_size: int = 50,
    step: int = 1,
    homo_threshold: float = 0.95,
    min_snps: int = 10,
    max_gap_bp: int = 1_000_000,
    bridge_bp: int = 500_000,
    min_length_bp: int = 500_000,
) -> list[ROHSegment]:
    """Detect ROH segments using a sliding window approach.

    A segment never spans more than *max_gap_bp* without a genotyped site: a
    centromere is not a run of homozygosity. Segments at least *min_length_bp*
    long and within *bridge_bp* of each other are joined, because scattered
    genotyping errors otherwise cut one true run into several. Segments shorter
    than *min_length_bp* are dropped; on a genotyping panel the short ones are
    mostly shared ancient background rather than parental relatedness.

    Length classes assigned to each segment:
      ``"short"``  — < 100 kb  (ancient bottleneck signal)
      ``"medium"`` — 100 kb - 1 Mb  (moderate / historical inbreeding)
      ``"long"``   — > 1 Mb  (recent inbreeding, last few generations)
    """
    positions = np.array(gdata.positions, dtype=np.int64)
    homo = np.array(gdata.is_homozygous, dtype=np.float64)
    n = len(positions)
    if n < window_size:
        return []

    segments: list[ROHSegment] = []
    cuts = np.flatnonzero(np.diff(positions) > max_gap_bp) + 1
    for lo, hi in zip([0, *cuts], [*cuts, n]):
        if hi - lo < window_size:
            continue
        in_roh = np.zeros(hi - lo, dtype=bool)
        for start in range(0, hi - lo - window_size + 1, step):
            if homo[lo + start:lo + start + window_size].mean() >= homo_threshold:
                in_roh[start:start + window_size] = True
        pieces: list[list[int]] = []
        edges = np.flatnonzero(np.diff(np.concatenate(([0], in_roh.astype(int), [0])))) + lo
        for first, stop in zip(edges[::2], edges[1::2]):
            if stop - first < min_snps or positions[stop - 1] - positions[first] < min_length_bp:
                continue
            if pieces and positions[first] - positions[pieces[-1][1] - 1] <= bridge_bp:
                pieces[-1][1] = int(stop)
            else:
                pieces.append([int(first), int(stop)])
        for first, stop in pieces:
            length_bp = int(positions[stop - 1] - positions[first])
            if length_bp < min_length_bp:
                continue
            segments.append(ROHSegment(
                individual_id=gdata.individual_id,
                chrom=gdata.chrom,
                start_pos=int(positions[first]),
                end_pos=int(positions[stop - 1]),
                n_snps=stop - first,
                length_bp=length_bp,
                length_class=_length_class(length_bp),
                mean_homozygosity=round(float(homo[first:stop].mean()), 4),
            ))
    return segments


def _length_class(length_bp: int) -> str:
    """Classify an ROH by physical length into short / medium / long."""
    if length_bp >= MEDIUM_MAX_BP:
        return "long"
    if length_bp >= SHORT_MAX_BP:
        return "medium"
    return "short"
