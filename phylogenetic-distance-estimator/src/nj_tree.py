"""Neighbor-joining tree construction using Biopython DistanceTreeConstructor."""

from __future__ import annotations

import logging
import numpy as np

logger = logging.getLogger(__name__)


def build_nj_tree(names: list[str], matrix: np.ndarray) -> str:
    """Build a Neighbor-Joining tree and return Newick string.

    Uses Biopython's DistanceTreeConstructor with the NJ algorithm.
    Falls back to a simple star topology Newick if Biopython NJ fails.
    """
    try:
        from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
        lower_tri: list[list[float]] = []
        for i in range(len(names)):
            row: list[float] = []
            for j in range(i + 1):
                row.append(float(matrix[i, j]))
            lower_tri.append(row)
        dm = DistanceMatrix(names, lower_tri)
        constructor = DistanceTreeConstructor()
        tree = constructor.nj(dm)
        from io import StringIO
        from Bio import Phylo
        sio = StringIO()
        Phylo.write(tree, sio, "newick")
        return sio.getvalue().strip()
    except ImportError:
        logger.warning("biopython is not installed, so the tree below is a star topology, "
                       "not a neighbour-joining tree. Install biopython for a real tree.")
        return _star_newick(names, matrix)
    except Exception as exc:
        logger.warning("Neighbour joining failed (%s); falling back to a star topology.", exc)
        return _star_newick(names, matrix)


def _star_newick(names: list[str], matrix: np.ndarray) -> str:
    """Fallback: produce a star-topology Newick from mean distances.

    Pairs that could not be measured are NaN, so the mean ignores them; a taxon
    with no measurable distance at all gets a zero-length branch.
    """
    n = len(names)
    if n == 0:
        return "();"
    parts = []
    for i, name in enumerate(names):
        others = [matrix[i, j] for j in range(n) if j != i and np.isfinite(matrix[i, j])]
        half = (float(np.mean(others)) / 2.0) if others else 0.0
        parts.append(f"{name}:{half:.6f}")
    return "(" + ",".join(parts) + ");"
