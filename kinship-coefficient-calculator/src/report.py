"""Write kinship outputs: a pair table, the full matrix, and a JSON summary."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

PAIR_COLUMNS = ["sample_a", "sample_b", "kinship_coefficient", "ibd0", "ibd1",
                "ibd2", "relationship_class", "method"]


def write_outputs(output_dir: Path, related: list[dict], n_pairs: int,
                  n_unestimated: int, matrix: np.ndarray,
                  names: list[str], method: str, min_kinship: float,
                  no_plot: bool) -> dict[str, str]:
    output_dir.mkdir(parents=True, exist_ok=True)
    out: dict[str, str] = {}

    pair_tsv = output_dir / "kinship_pairs.tsv"
    pd.DataFrame(related, columns=PAIR_COLUMNS).to_csv(pair_tsv, sep="\t", index=False)
    out["kinship_pairs"] = str(pair_tsv)

    mat_tsv = output_dir / "kinship_matrix.tsv"
    pd.DataFrame(matrix, index=names, columns=names).to_csv(mat_tsv, sep="\t")
    out["kinship_matrix"] = str(mat_tsv)

    summary = {
        "method": method,
        "n_samples": len(names),
        "n_pairs": n_pairs,
        "n_pairs_not_estimated": n_unestimated,
        "min_kinship_reported": min_kinship,
        "related_pairs": related,
    }
    summary_json = output_dir / "kinship_summary.json"
    summary_json.write_text(json.dumps(summary, indent=2))
    out["summary"] = str(summary_json)

    if not no_plot:
        plot_path = _plot(output_dir, matrix, names, method)
        if plot_path:
            out["plot"] = plot_path
    return out


def _plot(output_dir: Path, matrix: np.ndarray, names: list[str],
          method: str) -> str | None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return None
    fig, ax = plt.subplots(figsize=(1.2 + 0.6 * len(names), 1.2 + 0.6 * len(names)))
    im = ax.imshow(matrix, cmap="viridis", vmin=0, vmax=0.5)
    ax.set_xticks(range(len(names)))
    ax.set_yticks(range(len(names)))
    ax.set_xticklabels(names, rotation=45, ha="right", fontsize=7)
    ax.set_yticklabels(names, fontsize=7)
    for i in range(len(names)):
        for j in range(len(names)):
            v = matrix[i, j]
            if not np.isnan(v):
                ax.text(j, i, f"{v:.2f}", ha="center", va="center",
                        color="white" if v < 0.3 else "black", fontsize=6)
    ax.set_title(f"Kinship ({method})")
    fig.colorbar(im, ax=ax, shrink=0.8, label="kinship")
    fig.tight_layout()
    path = output_dir / "kinship_heatmap.png"
    fig.savefig(path, dpi=120)
    plt.close(fig)
    return str(path)
