"""Write Ne estimates, the SFS, and optional plots."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


def write_outputs(output_dir: Path, estimates: list[dict], sfs: dict | None,
                  no_plot: bool) -> dict[str, str]:
    output_dir.mkdir(parents=True, exist_ok=True)
    out: dict[str, str] = {}

    tsv = output_dir / "ne_estimates.tsv"
    pd.DataFrame(estimates).to_csv(tsv, sep="\t", index=False)
    out["ne_estimates"] = str(tsv)

    summary_json = output_dir / "ne_summary.json"
    summary_json.write_text(json.dumps({"estimates": estimates, "sfs": sfs}, indent=2))
    out["summary"] = str(summary_json)

    if sfs is not None:
        sfs_tsv = output_dir / "sfs.tsv"
        pd.DataFrame({"derived_allele_count": range(1, len(sfs["counts"]) + 1),
                      "n_sites": sfs["counts"]}).to_csv(sfs_tsv, sep="\t", index=False)
        out["sfs"] = str(sfs_tsv)

    if not no_plot and sfs is not None:
        p = _plot_sfs(output_dir, sfs)
        if p:
            out["plot"] = p
    return out


def _plot_sfs(output_dir: Path, sfs: dict) -> str | None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return None
    counts = sfs["counts"]
    fig, ax = plt.subplots(figsize=(6, 3.5))
    ax.bar(np.arange(1, len(counts) + 1), counts, color="#3b6ea5")
    ax.set_xlabel("derived-allele count")
    ax.set_ylabel("segregating sites")
    ax.set_title("Folded site-frequency spectrum")
    fig.tight_layout()
    path = output_dir / "sfs.png"
    fig.savefig(path, dpi=120)
    plt.close(fig)
    return str(path)
