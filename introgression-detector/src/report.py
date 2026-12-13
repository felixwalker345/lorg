"""Write the genome-wide result, introgressed segments, and the window plot."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


def write_outputs(output_dir: Path, genome_wide: dict, segments: list[dict],
                  windows: list[dict], no_plot: bool) -> dict[str, str]:
    output_dir.mkdir(parents=True, exist_ok=True)
    out: dict[str, str] = {}

    gj = output_dir / "introgression_result.json"
    gj.write_text(json.dumps({"genome_wide": genome_wide, "segments": segments},
                             indent=2))
    out["result"] = str(gj)

    seg_tsv = output_dir / "introgressed_segments.tsv"
    pd.DataFrame(segments or [{"chrom": None, "start": None, "end": None,
                               "recipient_population": None, "donor_population": None,
                               "length_kb": None, "mean_d": None, "confidence": None}]
                 ).to_csv(seg_tsv, sep="\t", index=False)
    out["segments"] = str(seg_tsv)

    if windows:
        win_tsv = output_dir / "windowed_d.tsv"
        pd.DataFrame(windows).to_csv(win_tsv, sep="\t", index=False)
        out["windows"] = str(win_tsv)

    if not no_plot and windows:
        p = _plot(output_dir, windows, genome_wide)
        if p:
            out["plot"] = p
    return out


def _plot(output_dir: Path, windows: list[dict], genome_wide: dict) -> str | None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return None
    mids = [(w["start"] + w["end"]) / 2 / 1e6 for w in windows]
    ds = [w["d"] for w in windows]
    fig, ax = plt.subplots(figsize=(7, 3.5))
    ax.bar(mids, ds, width=(mids[1] - mids[0]) * 0.9 if len(mids) > 1 else 0.05,
           color=["#b5423b" if d > 0.2 else "#8aa0b5" for d in ds])
    ax.axhline(0, color="#444", lw=0.8)
    gw = genome_wide.get("d_statistic")
    if gw is not None:
        ax.axhline(gw, ls="--", color="#333", lw=1, label=f"genome-wide D = {gw:.3f}")
        ax.legend(fontsize=7)
    ax.set_xlabel("position (Mb)")
    ax.set_ylabel("windowed D")
    ax.set_title("ABBA-BABA along the chromosome")
    fig.tight_layout()
    path = output_dir / "windowed_d.png"
    fig.savefig(path, dpi=120)
    plt.close(fig)
    return str(path)
