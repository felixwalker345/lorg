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

    sum_tsv = output_dir / "introgression_summary.tsv"
    flat = {k: v for k, v in genome_wide.items() if k not in ("population_config", "damage")}
    damage = {f"damage_{k}": v for k, v in genome_wide["damage"].items()}
    pd.DataFrame([{**flat, **genome_wide["population_config"], **damage}]).to_csv(
        sum_tsv, sep="\t", index=False)
    out["genome_wide"] = str(sum_tsv)

    seg_tsv = output_dir / "introgressed_segments.tsv"
    pd.DataFrame(segments, columns=[
        "chrom", "start", "end", "recipient_population", "donor_population",
        "length_kb", "mean_d", "p_adjusted"]).to_csv(seg_tsv, sep="\t", index=False)
    out["segments"] = str(seg_tsv)

    if windows:
        win_tsv = output_dir / "introgression_windows.tsv"
        pd.DataFrame(windows).to_csv(win_tsv, sep="\t", index=False)
        out["windows"] = str(win_tsv)

    if not no_plot and windows:
        p = _plot(output_dir, windows, segments, genome_wide)
        if p:
            out["plot"] = p
    return out


def _plot(output_dir: Path, windows: list[dict], segments: list[dict],
          genome_wide: dict) -> str | None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return None
    def flagged(w):
        return any(s["chrom"] == w["chrom"] and s["start"] <= w["start"] < s["end"]
                   for s in segments)
    ds = [w["d"] for w in windows]
    fig, ax = plt.subplots(figsize=(7, 3.5))
    ax.bar(range(len(ds)), ds, width=0.9,
           color=["#b5423b" if flagged(w) else "#8aa0b5" for w in windows])
    for i in range(1, len(windows)):
        if windows[i]["chrom"] != windows[i - 1]["chrom"]:
            ax.axvline(i - 0.5, color="#bbb", lw=0.8)
    ax.axhline(0, color="#444", lw=0.8)
    gw = genome_wide.get("d_statistic")
    if gw is not None:
        ax.axhline(gw, ls="--", color="#333", lw=1, label=f"genome-wide D = {gw:.3f}")
        ax.legend(fontsize=7)
    ax.set_xlabel("window, in genome order (red: introgressed segment)")
    ax.set_ylabel("windowed D")
    ax.set_title("Windowed Patterson's D")
    fig.tight_layout()
    path = output_dir / "windowed_d.png"
    fig.savefig(path, dpi=120)
    plt.close(fig)
    return str(path)
