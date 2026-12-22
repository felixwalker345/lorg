"""Write inbreeding statistics, the forecast, and the trajectory plot."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


def write_outputs(output_dir: Path, stats: dict, individuals: list[dict],
                  forecast: dict,
                  trajectory: list[dict], no_plot: bool) -> dict[str, str]:
    output_dir.mkdir(parents=True, exist_ok=True)
    out: dict[str, str] = {}

    summary_json = output_dir / "inbreeding_forecast.json"
    summary_json.write_text(json.dumps(
        {"stats": stats, "forecast": forecast, "trajectory": trajectory}, indent=2))
    out["forecast"] = str(summary_json)

    ind_tsv = output_dir / "inbreeding_stats.tsv"
    pd.DataFrame(individuals).to_csv(ind_tsv, sep="\t", index=False)
    out["individuals"] = str(ind_tsv)

    traj_tsv = output_dir / "f_trajectory.tsv"
    pd.DataFrame(trajectory).to_csv(traj_tsv, sep="\t", index=False)
    out["trajectory"] = str(traj_tsv)

    if not no_plot:
        p = _plot(output_dir, trajectory, forecast)
        if p:
            out["plot"] = p
    return out


def _plot(output_dir: Path, trajectory: list[dict], forecast: dict) -> str | None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return None
    gens = [t["generation"] for t in trajectory]
    fs = [t["projected_f"] for t in trajectory]
    fig, ax = plt.subplots(figsize=(6, 3.8))
    ax.plot(gens, fs, color="#b5423b", lw=2, label="projected F")
    ax.axhline(0.25, ls="--", color="#777", lw=1, label="critical F = 0.25")
    ax.axhline(0.125, ls=":", color="#aaa", lw=1, label="high F = 0.125")
    gtc = forecast.get("generations_to_critical")
    if gtc is not None:
        ax.axvline(gtc, ls="-.", color="#333", lw=1)
    ax.set_xlabel("generations ahead")
    ax.set_ylabel("inbreeding coefficient F")
    ax.set_title(f"Inbreeding trajectory — risk: {forecast['risk_level']}")
    ax.legend(fontsize=7)
    fig.tight_layout()
    path = output_dir / "inbreeding_trajectory.png"
    fig.savefig(path, dpi=120)
    plt.close(fig)
    return str(path)
