"""Write the ranked donor table, a JSON summary, and a trade-off plot."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


def write_outputs(output_dir: Path, recipient_id: str, candidates: list[dict],
                  no_plot: bool) -> dict[str, str]:
    output_dir.mkdir(parents=True, exist_ok=True)
    out: dict[str, str] = {}

    rows = []
    for c in candidates:
        d = c["donor"]
        rows.append({
            "donor": d["population_id"],
            "rescue_score": c["rescue_score"],
            "heterozygosity_gain": c["expected_heterozygosity_gain"],
            "inbreeding_depression_relief": c["inbreeding_depression_relief"],
            "outbreeding_depression_risk": c["outbreeding_depression_risk"],
            "compatibility_risk": c["compatibility_risk"],
            "kinship_to_recipient": d["kinship_to_recipient"],
            "donor_heterozygosity": d["mean_heterozygosity"],
            "ecotype_match": d["ecotype_match"],
            "distance_km": d["geographic_distance_km"],
            "recommendation": c["recommendation"],
        })
    tsv = output_dir / "rescue_candidates.tsv"
    pd.DataFrame(rows).to_csv(tsv, sep="\t", index=False)
    out["candidates"] = str(tsv)

    summary = output_dir / "rescue_candidates.json"
    summary.write_text(json.dumps(
        {"recipient_population_id": recipient_id, "candidates": candidates}, indent=2))
    out["summary"] = str(summary)

    if not no_plot:
        p = _plot(output_dir, recipient_id, candidates)
        if p:
            out["plot"] = p
    return out


def _plot(output_dir: Path, recipient_id: str, candidates: list[dict]) -> str | None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return None
    colours = {"low": "#5a9a5a", "moderate": "#d9c23a", "high": "#b5423b"}
    fig, ax = plt.subplots(figsize=(6, 4))
    for c in candidates:
        ax.scatter(c["expected_heterozygosity_gain"], c["outbreeding_depression_risk"],
                   s=120, color=colours.get(c["compatibility_risk"], "#888"),
                   edgecolor="black", zorder=3)
        ax.annotate(c["donor"]["population_id"],
                    (c["expected_heterozygosity_gain"], c["outbreeding_depression_risk"]),
                    fontsize=7, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel("expected heterozygosity gain")
    ax.set_ylabel("outbreeding-depression risk")
    ax.set_title(f"Rescue donors for {recipient_id}")
    fig.tight_layout()
    path = output_dir / "rescue_tradeoff.png"
    fig.savefig(path, dpi=120)
    plt.close(fig)
    return str(path)
