"""Write the ranked priority table, a JSON summary, and a bar plot."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


def write_outputs(output_dir: Path, ranked: list[dict], no_plot: bool) -> dict[str, str]:
    output_dir.mkdir(parents=True, exist_ok=True)
    out: dict[str, str] = {}

    rows = []
    for r in ranked:
        m = r["population"]
        rows.append({
            "population_id": m["population_id"],
            "composite_score": r["composite_score"],
            "tier": r["tier"],
            "urgency_years": r["urgency_years"],
            "effective_population_size": m["effective_population_size"],
            "inbreeding_coefficient": m["inbreeding_coefficient"],
            "adaptive_diversity_score": m["adaptive_diversity_score"],
            "unique_allele_fraction": m["unique_allele_fraction"],
            "threat_status": m["threat_status"],
            "recommended_actions": "; ".join(r["recommended_actions"]),
        })
    tsv = output_dir / "conservation_priority.tsv"
    pd.DataFrame(rows).to_csv(tsv, sep="\t", index=False)
    out["ranking"] = str(tsv)

    summary = output_dir / "conservation_priority.json"
    summary.write_text(json.dumps({"ranked_populations": ranked}, indent=2))
    out["summary"] = str(summary)

    if not no_plot:
        p = _plot(output_dir, ranked)
        if p:
            out["plot"] = p
    return out


def _plot(output_dir: Path, ranked: list[dict]) -> str | None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return None
    labels = [r["population"]["population_id"] for r in ranked]
    scores = [r["composite_score"] for r in ranked]
    colours = {"critical": "#b5423b", "high": "#d98b3a",
               "medium": "#d9c23a", "low": "#5a9a5a"}
    fig, ax = plt.subplots(figsize=(6, 3.6))
    ax.barh(range(len(labels)), scores,
            color=[colours.get(r["tier"], "#888") for r in ranked])
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("composite priority score")
    ax.set_xlim(0, 1)
    ax.set_title("Conservation priority ranking")
    fig.tight_layout()
    path = output_dir / "conservation_priority.png"
    fig.savefig(path, dpi=120)
    plt.close(fig)
    return str(path)
