"""Post-mortem damage correction for the D-statistic.

Deamination turns a true C into an observed T (G into A on the other strand), so
in a sample whose calls carry damage at rate e, the frequency of the damaged
allele T reads as p + (1 - p) e. Inverting that per sample gives an unbiased
frequency. ABBA - BABA = (p2 - p1)(p3 - pO) is linear in each population's
frequency, so it stays unbiased when the corrected values are plugged in.

That holds only if the sites left out of the VCF would have contributed zero. A
C site where nobody shows a T is absent from a variants-only VCF. Its corrected
frequency is slightly negative in damaged samples and exactly zero in clean ones,
so its product vanishes unless damage is present on both sides, in P1 or P2 and
in P3 or the outgroup. In that case only transversions are usable, unless the
site list was fixed without reference to these samples.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

MAX_RATE = 0.5
_TRANSITIONS = {("C", "T"), ("T", "C"), ("G", "A"), ("A", "G")}


def is_transition(refs, alts) -> np.ndarray:
    return np.array([(r, a) in _TRANSITIONS for r, a in zip(refs, alts)], dtype=bool)


def correct_dosages(dosages: np.ndarray, refs, alts, rates: np.ndarray) -> np.ndarray:
    """Damage-corrected alt dosage, (samples, sites) float with nan for missing.

    ``rates`` holds one C->T probability per sample. Corrected values may fall
    outside 0-2: clipping them would bring the bias back.
    """
    g = dosages.astype(float)
    g[g < 0] = np.nan
    ts = is_transition(refs, alts)
    alt_damaged = ts & np.isin(alts, ["T", "A"])     # C>T, G>A: damage adds alt
    ref_damaged = ts & ~alt_damaged                  # T>C, A>G: damage removes alt
    e = np.asarray(rates, dtype=float)[:, None]
    g[:, alt_damaged] = (g[:, alt_damaged] - 2 * e) / (1 - e)
    g[:, ref_damaged] = g[:, ref_damaged] / (1 - e)
    return g


def dropout_weights(refs, alts, rates: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Weights (samples, sites) for ref and alt calls at transversions.

    At a C/A site a damaged C reads as T, a third allele that callers discard, so
    C is under-counted by (1 - e). Weighting surviving C and G calls by
    1 / (1 - e) restores the balance. Weights are 1 at transitions.
    """
    tv = ~is_transition(refs, alts)
    boost = 1 / (1 - np.asarray(rates, dtype=float)[:, None])
    return tuple(np.where(tv & np.isin(x, ["C", "G"]), boost, 1.0) for x in (refs, alts))


def rate_from_profile(profile: dict) -> float:
    """Chance that a random read base over a C reads as T.

    Accepts a ``deextinct_core.DamageProfile`` as a dict, or the
    ``summary_report.json`` of ``ancient-dna-damage-classifier``. Damage summed
    over the read positions is divided by the mean fragment length. The 5' C->T
    and 3' G->A rates are averaged because reads from either strand cover a site;
    this describes double-stranded libraries.
    """
    if "damage_model" in profile:
        length = float(profile["fragment_length"]["mean"])

        def total(end: dict) -> float:     # sum of amplitude * (1 - rate)^x
            amplitude, decay = float(end["amplitude"]), float(end["rate"])
            if decay <= 0:
                return amplitude * length
            return amplitude * (1 - (1 - decay) ** length) / decay
        ct = total(profile["damage_model"]["five_prime"])
        ga = total(profile["damage_model"]["three_prime"])
    elif "ct_rate_5prime" in profile:
        length = float(profile.get("mean_fragment_length") or 0)
        ct, ga = sum(profile["ct_rate_5prime"]), sum(profile.get("ga_rate_3prime", []))
    else:
        raise ValueError("not a DamageProfile or a damage-classifier report")
    if length <= 0:
        raise ValueError("the damage profile has no mean fragment length")
    return (ct + ga) / (2 * length)


def read_damage_table(path: Path) -> dict[str, float]:
    """Per-sample damage rates from a TSV: ``sample`` and ``damage_rate`` or ``profile``.

    ``profile`` is a JSON path, relative to the table.
    """
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows or "sample" not in rows[0]:
        raise ValueError(f"{path}: need a tab-separated header with a 'sample' column")
    rates = {}
    for r in rows:
        if r.get("damage_rate"):
            rate = float(r["damage_rate"])
        elif r.get("profile"):
            rate = rate_from_profile(json.loads((Path(path).parent / r["profile"]).read_text()))
        else:
            raise ValueError(f"{path}: {r['sample']} has neither damage_rate nor profile")
        if not 0 <= rate < MAX_RATE:
            raise ValueError(f"{path}: damage rate {rate} for {r['sample']} is not in 0-{MAX_RATE}")
        rates[r["sample"]] = rate
    return rates
