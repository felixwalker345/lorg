# lorg

A focused de-extinction and ancient-DNA toolkit for proxy-genome engineering.

*lorg* is Scottish Gaelic for "trace" or "track" — following the genomic trail
from ancient DNA to a living proxy, and from there to a viable restored population.

## Organising principle

Every tool must answer: *name the established package it would be cited instead of,
and the de-extinction-specific reason yours exists anyway.* If the second answer is
"none," it is a wrapper — see [PORTFOLIO_TRIAGE.md](PORTFOLIO_TRIAGE.md) for the
full rationale.

The defensible niche is **degraded/ancient DNA + proxy-genome engineering** — the
exact setting where scikit-allel, PLINK, CRISPOR, BEAST, etc. silently assume clean
modern data and a single reference individual.

## What's here

16 implemented tools. Each is a self-contained directory with its own `src/`,
`requirements.txt`, and a `--demo` mode that runs on synthetic data with no
external input:

```bash
cd kinship-coefficient-calculator
python run_calculator.py --demo --output-dir results/
```

The six population-genetics tools added most recently depend only on
`numpy`, `pandas` and (optionally) `matplotlib`; the others list their
dependencies in each directory's `requirements.txt` (`scipy`, `biopython`).

---

## Core (novel) — 9 tools

Problems no existing package addresses. The contribution is the *problem definition
and decision output*, even where the internal math is standard.

| Tool | Why it exists |
|------|---------------|
| [`proxy-species-edit-burden-calculator`](proxy-species-edit-burden-calculator/) | **Flagship.** "Edits required to move a proxy genome toward a reconstructed target." The metric itself is the contribution. |
| [`large-insert-tolerance-predictor`](large-insert-tolerance-predictor/) | Position-effect risk for multi-gene cassettes — nobody ships this. |
| [`erv-risk-mapper`](erv-risk-mapper/) | Biosafety framing for engineering campaigns with ERV-activation risk. |
| [`regulatory-element-conservation-scorer`](regulatory-element-conservation-scorer/) | Non-coding component of edit burden; de-extinction-specific decision layer. |
| [`genetic-rescue-viability-estimator`](genetic-rescue-viability-estimator/) | Intervention-outcome model for managed genetic rescue. |
| [`genetic-rescue-candidate-selector`](genetic-rescue-candidate-selector/) | Donor ranking balancing heterozygosity gain against outbreeding risk. |
| [`conservation-priority-ranker`](conservation-priority-ranker/) | Multi-population composite urgency score. |
| [`inbreeding-risk-forecaster`](inbreeding-risk-forecaster/) | Forward projection of the inbreeding trajectory, not just a current measurement. |
| [`phylogenetic-distance-estimator`](phylogenetic-distance-estimator/) | Framed as proxy/donor ranking; owns the decision layer over standard distances. |

---

## aDNA / proxy-aware — 7 tools

Each wraps or re-implements a standard method and contributes **one novel
layer**: a damage-aware null, a single-proxy-individual mode, ancient-tip
handling, or an interpretation/threshold layer. The baseline each differs from
is stated in that tool's `README.md → Approach`.

| Tool | Baseline | Novel layer |
|------|----------|-------------|
| [`ancient-dna-damage-classifier`](ancient-dna-damage-classifier/) | mapDamage2 / PMDtools | Bayesian per-read damage classifier and de-extinction authentication output. |
| [`roh-interpreter`](roh-interpreter/) | PLINK / bcftools ROH | Interpretation layer on ROH calls; aDNA-aware (low-coverage, pseudo-haploid). |
| [`positive-selection-signal-detector`](positive-selection-signal-detector/) | selscan / iHS | Reframed as "traits the proxy must recapitulate," with a damage-aware null. |
| [`introgression-detector`](introgression-detector/) | Dsuite / ADMIXTOOLS | *Ancient* introgression: block-jackknife D with a degraded-data null, and the introgressed windows. |
| [`effective-population-size-estimator`](effective-population-size-estimator/) | NeEstimator / PSMC | The temporal/aDNA Ne angle; theta-based and LD-based estimates feeding the rescue and inbreeding tools. |
| [`kinship-coefficient-calculator`](kinship-coefficient-calculator/) | KING / READ / lcMLkin | aDNA kinship from low-coverage, missing-call data (KING-robust, GRM, moment IBD). |
| [`synteny-block-visualiser`](synteny-block-visualiser/) | MCScanX / JCVI | Consolidated proxy-vs-target synteny tool. |

---

## Shared infrastructure — 3 items

| Item | Role |
|------|------|
| [`proxy-edit-designer/`](proxy-edit-designer/) | Consolidated CRISPR replacement for 20 deleted tools. `src/salvaged/` holds production kernels (CFD scorer, off-target finder, base-editor analyser, HDR builder). |
| [`deextinct_core/`](deextinct_core/) | Shared data model (`ProxyGenome`, `TargetReconstruction`, `DamageProfile`) with JSON round-trips for provenance. |
| [`validation/`](validation/) | Simulation-based test harness. The msprime/SLiM accuracy benchmarks are future work and are marked as such. |

---

## Tests

Every tool built in the latest round has an end-to-end demo test that asserts a
scientific invariant (duplicate kinship ≈ 0.5, a planted Ne or D recovered, an
inbred population flagged, the right conservation/rescue ranking):

```bash
# from a tool directory
python -m pytest tests/ -q
```

---

## What was removed (and why)

See [PORTFOLIO_TRIAGE.md](PORTFOLIO_TRIAGE.md) for the full account. In brief:

- **Round 1:** ~70 wrapper tools deleted across six categories (generic popgen,
  clinical/human-variant, generic assembly/annotation, generic comparative
  genomics, synthetic biology, and a 20-tool CRISPR near-duplicate cluster).
- **Round 2:** of the 31-tool target spec, the 6 easiest were implemented and
  the 12 remaining stubs — those needing BAM/pysam ingest, phylogenetics, or an
  MCMC clock to be done faithfully — were cut. They remain in git history
  (branch `triage-refactor`) for a later round.

## Directory count

| Category | Count |
|----------|-------|
| Core (novel) tools | 9 |
| aDNA/proxy-aware tools | 7 |
| Shared infrastructure | 3 |
| **Total implemented tools** | **16** |
