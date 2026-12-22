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

16 tools. Each is a self-contained directory with its own `src/`,
`requirements.txt`, and a `--demo` mode that runs on synthetic data with no
external input. **No tool here does everything its README plans.** Each one's
"Status" section says what is built, what was wrong and is now fixed, and what is
still missing — read it before trusting a number:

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
handling, or an interpretation/threshold layer. For the Ne and kinship
tools that layer is planned, not built. The baseline each differs from
is stated in that tool's `README.md → Approach`.

| Tool | Baseline | Novel layer |
|------|----------|-------------|
| [`ancient-dna-damage-classifier`](ancient-dna-damage-classifier/) | mapDamage2 / PMDtools | Bayesian per-read damage classifier and de-extinction authentication output. |
| [`roh-interpreter`](roh-interpreter/) | PLINK / bcftools ROH | Interpretation layer on ROH calls; aDNA-aware (low-coverage, pseudo-haploid). |
| [`positive-selection-signal-detector`](positive-selection-signal-detector/) | selscan / iHS | Reframed as "traits the proxy must recapitulate," with a damage-aware null. |
| [`introgression-detector`](introgression-detector/) | Dsuite / ADMIXTOOLS | Block-jackknife D corrected for C→T damage in ancient samples, admixture fraction and introgressed segments. |
| [`effective-population-size-estimator`](effective-population-size-estimator/) | NeEstimator / PSMC | Theta-based and LD-based Ne from contemporary samples. The temporal/aDNA layer is **not built**. |
| [`kinship-coefficient-calculator`](kinship-coefficient-calculator/) | KING / READ / lcMLkin | KING-robust, GRM and moment-IBD kinship from diploid calls. Pseudo-haploid support is **not built**. |
| [`synteny-block-visualiser`](synteny-block-visualiser/) | MCScanX / JCVI | Consolidated proxy-vs-target synteny tool. |

---

## Shared infrastructure — 3 items

| Item | Role |
|------|------|
| [`proxy-edit-designer/`](proxy-edit-designer/) | Consolidated CRISPR replacement for 20 deleted tools. `src/salvaged/` holds kernels from the deleted tools (CFD scorer, off-target finder, base-editor analyser, edit applicator). The multiplex planner and ancient-target scorer are stubs. |
| [`deextinct_core/`](deextinct_core/) | Shared data model (`ProxyGenome`, `TargetReconstruction`, `DamageProfile`) with JSON round-trips for provenance. |
| [`validation/`](validation/) | `aadr_introgression.py` checks the introgression detector on published genomes. The simulation harness (damage simulator, fixtures, benchmarks) is still all stubs. |

---

## Tests

Fifteen of the sixteen tools have tests — 101 in all — and every test asserts a
scientific invariant rather than that the code ran:

```bash
# from a tool directory
python -m pytest tests/ -q
```

| Tools | Tests | What they check |
|-------|-------|-----------------|
| The six population-genetics tools | 49 | planted values recovered from simulated data; VCF input, including mismatched files |
| `roh-interpreter` | 7 | runs do not cross centromeres; Ne follows from F |
| `positive-selection-signal-detector` | 5 | the neutral false-positive rate; power at known ω |
| The seven tools audited and fixed in this branch | 40 | each fault below, pinned so it cannot return |

`introgression-detector` is checked on published genomes
(`python validation/aadr_introgression.py CACHE_DIR`), and the kinship, ROH,
Ne and diversity estimators on the Allen Ancient DNA Resource and 1000 Genomes
(`python validation/published_genomes.py CACHE_DIR`). Everything else is tested
on simulated data only.

### What has not been audited

`ancient-dna-damage-classifier` is the one tool with no tests, and neither it nor
`proxy-edit-designer` nor `deextinct_core` has been checked against anything. Do
not assume their numbers are right. The damage classifier matters most here,
because `introgression-detector` can take damage rates from its report.

### What auditing the ten older tools found

Seven of the ten tools that predate this branch were producing wrong numbers
silently. Each tool's README now has a "Status" section listing its faults; the
worst were:

- a variant count that tracked the sampling parameter instead of the divergence
  (724 variants reported for three real differences);
- a "95% confidence interval" of zero width, because the simulation had no
  randomness in it;
- an FROH that was the inbreeding coefficient plus Gaussian noise;
- loci absent from the reference genome ranking as the *best* insertion sites;
- insertion ages drawn at random, changing between identical runs;
- two sequences with no overlapping sites reported as identical.

All of the above are fixed and pinned by tests. What could not be fixed without
building a method that is not there — no sequence alignment, uncalibrated motif
scores, k-mer ERV signatures that fire on random sequence — is now stated plainly
in each README instead of being implied to work.

## What was removed (and why)

See [PORTFOLIO_TRIAGE.md](PORTFOLIO_TRIAGE.md) for the full account. In brief:

- **Round 1:** ~70 wrapper tools deleted across six categories (generic popgen,
  clinical/human-variant, generic assembly/annotation, generic comparative
  genomics, synthetic biology, and a 20-tool CRISPR near-duplicate cluster).
- **Round 2:** of the 31-tool target spec, the 6 easiest were implemented and
  the 12 remaining stubs were cut, most of them because they need BAM input,
  phylogenetics or a molecular clock. They remain in git history
  (branch `triage-refactor`) for a later round.

## Directory count

| Category | Count |
|----------|-------|
| Core (novel) tools | 9 |
| aDNA/proxy-aware tools | 7 |
| Shared infrastructure | 3 |
| **Total tools** | **16** |
