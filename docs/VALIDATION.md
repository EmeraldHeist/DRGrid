# Validation: how DRGrid itself was tested

DRGrid was built and checked on one real dataset (see [the worked example](../examples/villeneuve_pfas/README.md)) and on synthetic data. What was tested, and what was not:

## 1. Unit tests on synthetic data (`Rscript tests/testthat.R`)
A small synthetic experiment (3 groups, 3 plates, 7 doses, shared controls, one planted responder) is used to check that: configuration and inputs load; the missingness audit finds an empty design cell; the count audit flags a doubled matrix against reference totals and raw reads; the design audit flags a solvent confounded with one control block; lanes build; the planted responder passes its shuffle null and flat groups do not; shuffle counts are identical between the fast and exact engines; adaptive shuffling stops when it should; the step check and stability code run.

## 2. Fast engine equals the exact engine
The fast permutation engine (matrix algebra with limma's own variance moderation) was compared with the exact limma refit for every shuffle on the real dataset: **identical per-shuffle hit counts in all comparisons made** (70 of 70 whole-grid null sets, covering 22,000 saved shuffles). The exact engine remains available (`nulls.engine: limma`) and is the reference. Run your own comparison on a few of your groups before relying on the fast engine for a new dataset.

## 3. Reproducible on a second machine
The whole pipeline was run on two computers with different R and package versions (R 4.4.2 with GSVA 2.0.7, and R 4.5.2 with GSVA 2.0.5) from byte-identical input files (checked by SHA-256). All 23 output tables agreed; shuffle counts, p-values and statuses were identical, and only timings differed. Each run stores its seeds, package versions and input checksums so that any run can be repeated.

## 3b. Same inputs, same result
Shuffle *k* always uses seed `seed_base + k`, so a run stopped early by adaptive shuffling is an exact prefix of the full run, and results do not depend on the number of cores.

## 4. Calibration of the status rule by simulation
The optional `extras.simulation` module simulates experiments with the dataset's own gene means and dispersions (negative binomial counts), the same plate and dose layout, no step, and a gradient planted in ten gene sets. On the example dataset's design: with **no effect planted, the rule called "pass" in 5 of 100 simulated groups** (95% interval 2% to 11%), about the nominal rate; power was 10 to 15% at planted effects of 0.02 and 0.04 (log fold change per tenfold dose step), 60% at 0.06 and 100% at 0.10. These numbers belong to that design (21 to 24 libraries per group, 7 doses, 3 plates). Run the simulation on yours.

## 5. The synthetic demo recovers what was planted
The demo in `examples/demo_synthetic/` plants a strong response, a weak response, a control-only step, and three null compounds, and also plants design problems (a missing library, a solvent confounded with two compounds, controls in one well row). The report passes the first two in every lane, fails the rest, shows the step compound's hits disappear in the treated-only model, and raises the planted flags.

## What was not tested
- Only one real dataset (a single organism, one design with three plates and shared controls). Behaviour on very different designs (no plates, many more libraries, single-cell data) is untested.
- The default cut points (95th percentile, p ≤ 0.05 and 0.10), the adaptive-shuffling settings and the near-cut guard are starting values, not validated standards.
- The shuffle null keeps the plate structure but not the dependence between groups that share controls.
- Lanes are a chosen list, not all reasonable processing choices.
