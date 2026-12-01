# Effects and confounders

Types of effect that can look like, or hide, a treatment response in dose-response transcriptomics data, where each shows up in the report, and how to guard against it.

## Batch or plate effect

**What it is.** Samples processed on the same plate (or day, or kit lot) look alike for reasons unrelated to the treatment.

**Where it shows.** PCA and variance partition; leave-one-plate-out; design coverage.

**How to guard.** Keep plate as a fixed effect in every model; shuffle doses within plate; check that results survive dropping a plate.

## Sequencing lane or run

**What it is.** Libraries pooled and sequenced together share technical variation. When two chemicals share a plate pair and a lane, lane and block are the same thing.

**Where it shows.** Step heatmaps (block squares); variance partition.

**How to guard.** Compare within a lane (the treated-only gradient does this); do not compare steps across lanes.

## Carrier (vehicle) effect

**What it is.** The solvent itself changes expression. If a carrier is used by only one block, it cannot be separated from the chemical.

**Where it shows.** Design audit (carrier table); heatmap annotation; variance partition.

**How to guard.** Match each chemical to controls in the same carrier; flag carrier-confounded groups; do not call them clean non-responders.

## Control position (well) effect

**What it is.** If every control sits in one well row (for example an edge row) and treated libraries elsewhere, the control-versus-treated difference mixes the chemical with position and edge effects.

**Where it shows.** Design audit (control position flag); step check and heatmaps (a common step across blocks).

**How to guard.** Lean on the treated-only gradient; report the step descriptively.

## Shared controls (non-independence)

**What it is.** Groups that use the same control libraries have correlated errors, so their results are not independent.

**Where it shows.** Step check; heatmaps; any group-versus-group comparison.

**How to guard.** Report shared-control pairs separately; never count two partner groups as two independent confirmations.

## Library depth and composition

**What it is.** Very deep or shallow libraries, or libraries dominated by a few genes, shift normalisation and variance estimates.

**Where it shows.** Count audit (depth by group; size-factor spread); zero fraction.

**How to guard.** Check size factors; examine outlier libraries; test a lane without them.

## Counting and annotation choices

**What it is.** Counting reads versus read pairs, multi-mapping handling and the annotation file change totals and which genes pass a count filter.

**Where it shows.** Count audit (assigned versus raw; scale versus reference); lanes with rescaled counts.

**How to guard.** Record the counting command; cross-check a few libraries with a second method; run a rescaled-count lane.

## Dose accuracy (nominal versus measured)

**What it is.** If real exposure concentrations differ from nominal ones, the dose axis is distorted and potencies are mis-ordered.

**Where it shows.** Not visible in these figures. Check the dose column's source before interpreting any slope or benchmark dose.

**How to guard.** Use measured concentrations where available; state the dose basis.

## Mortality and survival (survivor bias)

**What it is.** If the highest doses kill animals, only survivors are sequenced, which can mask or distort a response at the top doses.

**Where it shows.** Design coverage (empty top-dose tiles).

**How to guard.** Record why libraries are missing; do not extrapolate a gradient beyond the surviving doses.

## Biological state (for example developmental or molt stage, animal condition)

**What it is.** Animals differ in stage or condition, which moves many genes regardless of treatment.

**Where it shows.** Large residual in the variance partition; hidden-batch variables (sva); within-group principal components.

**How to guard.** Score a stage marker as a sensitivity check; do not adjust for it blindly if treatment can change it.

## Pooled animals and replication

**What it is.** When each library pools several animals and there is one library per dose per plate, there is no replicate to estimate pure noise, and models can treat related libraries as independent (pseudoreplication).

**Where it shows.** Design coverage; minimum detectable slope; a model without a per-sample term overcalls.

**How to guard.** Use tests whose null is built from the real design (shuffle within plate); state the replication.

## Gene-set overlap and gene co-expression

**What it is.** Gene sets share genes and genes move together, so many sets change at once and hit counts have heavy tails.

**Where it shows.** Null histograms (heavy right tail); fgsea against limma; hit overlap.

**How to guard.** Judge a count against its own shuffle null; avoid tests that treat genes as independent.

## Multiple testing

**What it is.** With many groups, lanes and gene sets, some small p-values appear by chance.

**Where it shows.** Global statistic; any table of unadjusted p-values.

**How to guard.** Adjust within the family you are testing; show how many small p-values chance alone would give.

## Statistical power

**What it is.** With few libraries and small effects, a real response can be too weak to detect; no hits is not no effect.

**Where it shows.** Robustness grid (red rows); minimum detectable slope; calibration by simulation.

**How to guard.** Report the smallest slope the design could detect next to every 'not detected'.

## Processing choices (lane)

**What it is.** Normalisation, transform, count filter, and pooled versus per-group scoring can change which groups look like responders.

**Where it shows.** Robustness grid; hit overlap.

**How to guard.** Run several defensible lanes and report the range, not one number.
