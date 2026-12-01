# Workflow: what DRGrid does, in order, and what to do with each result

This guide assumes you know your own experiment but nothing about how DRGrid thinks. Every term is defined where it first appears; the [glossary](GLOSSARY.md) collects them.

## The idea in one paragraph
In a dose-response RNA-seq experiment you expect that, if a chemical does something, gene activity changes in step with dose. Two things make that hard to trust. First, **design traps**: plate, solvent, well position and shared control samples can create differences that look like a chemical effect. Second, **analysis choices**: normalisation, filtering and count scale can change how many genes seem to respond. DRGrid checks the design, repeats the analysis several defensible ways, and compares each result with what chance produces in *your* design, so that you can say how robust a result is, not just how big.

```mermaid
flowchart TD
  I[1. Inputs: counts, library table, gene sets] --> A[2. Audits: can this design answer the question?]
  A -->|any STOP| X[fix the input, rerun]
  A --> L[3. Lanes: process the same data several ways]
  L --> S[4. Gene-set scores and dose tests per lane and group]
  S --> N[5. Shuffle nulls: does each count beat chance?]
  N --> T[6. Stability and extra checks - optional]
  T --> R[7. HTML report]
  R --> D[8. You decide and write down why]
```

## 1. Inputs
Counts, a library table (group, dose, plate, control block, ...) and gene sets. See [input format](INPUT_FORMAT.md). Terms: a **library** is one sequenced sample (one column of the count matrix, one row of the library table; control samples are libraries too); a **group** is one chemical or treatment; a **control block** is a set of groups that share the same control libraries.

## 2. Audits (stage `checks`, takes seconds)
| Audit | Question | Why it matters |
|---|---|---|
| Missingness | What is missing: metadata, dose levels on a plate, libraries, genes? Does it line up with plate or group? | A hole in the design weakens one plate or one dose |
| Count and read audit | Do the numbers behave like counts of the reads you think they are? | Counts above the number of read pairs, or a uniform twofold scale difference, mean the counting step differs from what you assumed. This changes any "at least *n* counts" filter |
| Design audit | Dose × plate map; which groups share controls; which solvent each used; whether controls sit in different wells; the **minimum detectable slope** | These are the design traps. The minimum detectable slope is the smallest dose gradient this design could detect with 80% power, so "not detected" can be reported honestly |
| Variation audit | How much of the main variation is due to group, plate, solvent or control status? | If plate dominates, every model must keep plate in |

Each audit produces **flags**: OK, REVIEW (look at it and note a decision) or STOP (the analysis cannot be interpreted as designed). The rule behind each flag is printed beside it. Fix STOPs before going on.

## 3. Lanes
A **lane** is one recipe for turning counts into a log-scale matrix: a count scale (1 or 0.5), a low-count filter, a normalisation (DESeq2 variance-stabilising transform or TMM with log2(CPM+1)), and a scope (all libraries together, or each group alone). The default template has five lanes. The point is not to find the best lane but to see **which conclusions do not depend on the choice**. Add a lane by adding one block to `lanes:`; cached results mean only the new lane is computed.

## 4. Gene-set scores and dose tests
In each lane, **GSVA** turns each library's genes into one score per gene set. For each group, **limma** then fits the score against the dose coordinate x = log10(1 + dose / lowest treated dose), with plate as a fixed effect, in two ways: a linear slope (L1) and a slope plus curvature (L2). A gene set is a **hit** if its false-discovery-adjusted (Benjamini–Hochberg) q-value is below 0.05 on either test. Two models are fitted: one including the control libraries (controls at dose 0) and a **treated-only** one that uses only treated libraries, so that it cannot be driven by a control-versus-treated *step* that comes from the solvent or well position.

## 5. Shuffle nulls
A count of hits means little until you know what chance gives. DRGrid repeats the whole analysis many times after **shuffling the dose labels within each plate** (controls stay at dose 0) and counts hits each time. The **empirical p** is (1 + number of shuffles with at least as many hits as the real data) / (number of shuffles + 1). A group's **status** in a lane is *pass* (real count above the 95th percentile of the shuffled counts and p ≤ 0.05), *borderline* (p up to 0.10), or *fails*. The cut points are settings you can change.

Two features keep this fast: a **fast engine** that gives the same moderated statistics as limma using matrix algebra (validated identical on the real dataset, [see validation](VALIDATION.md)), and **adaptive shuffling**, which stops early when the answer is clearly in one zone and continues when a result sits near a cut.

## 6. Optional checks
- **Stability:** leave one plate out and compare with a null of the same reduced size; a plate-label shuffle.
- **Step check:** do groups that share controls look alike only because of the controls?
- **Extras** (need extra packages): correlation heatmaps of steps and gradients by control block, variance partition, a hidden-batch check (sva), the Goeman global test, fgsea as a sensitivity, and a simulation that calibrates the status rule on data like yours.

## 7. The report
Open `report.html`. Sections run in the same order as this page. Every figure has a box: *what it shows, axes and colours, how to read it, what to look for, what not to conclude, and what to do if you see this*, plus a note on effects and confounders the figure can reveal. The last section is the [decision guide](DECISION_GUIDE.md).

## 8. Decide, and write down why
| What you see | Reasonable reading | Do not |
|---|---|---|
| Passes its null in **every** lane | The response beats chance however the data were processed | Read it as mechanism, harm or potency |
| Passes in **some** lanes | Lane-dependent | Quote one lane's count as the answer; report the range |
| **Borderline** after full shuffles | Close to the cut | Treat a single short run as final; rerun with more shuffles or new seeds |
| Hits only when controls are included, none treated-only | The control step, not a dose response | Attribute the step to the treatment |
| Fails everywhere | Not detected | Say "no effect"; report the minimum detectable slope |

Any rule you add after seeing results is a *post hoc* rule; list it as such.

## Using DRGrid step by step from R
`source("drgrid_load.R")` makes every function available. The main ones, in order:
`drg_load_config()`, `drg_read_inputs()`, `drg_audit_missingness()`, `drg_audit_counts()`, `drg_audit_design()`, `drg_audit_variation()`, `drg_build_lane()`, `drg_fit_group()`, `drg_null_either()`, `drg_null_global()`, `drg_step_vectors()`, `drg_partner_check()`, `drg_stability_group()`. `drg_run()` strings them together and is what the command line calls. The code is in `R/`; `R/run.R` shows how the pieces connect.
