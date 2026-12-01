# DRGrid

### Is the dose response in your RNA-seq experiment real, and how fragile is it?

<p align="center">
  <img src="docs/images/robustness_grid.png" alt="Robustness grid: one row per tested chemical, one column per way of processing the data; green tiles pass their own shuffle test, amber are borderline, red fail" width="760">
</p>

*One real DRGrid output, from a public experiment with 14 chemicals ([details](examples/villeneuve_pfas/README.md)). Each row is a tested chemical; each column is a different, defensible way of processing the same data; the number is how many biological gene sets respond to dose; the colour says whether that count beats what scrambled doses give by chance. Rows that are green everywhere are robust. Rows that change colour depend on how you processed the data. Rows that are red everywhere show no detectable response.*

---

**DRGrid** is a pipeline for experiments in which samples are exposed to one or more chemicals (or treatments) at several doses and sequenced by RNA-seq. Throughout, a **library** means one sequenced sample: one **column** of your count matrix, and one **row** of your library table. If you sequenced 294 samples, you have 294 libraries. For each chemical DRGrid asks three questions that are easy to get wrong:

1. **Is the experiment itself able to answer the question?** (Are doses, plates, controls and solvents arranged so that a dose effect can be told apart from a plate, solvent or well-position effect?)
2. **Is there a dose response?** It turns each library's gene counts into one score per gene set (a gene set is a group of genes with a shared function), then tests, for each chemical, whether those scores rise or fall with dose.
3. **Does that answer hold up?** DRGrid checks this in two steps.
   - **First, does it depend on how the counts were prepared?** There is more than one reasonable way to prepare raw counts for analysis. You can *normalise* them (adjust each sample's counts so that samples sequenced more or less deeply can be compared; two standard methods are DESeq2's variance-stabilising transform and TMM), *filter* them (drop genes with too few reads to measure), *rescale* them (for example halve every count, to see whether it matters that your counting method may have counted both reads of a pair), and *group* them (prepare all samples together, or each chemical's samples on their own). Each combination of these choices is a **lane**, and DRGrid runs the whole analysis once per lane. A response that appears in every lane does not depend on the choice.
   - **Second, could chance alone produce it?** Within each lane, DRGrid counts how many gene sets respond to dose in the real data, say 12. To judge whether 12 is a lot, it *scrambles* the dose labels among the libraries on each plate (the sample that received dose 30 is relabelled as dose 1, and so on), *reruns* the identical analysis and *counts* again. After hundreds of scrambles it knows how many "responses" pure chance gives in your design. This is the **shuffle null**. If the real count beats almost all of the scrambled counts, chance does not explain it.

   The two steps are independent: the lanes change how the counts are prepared, and the shuffle changes only the dose labels. DRGrid does both, which gives one verdict per chemical per lane: the robustness grid at the top of this page.

You give DRGrid three files (a count matrix, a table describing each library, and a list of gene sets). It returns tables, figures and **one HTML report in which every figure comes with a plain-language box explaining how to read it, what to look for, and what *not* to conclude**. DRGrid never decides for you: it prints flags (OK, REVIEW, STOP) and the rule behind each.

<p align="center">
  <img src="docs/images/null_histograms.png" alt="For each chemical and lane, a histogram of how many gene sets respond when doses are shuffled, with the real count as a red line" width="760">
</p>

> **The shuffle null: how to read this figure.** For each chemical (row) and lane (column), DRGrid scrambled the dose labels among the libraries on each plate, reran the identical analysis, and counted how many gene sets responded, many times over. The **grey bars** show those scrambled counts: a tall bar at 0 means scrambled doses usually produce no responding gene sets. The **red line** is the count from the real data. If the red line sits far to the right of nearly all the grey, scrambling the doses almost never produces that many, so chance does not explain the real count. If it sits inside the grey, chance alone often gives that many. *Example: a real count of 12 against grey bars that are mostly 0 to 2 stands well clear; against grey bars that stretch out to 40 it does not.* Each panel is compared only with its own grey bars.

<p align="center">
  <img src="docs/images/design_coverage.png" alt="Design coverage: one panel per plate, stacked; tiles for each chemical and dose level; red tiles are missing libraries" width="560">
</p>

*The design map, one panel per plate stacked top to bottom: each tile is a dose level of a chemical on that plate. Red tiles are dose levels with no library, which weakens a comparison before any statistics are run.*

## Try it in three minutes (no data needed)

```bash
git clone https://github.com/emeraldheist/DRGrid.git && cd DRGrid
Rscript run_drgrid.R setup                                           # checks that R and the packages are installed (installs nothing)
Rscript examples/demo_synthetic/make_demo_data.R                     # makes a small synthetic experiment with known answers
Rscript run_drgrid.R examples/demo_synthetic/config.yml all          # about a minute
open examples/demo_synthetic/runs/demo_synthetic_*/report.html       # (use xdg-open on Linux)
```

The synthetic experiment has six compounds. One has a strong planted dose response, one a weak one, one only a control-versus-treated *step* (which is not a dose response), and three nothing. The report should find exactly that, and it also flags the problems planted into the design (a missing library, a solvent confounded with two compounds, controls all in one well row).

## Use it on your own experiment

```bash
Rscript run_drgrid.R init my_project          # creates my_project/config.yml and my_project/data/
# put your three files in my_project/data/, edit the paths and column names in my_project/config.yml
Rscript run_drgrid.R my_project/config.yml checks    # fast audits first: fix anything marked STOP
Rscript run_drgrid.R my_project/config.yml all       # lanes, shuffle nulls, report
```

From an R session instead: `source("drgrid_load.R"); drgrid_run("my_project/config.yml")`.

| You provide | What it is | Details |
|---|---|---|
| **Counts** | a table with one row per gene and one column per library (sample): integer counts, or log-scale values | [docs/INPUT_FORMAT.md](docs/INPUT_FORMAT.md) |
| **Library table** | one row per library (one row for each column of the counts): group (chemical or treatment), dose, plate or batch, control flag, control block; optionally solvent, well, read counts | same |
| **Gene sets** | `.gmt` file or an R named list | same |

New to the ideas? Start with the [workflow guide](docs/WORKFLOW.md), then the [glossary](docs/GLOSSARY.md).

## What it does

```mermaid
flowchart LR
  A[Your 3 files] --> B[Audits<br/>missing data, counts,<br/>design, plate effects]
  B --> C[Lanes<br/>same data, several<br/>defensible processing recipes]
  C --> D[Gene-set scores<br/>and dose tests<br/>per lane and group]
  D --> E[Shuffle nulls<br/>does the count beat<br/>scrambled doses?]
  E --> F[Optional checks<br/>leave one plate out,<br/>heatmaps, simulation]
  F --> G[HTML report<br/>every figure explained]
  G --> H[You decide<br/>robust, lane-dependent,<br/>or not detected]
```

| Stage | Question it answers | Main output |
|---|---|---|
| Audits | What is missing? Do counts behave like counts? Can a dose effect be separated from plate, solvent or well position? How small a slope could this design detect? | flags, design map, minimum detectable slope |
| Lanes | Does the answer depend on how the data were processed? | one score matrix per lane |
| Detection | Which gene sets change with dose, per chemical and lane? | hit counts and tables |
| Shuffle null | Is each count more than chance (given this design)? | robustness grid, null histograms |
| Step check | Do chemicals that share controls look alike only because of the controls? | step and gradient heatmaps |
| Stability and extras | Is it driven by one plate? Do other tests agree? How well does the rule perform on simulated data? | optional figures |

More figures from the same run:

<p align="center">
  <img src="docs/images/step_check.png" alt="Step check: correlation between chemicals that share control libraries versus those that do not, for three step definitions and for the treated-only gradient" width="760">
</p>

> **The step check: how to read this figure.** A **step** is the difference between a chemical's treated libraries and its control libraries. When two chemicals share the same control libraries, any quirk of those controls (the solvent, the well position, the plate pair) shifts both steps the same way, so the chemicals can look alike without having anything in common. Each dot is one *pair* of chemicals, and its height is how similar the two chemicals' steps are across all gene sets (+1 identical, 0 unrelated). **Red** dots are pairs that share controls; **grey** dots are pairs that do not share controls; the black bar is each group's median. The first three panels are versions of the step; the last panel is the **gradient**, the slope across the treated doses using treated libraries only, so no control enters it. *Example for one gene set: a control score of 0.0 and treated scores of 0.5, 0.5, 0.6, 0.6 at four rising doses give a big step (about 0.55) but a flat gradient (about 0).* Read the step panels first: red dots sitting above grey ones mean shared controls make chemicals look alike. Then read the gradient panel: if red and grey sit at the same height there, the similarity came from the controls, not from how the chemicals respond to dose. *Example: red dots near 0.6 in a step panel and near 0 in the gradient panel.*

<p align="center">
  <img src="docs/images/adaptive_trace.png" alt="Adaptive shuffling: the empirical p value and its interval as shuffles accumulate, per lane" width="760">
</p>

> **Adaptive shuffling: how to read this figure.** Running 1,000 shuffles for every chemical and lane is wasteful when the answer is obvious after 100. After each block of shuffles, DRGrid computes the **empirical p** (the share of scrambled analyses, counting the real one, that gave at least as many responding gene sets as the real data) and an **interval** of plausible values for it, drawn as the shaded ribbon, which is wide when few shuffles have run. Shuffling **stops** as soon as the whole interval lies inside one zone, and **carries on** while it still straddles a cut. The green band is the pass zone (p up to 0.05), the amber band the borderline zone (0.05 to 0.10), and above it the call fails. A line that ends early inside a band was clear; a line that runs to the maximum was close to a cut, so treat that call as less certain.

## A worked example on real data

[`examples/villeneuve_pfas/`](examples/villeneuve_pfas/README.md) shows DRGrid on a published experiment (GEO GSE245268: water fleas exposed to 14 industrial chemicals at up to seven doses on three plates). It explains the experiment from scratch, shows the full report with a worked reading of every figure, and lists what the pipeline found: three chemicals whose response survives every processing lane, three that depend on the processing or on the control samples, one that fails against its own shuffle null, and seven with nothing detectable. Open the [rendered report](examples/villeneuve_pfas/report/DRGrid_example_report.html) (download it and open it in a browser). The data themselves are not redistributed here; the example page shows how to download them from the public archive.

## Documentation

| | |
|---|---|
| [Getting started](docs/GETTING_STARTED.md) | install, run the demo, read the report |
| [Workflow](docs/WORKFLOW.md) | every step explained for someone new to the approach |
| [Input format](docs/INPUT_FORMAT.md) | the three files, with small examples |
| [Configuration reference](docs/CONFIG_REFERENCE.md) | every setting |
| [Figure guide](docs/FIGURE_GUIDE.md) | how to read every figure |
| [Decision guide](docs/DECISION_GUIDE.md) | what each flag or result lets you conclude (and not conclude) |
| [Effects and confounders](docs/CONFOUNDERS.md) | the design traps DRGrid is built to expose |
| [Methods](docs/METHODS.md) | the statistics, in detail |
| [Validation](docs/VALIDATION.md) | how DRGrid itself was tested |
| [Glossary](docs/GLOSSARY.md) | plain-wording definitions |
| [Credits and citing](docs/CITING.md) | how to cite DRGrid, the example data and every tool it builds on |

## Requirements

R 4.4 or later; Bioconductor packages limma, edgeR, DESeq2, GSVA; CRAN packages data.table, yaml, ggplot2, patchwork, rmarkdown, knitr, jsonlite; pandoc for the HTML report. Optional packages (ComplexHeatmap, variancePartition, fgsea, globaltest, sva, lme4, testthat) switch on extra checks and are skipped with a note when missing. `Rscript run_drgrid.R setup` lists what is missing and prints the install commands; DRGrid never installs anything itself.

Run the tests: `Rscript tests/testthat.R`.

## What DRGrid does not do

It is a robustness and design check, not a discovery tool. It does not tell you what a response means biologically, whether it is harmful, or which mechanism causes it. Agreement between several tests run on the same libraries is not independent confirmation. A chemical with no detected response is reported as "not detected" together with the smallest slope the design could have detected, never as "no effect".

## Credits, citing and licence

DRGrid is released under the [MIT licence](LICENSE). It stands on many open-source tools (limma, edgeR, DESeq2, GSVA and others) and its worked example uses the public dataset of Villeneuve et al. (*Environ Toxicol Chem* 2025;44(9):2470-2484, doi:10.1002/etc.5838; GEO GSE245268). Please cite them as described in [docs/CITING.md](docs/CITING.md); GitHub's "Cite this repository" button uses [CITATION.cff](CITATION.cff). The dataset's authors are not affiliated with DRGrid.

## Status

Version 0.5.0. Developed and validated on the example dataset and on synthetic data ([validation](docs/VALIDATION.md)). The default cut points and adaptive-shuffling settings are reasonable starting values, not universal standards: change them deliberately and record why.
