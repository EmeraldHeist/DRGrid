# Worked example: a public experiment with 14 chemicals

This page shows DRGrid on a real, published dataset: what the experiment was, how it was set up in DRGrid, what the pipeline reported, and how to read it. You do not need to know anything about the chemicals or the organism; the point is how the *method* reads a real experiment with real design problems.

## The experiment, from scratch
- **What was tested.** Water fleas (*Daphnia magna*, a small freshwater crustacean widely used in toxicity testing) were exposed for 24 hours to **PFAS**, a large family of industrial chemicals (per- and polyfluoroalkyl substances). Gene activity in whole animals was then measured by RNA-seq (a way to count how active each gene is). Source: Villeneuve DL, Blackwell BR, Bush K, Harrill J, Harris F, Hazemi M, Le M, Stacy E, Flynn KM. *Transcriptomics-based points of departure for Daphnia magna exposed to 18 per- and polyfluoroalkyl substances.* Environmental Toxicology and Chemistry 2025;44(9):2470-2484, doi:[10.1002/etc.5838](https://doi.org/10.1002/etc.5838) (PubMed 38450772). Data: GEO series [GSE245268](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245268); raw reads under BioProject PRJNA1018977. **Please cite the paper if you use the data.** The authors are not affiliated with DRGrid and have not reviewed this example. The study tested 18 chemicals; 14 with a design that can be checked are analysed here.
- **What is analysed here.** 14 of the chemicals, with a design that can be checked: **294 libraries** (one library is one sequenced sample, a pool of animals): 270 exposed libraries and 24 control libraries, on **three 96-well plates**. Each chemical was tested at up to **seven doses** (seven for eleven chemicals, six for two, five for one), with roughly one library per dose per plate.
- **Controls.** Control libraries were not made separately for each chemical: they are shared. Six pairs of chemicals share one set of three control libraries; two chemicals have their own. The 24 control libraries sit in **eight control blocks**.
- **Solvent.** Twelve chemicals were dissolved in DMSO and two in methanol; the two methanol chemicals share a block, so solvent and chemical cannot be separated for them.
- **Well position.** All control libraries were in well row A of their plate; exposed libraries were in other rows.

These features (shared controls, plates, one solvent confounded with two chemicals, controls in one well row) are exactly what makes it hard to say whether a "response" is due to a chemical, and why the dataset is a good test for DRGrid.

## What was put into DRGrid
| Input | What it was |
|---|---|
| Counts | 21,894 genes × 294 libraries (rebuilt from the public reads and filtered; counts in this matrix are about twice the read-pair counts the study's own pipeline gave, which DRGrid's count audit detected and the lanes below test). Not included; see *Getting the data* |
| Library table | [`data/metadata.tsv`](data/metadata.tsv) in this folder: library, chemical (`group`), dose, plate, control flag, control block, solvent, well, read counts |
| Gene sets | 1,066: 666 KEGG pathways and 400 Gene Ontology biological-process terms (not included) |
| Lanes | **V0** DESeq2 variance-stabilising transform after a low-count filter; **V1** same with counts halved; **V2** TMM normalisation with log2(CPM + 1); **V3** TMM on halved counts; **V4** each chemical processed alone |
| Settings | [`config.yml`](config.yml): up to 1,000 within-plate dose shuffles per chemical and lane, fast engine, adaptive stopping, treated-only models, leave-one-plate-out checks, optional modules on |

## How the data were processed, and what the lanes are
A **lane** is one way of turning the raw counts into numbers that are then tested. The same experiment is run through several reasonable routes; a response that shows up in every route is not an artifact of one choice.

**Steps every lane shares**
1. **Filter and normalise** the counts (this is the step that differs between lanes, below). Normalising puts libraries on a comparable scale, because some were sequenced more deeply than others.
2. **Score each gene set in each library.** Each of the 1,066 gene sets gets one score per library (GSVA, a summary of how active the set's genes are in that library).
3. **Test for a dose trend.** For each chemical, limma tests whether each gene set's score changes with dose, with plate as a fixed effect. A gene set is a **hit** if its BH q-value is below 0.05.
4. **Compare with a shuffle null.** Doses are shuffled within each plate (up to 1,000 times) and the same pipeline is rerun on each shuffle. The real hit count must beat what scrambled doses produce by chance, which gives the status pass, borderline or fails.

**What differs between the five lanes**

| Lane | What it does | What it tests |
|---|---|---|
| **V0** | Drops low-count genes, then applies the DESeq2 variance-stabilising transform (makes noise similar across low and high counts) | Baseline route |
| **V1** | As V0, but the counts are halved first | Count scale: this matrix had about twice the counts of the study's own pipeline |
| **V2** | Drops low-count genes, then TMM normalisation (a library-size correction) and log2(counts per million + 1) | A different normalisation family |
| **V3** | As V2, but on halved counts | Normalisation and count scale together |
| **V4** | Processes each chemical alone, with only its own libraries and controls, instead of all 294 together | Whether pooling chemicals shapes the result |

So the lanes vary **normalisation** (V0/V1 against V2/V3), **count scale** (full against halved) and **pooled against per-chemical** processing (V4).

**Two models are run in every lane.** *Treated-only* (primary) uses only exposed libraries and so measures the dose gradient. *Controls included* adds the control libraries and so can also pick up the control-to-treated step. A response green with controls but not treated-only is reflecting the control step, not a dose response.

## Getting the data (it is not in this repository)
This repository does not contain the dataset's counts or gene sets: the data belong to its authors and are public, and the gene sets depend on databases whose licences vary (KEGG restricts redistribution). Two routes:

**A. Download the authors' normalised tables (quick, about 40 MB)**
```bash
Rscript examples/villeneuve_pfas/prepare_from_geo.R            # all 14 chemicals; or name some:  ... PFTP PFOA
```
This fetches the authors' per-chemical tables from GEO ([GSE245268 supplementary files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245268/suppl/); each is that chemical's expression table on a log scale, normalised separately by the authors, with the dose in the first row and its control libraries in the first three columns), writes a checksum manifest, and creates one ready-to-run DRGrid project per chemical in `examples/villeneuve_pfas/geo_runs/`. You then supply **your own gene sets** (for example KEGG pathways and Gene Ontology terms mapped to this organism's gene ids, which are the NCBI `LOC...` identifiers) as `examples/villeneuve_pfas/data/gene_sets.gmt`, and run for each chemical:
```bash
Rscript run_drgrid.R examples/villeneuve_pfas/geo_runs/PFTP/config.yml all
```
Because these tables are normalised per chemical, DRGrid analyses each chemical on its own (log-scale input, one lane, no count-scale lanes), so the lanes, the step check across chemicals and the pooled figures of the gallery above are **not** reproduced by this route, and numbers differ. As a spot check on this route, chemical PFTP (the chemical with the strongest response in the gallery) also passes its shuffle null here, with a different hit count, because the input and lane differ.

**B. Reproduce the gallery exactly:** it used one pooled count matrix of all 294 libraries (21,894 genes), rebuilt from the public raw reads (BioProject PRJNA1018977; SRA runs listed in the `library` column of [`data/metadata.tsv`](data/metadata.tsv)) by aligning and counting them yourself, plus a gene-set file. With a matrix and gene sets saved as `data/counts_21894x294.rds` and `data/gene_sets_1066.rds`, run `Rscript run_drgrid.R examples/villeneuve_pfas/config.yml all`. Counts from a different aligner or counting rule will differ (the gallery's matrix was about twice the scale of the authors' read-pair counts, which the count audit flags).

## What DRGrid reported
Open the [full report](report/DRGrid_example_report.html) (download it and open it in a browser). It contains every figure with a worked reading of this example. In plain words:

| Finding | What the pipeline showed |
|---|---|
| **Three chemicals have a response that survives every processing lane** (PFTP, PFOA, FC8DoD) | Each beats its own shuffle null in all five lanes, with and without the control libraries (treated-only for FC8DoD: four of five lanes). Only PFTP keeps its response in at least two of the three leave-one-plate-out re-runs; FC8DoD and PFOA do not, so they are weaker evidence |
| **Three chemicals depend on how the data were processed or on the control samples** (PFHxS, 4:2FTS, 6:2FTS) | They pass in some lanes only, or sit at the boundary, and their hits vanish when the control libraries are excluded |
| **One chemical fails against its own null** (PFNA) | Its shuffled counts have a heavy tail: its first principal component is dominated by plate, so many gene sets move together even when doses are scrambled |
| **Seven chemicals show nothing detectable** | Zero hits in every lane. DRGrid reports the smallest slope the design could have detected for each, so this means "not detected", not "no effect". Two of the seven share a methanol-only block, so a solvent effect cannot be separated from no response |
| **The control-versus-treated step cannot be trusted** | Chemicals that share control libraries have similar steps (correlation 0.41 and 0.64 on two definitions, against 0.01 and 0.05 for pairs that do not share controls) but their treated-only gradients are not similar. All controls are in one well row, and each control block is also one plate pair |
| **Processing choices change counts more than conclusions** | Halving the counts or changing normalisation changed some hit counts by two to three times, but only 1 of 70 statuses |
| **The rule is calibrated** | In simulation on this design, the rule called a false "pass" in 5 of 100 no-effect experiments, and detected a planted log fold change of about 0.06 per tenfold dose step in 60% of cases (100% at 0.10) |

These are results about the **dose response in gene-set scores**. They do not show what any chemical does biologically or whether it is harmful.

## Figures from this run
Each figure below is in the report with a "how to read this" box.

<p align="center"><img src="figures/robustness_grid.png" width="48%" alt="Robustness grid, controls included"> <img src="figures/robustness_grid_treated_only.png" width="48%" alt="Robustness grid, treated libraries only"></p>

*Left: does each chemical beat its own shuffle null in each lane, with controls included. Right: the same using only exposed libraries. Chemicals that stay green on the right are responding to dose; chemicals that are green on the left only are reflecting the control step.*

<p align="center"><img src="figures/null_histograms.png" width="48%" alt="Real count against its shuffle null"> <img src="figures/variation_pca.png" width="48%" alt="Principal components coloured by plate"></p>

*Left: the real count (red line) against the shuffle null for each chemical with hits. Right: the main sources of variation across all libraries; here chemical identity, not plate, dominates overall, but plate dominates inside some single chemicals.*

<p align="center"><img src="figures/heatmap_step_all_treated.png" width="48%" alt="Correlation of control-to-treated steps between chemicals, annotated by control block"> <img src="figures/heatmap_gradient_treated_only.png" width="48%" alt="Correlation of treated-only gradients between chemicals"></p>

*Left: how similar each pair of chemicals' control-to-treated steps are; squares along the diagonal are chemicals that share controls. Right: the same for treated-only gradients, where those squares disappear: the similarity was in the controls, not the chemicals.*

<p align="center"><img src="figures/design_coverage.png" width="55%" alt="Design coverage map, one panel per plate, stacked"></p>

*Which dose levels exist on which plate, one panel per plate stacked top to bottom (red: no library).*

<p align="center"><img src="figures/calibration.png" width="80%" alt="Calibration of the status rule by simulation"></p>

*How often the status rule called a pass in simulated experiments with no effect and with planted effects.*

## What this example teaches about using DRGrid
1. Run the **checks** first. Here they already showed shared controls, a solvent confounded with two chemicals, controls in one well row, and a count scale about twice the reference.
2. Always read the **treated-only** grid beside the controls-included one: several apparent responses were the control step.
3. A response that is green in every lane is not yet *stable across plates*; look at the leave-one-plate-out checks.
4. "Not detected" needs its **minimum detectable slope** beside it.

See also the [workflow guide](../../docs/WORKFLOW.md) and the [decision guide](../../docs/DECISION_GUIDE.md).
