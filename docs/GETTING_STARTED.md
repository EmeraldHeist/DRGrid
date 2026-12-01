# Getting started

## 1. Check your setup
```bash
Rscript run_drgrid.R setup
```
This prints your R version and which packages are installed, and the commands to install anything missing. DRGrid installs nothing itself. You need R 4.4 or later and pandoc (RStudio includes it) for the HTML report. Without pandoc the analysis still runs; only the report is skipped.

## 2. Run the demo
```bash
Rscript examples/demo_synthetic/make_demo_data.R
Rscript run_drgrid.R examples/demo_synthetic/config.yml all
```
It takes about a minute and writes a run folder, `examples/demo_synthetic/runs/demo_synthetic_<date>/`, containing:

| Item | What it is |
|---|---|
| `report.html` | the report; open this first |
| `tables/` | every number in the report as a tab-separated file |
| `figures/` | every figure as PNG and SVG, each with a `.caption.txt` |
| `config_used.yml`, `provenance.json`, `input_validation.json` | exactly what was run: settings, package versions, seeds, checksums of your input files |
| `cache/` | processed score matrices, reused if you rerun (safe to delete) |

## 3. Read the demo report
The demo is built so that you know the right answer: `compound_A` has a strong planted dose response, `compound_B` a weak one, `compound_C` has only a control-versus-treated step, `compound_D` to `compound_F` have nothing. Open the report and go through the sections in order. In each figure box, "What not to conclude" matters as much as "What to look for". Check that:
- the **robustness grid** (section 7) is green for A and B in every lane, and red for the rest;
- compound C shows hits when the controls are included but **none in the treated-only grid** (section 7b): that is a step, not a dose response;
- the **flags** (section 1) mention the missing library, the solvent confounded with compounds E and F, the controls sharing one well row, and groups sharing control libraries.

## 4. Analyse your own experiment
```bash
Rscript run_drgrid.R init my_project
```
creates `my_project/config.yml` and `my_project/data/`. Put your three files in `data/` ([input format](INPUT_FORMAT.md)), edit the paths and column names in the config, then:
```bash
Rscript run_drgrid.R my_project/config.yml checks     # audits only: fast
Rscript run_drgrid.R my_project/config.yml all        # the full grid and the report
```
Run `checks` first. A STOP flag means the analysis cannot be interpreted as designed; fix the input and rerun. Then read [the workflow guide](WORKFLOW.md) to see what each section of the report is for and what to do with each outcome.

## 5. From an R session
```r
source("drgrid_load.R")                    # from the DRGrid folder
drgrid_run("my_project/config.yml", stage = "checks")
drgrid_run("my_project/config.yml")        # full run
```
Stages: `checks` (audits only), `grid` (audits, lanes, detection and nulls; no report), `all` (everything including the report), `report` (re-render the report of an existing run).

## If something goes wrong
- *"config: file not found"*: paths in the config are relative to the config file, not to where you run the command.
- *"missing metadata column"*: map your column names in `input.columns` (see the [input format](INPUT_FORMAT.md)).
- *The report is not written*: pandoc was not found; install it and run the `report` stage.
- Runs are repeatable: the same configuration and inputs give the same tables. Shuffle number *k* uses seed `seed_base + k`.
