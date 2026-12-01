# Changelog

## 0.5.0: first public release
- Command line: `Rscript run_drgrid.R init <folder>` scaffolds a new project; `setup` checks R and packages (installs nothing); `--help`.
- R session entry point `drgrid_load.R` with `drgrid_run()`.
- Synthetic demo with planted answers (`examples/demo_synthetic/`), runs in about a minute.
- Worked example on a public dataset (`examples/villeneuve_pfas/`) with the full report and a worked reading of every figure.
- Documentation rewritten for readers new to the approach: workflow, input format, glossary, decision guide, validation.
- The HTML report's validation section appears only when validation tables exist in the run folder.
- Default seed changed to 12345 (set `seed_base` explicitly to repeat an earlier run).

## 0.4.x and earlier: development
Audits (missingness, counts, design, variation), processing lanes, gene-set scores with limma, exact and fast shuffle nulls, adaptive shuffling with a near-cut guard, global statistic, step check, treated-only nulls, leave-one-plate-out stability with a same-size null, optional heatmaps, variance partition, hidden-batch check, Goeman global test, fgsea sensitivity, and calibration by simulation.
