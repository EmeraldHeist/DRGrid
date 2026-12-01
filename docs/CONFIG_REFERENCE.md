# Configuration reference (all defaults editable)

## project
- `name`: run name; the run folder is `<output_dir>/<name>_<date>`.
- `output_dir`: where runs are written (relative to the config file).
- `seed_base`: integer. Shuffle k uses seed `seed_base + k`.

## input
- `counts`, `counts_format` (`tsv` or `rds`), `counts_object` (element name if the rds is a list).
- `value_type`: `counts` or `log`.
- `metadata`, `metadata_format`, `metadata_object`.
- `columns`: maps the standard names (`library, group, dose, plate, is_control, block, vehicle, well, raw_reads, reference_total`) to your column names. `well`, `raw_reads`, `reference_total`, `vehicle` are optional.
- `control_label`: the group label given to controls.
- `gene_sets`, `gene_sets_format` (`rds` or `gmt`).

## design
- `fdr` (0.05): BH threshold for a hit. `min_set_size`, `max_set_size`: reserved; the GSVA limits are in `gsva`.
- `power` (0.80), `alpha` (0.05): for the minimum detectable slope.

## flags (thresholds for the prompts)
`depth_mad_z` (3.5), `assigned_over_raw_review` (1.0), `assigned_over_raw_stop_fraction` (0.5), `scale_ratio_review` (0.9, 1.1), `size_factor_ratio_review` (10), `zero_fraction_review` (0.6), `min_libs_per_cell_review` (1), `control_well_confound_review` (true).

## lanes (list)
Each lane: `name`; `scope` (`pooled` or `per_group`); `count_scale` (1 or e.g. 0.5, rounded after scaling); `filter` (`pooled_count`, `none`); `filter_min_count` (10) and `filter_min_libs` (20); `filter_before_norm` (true or false); `norm` (`deseq2_vst`, `tmm_logcpm`, `none` for log input); `saved_scores` (optional path to a scores matrix to reuse). `per_group` lanes use edgeR `filterByExpr` (plates as groups), TMM, log2(CPM+1) and GSVA fitted on that group's libraries only.

## gsva
`minSize` (5), `maxSize` (500), `kcdf` (Gaussian).

## nulls
`engine` (`limma` or `fast`), `adaptive` (true), `B_min` (100), `B_max` (1000), `block_size` (100), `ci_level` (0.99), `stopping` (`zone`, `besag_clifford`, `none`), `confirm_blocks` (1; the interval must stay inside the same zone for this many consecutive blocks before stopping; 2 or more guards against a wide early interval near a cut), `h` (20; Besag-Clifford), `seed_base`, `treated_only` (false; if true, also run the shuffle null for the treated-only model with the controls excluded, same lanes, groups and shuffled labels), `cut_pass` (0.05), `cut_borderline` (0.10), `cut_guard_margin` (0; if above 0, never stop early while p is within that distance of a cut; 0.01 is a proposal, not validated), `groups` (`all` or names).
The defaults for the adaptive settings are proposals, not validated cut points. Change them deliberately and record why.

## tests
`rotation` (limma fry on the reference lane's gene matrix), `global_stat`, `step_check`.

## stability
`enabled`, `groups` (default: groups with hits in the reference lane), `plates` (leave one plate out), `plate_label_shuffle`, `B_max`, `lanes`.

## run
`cores`: parallel workers for the null jobs (shuffles use fixed seeds, so results do not depend on the number of cores).

## extras (optional modules; each skipped with a note if its package is missing)
- `enabled` (false): switch all optional modules on.
- `heatmap` (true): ComplexHeatmap correlation heatmaps of step and gradient vectors, annotated by control block and vehicle.
- `variance_partition`: `enabled`, `n_genes` (1000 random genes). Uses variancePartition if it runs, otherwise lme4 with the same model.
- `fgsea`: `enabled`, `lanes` (default: the reference lane). A sensitivity check only.
- `globaltest`: `enabled`, `lanes` (default: the reference lane). Goeman global test per group, adjusting for plate, plus a test per gene set.
- `sva`: `enabled`, `lane`. Surrogate-variable count per group.
- `simulation`: `enabled`, `n_null` (40), `n_alt` (20), `betas` (planted effects, log fold change per log10 dose step), `n_planted_sets` (10), `seed`. Calibration of the status rule on simulated data.
