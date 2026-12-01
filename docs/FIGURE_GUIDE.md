# Figure guide

Every figure in the report has a box with the same explanation. This file collects them in one place.

## Design coverage (`design_coverage`)

**What it shows.** Every dose level of every group on every plate, drawn as a tile. Each panel is one plate, and the panels are stacked from top to bottom (P1, P2, P3, ...). Rows are groups (chemicals or treatments). Left to right is the dose level, from lowest to highest.

**Axes and colours.** Horizontal: dose level of that group (1 = lowest). Vertical: group. Panel: plate.

**How to read it.** A green tile means one library was sequenced at that dose on that plate, which is what the design intends. A red tile means no library there. An amber tile means two or more. A blank space (no tile) means that group has fewer dose levels than the others.

**What to look for.** Red tiles, especially the highest or lowest dose (they shorten the dose range). A group with many red tiles on one plate. Groups with fewer dose levels.

**What not to conclude.** A red tile does not mean the dose was never tested. The library may have been removed for quality, or the sample may have failed. Check the metadata before deciding.

**If you see this.** Red tiles in a group means its plate adjustment and leave-one-plate-out checks rest on fewer libraries. Say so when you report that group, and treat its stability results with extra caution.

**Effects and confounders this figure can reveal.** Dose and plate become confounded when a dose is missing on one plate. Losing the top dose to mortality or library failure shortens the dose range and can bias a gradient toward the doses that survived. One library per dose per plate means no replicate to measure pure noise.

## Missing metadata and zero-count genes (`missingness`)

**What it shows.** Top, the share of libraries with a missing value in each metadata field. Bottom, the share of genes with a zero count in each library, plotted by plate, with controls coloured differently.

**Axes and colours.** Top: field name (vertical), fraction missing (horizontal; 0 means complete). Bottom: plate (horizontal), fraction of genes with zero counts (vertical).

**How to read it.** Bars at zero are good. Points high in the bottom panel are libraries where many genes were not detected, which usually means low depth or poor quality.

**What to look for.** Any field with missing values. Libraries far above the others. A plate whose points sit higher than the rest. Controls that sit apart from treated libraries.

**What not to conclude.** A high zero fraction is not automatically a bad library. Compare it with the library's depth in the count audit first. A shift between plates is a prompt to look, not proof of a batch effect.

**If you see this.** Missing dose, plate or block is a STOP: the models cannot run. A plate shift in zeros means plate must stay in the model (it always does here) and plate-stability checks matter more.

**Effects and confounders this figure can reveal.** Library quality (RNA integrity, depth), plate or lane quality differences, and missing metadata that hides a confounder (for example an unknown carrier).

## Count and read audit (`count_audit`)

**What it shows.** Three panels about the counts themselves. Left, the number of assigned counts in each library, by group, coloured by plate (log scale). Middle, assigned counts against raw reads, with a red line where they are equal. Right, the ratio of the matrix total to a reference count, with a red line at 1 (only if reference counts were supplied).

**Axes and colours.** Left: group (horizontal), assigned counts (vertical, log). Middle: raw read pairs (horizontal, log), assigned counts (vertical, log). Right: ratio (horizontal), number of libraries (vertical).

**How to read it.** In the middle panel, points below the red line are normal, because some reads are unmapped or do not fall in a gene. Points above the line mean more counts than reads, which cannot happen if one count is one read pair. In the right panel, a tight cluster away from 1 means every library is on a different scale from the reference by the same factor.

**What to look for.** Libraries far from the others on the left (very deep or very shallow). Points above the red line in the middle. A tight cluster at 2 (or 0.5) on the right.

**What not to conclude.** A uniform scale difference does not mean the biology is wrong. It means the counting method differs from the reference. Check whether it changes your results by running a lane on rescaled counts.

**If you see this.** Points above the line means the counting step may have counted each read of a pair separately. Find the counting command, compare a few libraries with a second method, and do not compare absolute counts with another study.

**Effects and confounders this figure can reveal.** Counting mode (reads versus read pairs), multi-mapping handling, annotation version, and a few very deep libraries that dominate the size factors. These change the count filter and the variance model, not only the totals.

## What drives the main variation (`variation_pca`)

**What it shows.** Left, a PCA (principal component analysis) of all libraries. A PCA finds the directions along which libraries differ most and plots each library on the two largest. Right, bars giving how much of each of the first components is explained by plate, group, vehicle (carrier) and control status.

**Axes and colours.** Left: PC1 (horizontal) and PC2 (vertical), each library a point coloured by plate. Right: component (horizontal), share explained (vertical), bar colour = factor.

**How to read it.** If points of the same plate form clusters on the left, plate drives the main variation (a batch effect). On the right, a tall bar for a factor means that factor explains much of that component.

**What to look for.** Separation by plate. A tall plate bar on PC1 or PC2. A tall control-status bar, meaning controls differ from treated libraries across the whole transcriptome.

**What not to conclude.** PCA does not use dose, so it does not show whether a dose response exists. Separation by group is expected when chemicals differ.

**If you see this.** A plate effect means keep plate in every model and check leave-one-plate-out. A control-status effect means the control-to-treated step is large; rely on the treated-only gradient.

**Effects and confounders this figure can reveal.** Plate or batch, sequencing lane, carrier, control status and well position, library depth and composition, and biological state such as developmental stage (for example molt) or animal condition.

## Robustness grid (`robustness_grid`)

**What it shows.** The main result. For every group (row) and every processing lane (column), whether the number of responding gene sets beats what shuffled doses give by chance.

**Axes and colours.** Horizontal: lane (one way of processing the data). Vertical: group. Tile colour: status. Tile number: the real count of gene sets with a dose effect.

**How to read it.** Green (pass) means the real count is above the 95th percentile of the shuffled counts and the empirical p is at most 0.05. Amber (borderline) means the p is between 0.05 and 0.10. Red (fails) means neither. A row that is green in every column is robust to processing.

**What to look for.** Rows that are green everywhere (robust). Rows that change colour between lanes (lane-dependent). Rows that stay amber (near the boundary). Rows that are red with a count of 0.

**What not to conclude.** Red does not mean no effect; it means no effect was detectable here, and the minimum detectable slope in the design section says how weak an effect could hide. Green does not mean mechanism or harm. Compare statuses across lanes, not raw counts, because the transforms change the counts.

**If you see this.** A lane-dependent row means report it with the range of counts and the lanes, and do not quote one lane. An amber row means rerun with more shuffles or new seeds before deciding.

**Effects and confounders this figure can reveal.** Processing choices (count scale, filter, normalisation, transform, pooled versus per-group scoring), statistical power (few libraries, small effects), carrier confounding for groups whose carrier is unique to their block, and gene-set overlap.

## Robustness grid, treated-only gradient (`robustness_grid_treated_only`)

**What it shows.** The same grid as the main robustness grid, but the model uses treated libraries only. The control libraries are left out, so only dose varies among the libraries compared.

**Axes and colours.** Horizontal: lane. Vertical: group. Tile colour: status against that lane's own treated-only shuffle null. Tile number: the real count of gene sets with a dose effect in the treated-only model.

**How to read it.** Green (pass) means the real count beats the 95th percentile of the shuffled counts with an empirical p of at most 0.05; amber (borderline) means p up to 0.10; red (fails) means neither. Compare it with the main grid: a group that is green in both has a gradient that does not depend on the controls; a group that is green only in the main grid depends on the control contrast.

**What to look for.** Groups that stay green when the controls are removed. Groups that turn red or amber. Real counts that drop sharply (for example from tens of hits to a few).

**What not to conclude.** Red here does not mean no effect. Without the controls the design has less power (the smallest detectable slope is about 20% larger), and a response that is the same at every dose has no slope among treated libraries.

**If you see this.** A group green in the main grid and red here is control-dependent: treat its evidence as weaker and say why (carrier, well position, shared controls, plate pair or lane can all act on the control contrast).

**Effects and confounders this figure can reveal.** The control contrast is confounded with carrier, well position, shared-control dependence and plate pair or lane. Leaving the controls out removes those but also removes power and the baseline.

## Real count against its own shuffle null (`null_histograms`)

**What it shows.** The shuffle null in picture form. For each group (row) and lane (column), DRGrid scrambled the dose labels among the libraries on each plate, reran the identical analysis, and counted how many gene sets responded. It did that many times. The grey bars show how those scrambled counts are distributed: a tall bar at 0 means scrambled doses usually produce no responding gene sets at all. The red line is the count from the real data.

**Axes and colours.** Horizontal: number of responding gene sets. Vertical: how many scrambled analyses gave that number. Grey bars: the shuffle null. Red line: the real count. Each panel is one group in one lane, with its own scale, so the number of shuffles differs between panels (shuffling stops early when the answer is already clear).

**How to read it.** Compare the red line with the grey bars in its own panel. If the red line is far to the right of nearly all the grey, scrambling the doses almost never produces that many responding gene sets, so chance does not explain the real count: the status is pass when the real count is above the 95th percentile of the grey bars and the empirical p is at most 0.05. If the red line sits inside the grey, chance alone often gives that many and the real count is unremarkable. Example: the real count is 12 and the grey bars are mostly 0 to 2 with a short tail to 5, so 12 stands well clear. If the grey stretches out to 40, 12 does not.

**What to look for.** A long grey tail to the right, which means chance sometimes gives many hits (usually because gene sets overlap and move together); a higher real count is then needed to be convincing. A red line that sits at the edge of the grey.

**What not to conclude.** The exact p is in the table, not read from the histogram. Different lanes have different nulls, so compare each red line with its own panel only. A red line outside the grey says the count is more than chance in this design; it does not say what the response means biologically.

**If you see this.** A heavy right tail means a higher real count is needed to be convincing. Use the table's 95th percentile and p.

**Effects and confounders this figure can reveal.** Gene-set overlap and co-expression make hit counts move together and give heavy right tails. A strong plate effect inside one group makes many sets change together even when doses are shuffled within plate.

## Adaptive shuffling trace (`adaptive_trace`)

**What it shows.** How the shuffle-null verdict settles as scrambled analyses accumulate. After each block of shuffles, DRGrid computes the empirical p (the share of scrambled analyses, counting the real one, that gave at least as many responding gene sets as the real data) and an interval of plausible values for it, which is wide when few shuffles have run. Shuffling stops as soon as the whole interval lies inside one zone (pass, borderline or fails), and carries on while the interval still straddles a cut.

**Axes and colours.** Horizontal: number of shuffles run. Vertical: empirical p (0 to 0.5). Line colour: lane. Shaded ribbon: the interval around p. Green band: pass zone (p up to 0.05). Amber band: borderline zone (0.05 to 0.10). Above the amber band: fails.

**How to read it.** A line that ends early inside a band (or above them) was clear after few shuffles, so no more were needed. A line that runs all the way to the maximum was close to a cut, so more shuffles were needed and the call is less certain. Example: a line that stops at 200 shuffles deep inside the green band is a clear pass; a line that wanders along the 0.05 edge to 1,000 shuffles is a borderline call.

**What to look for.** Lines that hug the top edge of the green band or sit in the amber band for a long time. Wide ribbons at the start, which narrow as shuffles accumulate.

**What not to conclude.** An early stop at the minimum number of shuffles has a wide interval. A p right at a cut can be called either way. The 99% interval will be wrong about 1 time in 100.

**If you see this.** A line near a cut means treat that call as unsettled. Raise the minimum shuffles, require the interval to stay in the zone for two blocks (confirm_blocks), or use the near-cut guard.

**Effects and confounders this figure can reveal.** Monte Carlo error from a finite number of shuffles, not a data effect. A p that sits on a cut is unstable by nature.

## Do lanes agree on which gene sets respond? (`hit_overlap`)

**What it shows.** For each group and lane, how much its list of responding gene sets overlaps the reference lane's list.

**Axes and colours.** Horizontal: lane. Vertical: group. Fill: the Jaccard index (shared hits divided by all hits in either list; 0 to 1). Label: shared hits / hits in this lane.

**How to read it.** A value near 1 means the same gene sets respond in both lanes. A value near 0 means different sets, even if the counts are similar.

**What to look for.** Groups with many hits but a low overlap (the counts agree but the sets do not). Groups with identical overlap 1 across lanes.

**What not to conclude.** When a group has only a few hits the overlap is noisy and swings from 0 to 1 easily. The direction flips column in the table shows whether shared hits go the same way.

**If you see this.** Low overlap with high counts means the set of responding functions depends on processing; report the sets that appear in every lane.

**Effects and confounders this figure can reveal.** Processing choices change which sets cross the significance line; sets that share genes can swap places; small hit counts make overlap noisy.

## Project global gradient statistic (`global_statistic`)

**What it shows.** For each group and lane, one number summarising whether a dose gradient is present at all, with its empirical p. The number is the mean, over gene sets, of the squared moderated slope t, using treated libraries only.

**Axes and colours.** Horizontal: lane. Vertical: group. Fill: -log10 of the empirical p, capped (darker green = smaller p). Label: the p.

**How to read it.** Dark green means a gradient that is unlikely by chance. Pale means no evidence of a gradient.

**What to look for.** Groups that are dark in every lane. Groups that are dark here but have no hits in the grid (a weak spread-out response).

**What not to conclude.** There is no pass or fail cut for this statistic. With 14 groups, a few small p values are expected by chance; the table lists p without adjustment.

**If you see this.** Small p with no hits means a weak response spread over many sets. Report it as possible, not as a responder.

**Effects and confounders this figure can reveal.** Diffuse small effects across many sets, multiple testing across groups and lanes, and shared controls that make groups non-independent.

## Step check across groups that share controls (`step_check`)

**What it shows.** A step is the difference between a group's treated libraries and its control libraries. If two groups share the same control libraries, any quirk of those controls (a solvent, a well position, a plate pair) shifts both groups' steps in the same way, so the groups can look alike even though the treatments have nothing in common. This figure tests for that. For every pair of groups it correlates their steps across all gene sets (a Spearman rank correlation: +1 means the two groups rank the gene sets in the same order, 0 means no relation, -1 means opposite order). Pairs that share controls are red; pairs that do not share controls are grey.

**Axes and colours.** Each dot is one pair of groups. Horizontal: pairs that share control libraries (red) or do not (grey). Vertical: the correlation of the two groups' vectors across all gene sets. Black bar: the median of each set of dots. The first three panels are versions of the step, each a treated-minus-control difference per gene set: treated libraries at each plate's lowest dose minus the same plate's control; the same using each group's overall lowest dose; and all treated libraries minus control. The last panel is the gradient: the slope of the score across the treated doses, using treated libraries only, so no control library enters it. Example for one gene set: control 0.0 and treated libraries 0.5, 0.5, 0.6, 0.6 at four rising doses give a big step (about 0.55) and a flat gradient (about 0).

**How to read it.** Look at the step panels first. If the red dots sit clearly above the grey dots, groups that share controls look alike in their steps. Then look at the gradient panel: if red and grey sit at the same height there, the similarity came from the shared controls, not from how the groups respond to dose. Example: red dots near 0.6 in a step panel and near 0 in the gradient panel mean the controls, not the treatments, are making the groups look alike.

**What to look for.** A clear gap between red and grey in the step panels, and no gap in the gradient panel. That pattern is the signature of shared controls driving the step. Also note how many red dots there are: with only a few pairs the medians are rough.

**What not to conclude.** Pairs are not independent (the same group appears in many pairs; gene sets overlap), so the p-values in the table are descriptive. A similar step does not mean a group has no real effect, and a similar gradient between two groups does not by itself mean they act alike.

**If you see this.** Use treated-only gradients when comparing groups, and do not compare steps across groups.

**Effects and confounders this figure can reveal.** Shared controls (non-independence), control well position (all controls in one row), carrier, and plate pair or sequencing lane (a block is often the same plates run in the same lane).

## Correlation between groups, step (all treated libraries) (`heatmap_step_all_treated`)

**What it shows.** The same idea as the step check, shown for every pair at once. Each cell is the correlation between two groups of the step vector (treated minus same-plate control, averaged over all treated libraries on a plate).

**Axes and colours.** Rows and columns: groups, ordered by similarity (the trees show the clustering). Cell colour: Spearman correlation, red positive, blue negative. Coloured strips: control block and vehicle (carrier).

**How to read it.** Bright red squares along the diagonal between neighbours with the same block colour mean groups sharing controls move together. Red spread across different blocks means a general effect common to many groups.

**What to look for.** Strongly red pairs with the same block colour (shared controls). Broad red areas that cross blocks (for example, a shared well position or batch). Groups with negative values.

**What not to conclude.** Gene sets overlap, so correlations between gene-set scores run higher than for independent features. Do not read a single value as a statistic.

**If you see this.** Block squares mean the step belongs to the controls. Broad cross-block red means look for a design cause such as controls all in one well row.

**Effects and confounders this figure can reveal.** A block is a bundle of confounders: shared controls, the same plate pair, often the same sequencing lane. A common control-position effect shows as broad correlation across blocks. Overlapping gene sets inflate correlations.

## Correlation between groups, step (lowest dose) (`heatmap_step_lowest`)

**What it shows.** The same heatmap using only the lowest treated dose against its same-plate control.

**Axes and colours.** As for the previous heatmap.

**How to read it.** Read exactly as above. This version uses fewer libraries per group (usually three), so it is noisier.

**What to look for.** Whether the block structure from the all-treated version is still visible.

**What not to conclude.** A weaker pattern here than in the all-treated version can simply reflect fewer libraries.

**If you see this.** If the pattern holds in both versions it is not a one-library artefact.

**Effects and confounders this figure can reveal.** Same as above, with fewer libraries per group, so noise is higher.

## Correlation between groups, step (group's overall lowest dose) (`heatmap_step_lowest_group_min`)

**What it shows.** The same heatmap using each group's overall lowest treated dose (only on plates where that dose exists) against its same-plate control. The previous heatmap uses the lowest dose present on each plate.

**Axes and colours.** As for the previous heatmap.

**How to read it.** Read exactly as above. This version uses fewer libraries per group (usually three), so it is noisier.

**What to look for.** Whether the block structure from the all-treated version is still visible.

**What not to conclude.** A weaker pattern here than in the all-treated version can simply reflect fewer libraries.

**If you see this.** If the pattern holds in both versions it is not a one-library artefact.

**Effects and confounders this figure can reveal.** Same as above, with fewer libraries per group, so noise is higher.

## Correlation between groups, treated-only gradient (`heatmap_gradient_treated_only`)

**What it shows.** The same heatmap for the gradient (slope across treated doses, no controls). This is the vector meant to be free of the control step.

**Axes and colours.** As for the previous heatmaps.

**How to read it.** If shared controls were driving the similarity, it should disappear here. Near-white cells mean the gradients of the two groups are unrelated.

**What to look for.** A pale off-diagonal. Any red square that remains is a similarity between gradients, not just controls.

**What not to conclude.** Weak gradients are noisy, so low correlations are expected even if two groups do share biology.

**If you see this.** Remaining red squares are worth a closer look as possible real shared responses.

**Effects and confounders this figure can reveal.** Within-block similarity here would be real shared biology or a remaining design artefact; gene-set overlap still inflates correlations.

## Variance partition (`variance_partition`)

**What it shows.** For a random sample of genes, how much of each gene's variation across libraries is explained by group, plate, vehicle, control status, and what is left over (residual).

**Axes and colours.** Horizontal: factor. Vertical: share of that gene's variance (0 to 1). Each violin shows the spread over genes; the box inside marks the median and quartiles.

**How to read it.** A violin near zero means the factor explains little for most genes. The residual is the variation that none of the factors explain (biological and technical variation within a group).

**What to look for.** Plate near zero (a small batch effect). Group larger than the other factors (chemicals differ). A large residual (most variation is within groups).

**What not to conclude.** Vehicle is nested in control block for some groups, so its share and the others' cannot be cleanly separated. A small plate share in the median does not rule out strong plate effects for a few genes.

**If you see this.** A large plate share means batch adjustment matters more. The method used (variancePartition or lme4) is printed in the subtitle.

**Effects and confounders this figure can reveal.** Nested factors cannot be separated (carrier inside block; block inside plate pair or lane). Unmodelled biology such as stage or animal condition ends up in the residual.

## fgsea against GSVA plus limma (`fgsea_vs_limma`)

**What it shows.** A sensitivity check. For each group, the number of gene sets called by fgsea (a gene-label permutation test) against the number called by GSVA plus limma on the treated-only gradient.

**Axes and colours.** Horizontal: GSVA + limma hits plus 1 (log scale). Vertical: fgsea hits plus 1 (log scale). Each point is a group. The grey line is equal counts.

**How to read it.** Points near the line agree. Points high above the line mean fgsea finds many more gene sets.

**What to look for.** Groups far above the line, especially ones the shuffle null calls flat.

**What not to conclude.** More hits is not better. fgsea permutes gene labels and ignores the correlation between genes, so it tends to find too many.

**If you see this.** Many fgsea hits in a group with no GSVA hits means fgsea is too optimistic there. Do not use it as a confirmation.

**Effects and confounders this figure can reveal.** Gene-gene correlation (which fgsea ignores) inflates hit counts; gene-set overlap; ties in the ranked statistic.

## Two global tests of a dose gradient (`globaltest_vs_project`)

**What it shows.** Each group's evidence for a dose gradient from two different tests. The Goeman global test uses all genes (adjusting for plate). The project statistic uses gene-set scores and a shuffle null.

**Axes and colours.** Horizontal: -log10 p of the project statistic. Vertical: -log10 p of the Goeman global test. Each point is a group. Dashed lines: p = 0.05.

**How to read it.** Points in the top right are significant by both tests. Points in the top left or bottom right are significant by only one.

**What to look for.** Groups in the top right (agreement). Groups in only one corner (the tests ask different questions).

**What not to conclude.** Disagreement is not an error. The global test asks whether genes jointly change with dose; the set-level statistic asks whether gene-set scores do. Neither has a pre-set cut.

**If you see this.** A group significant in only one test means say which test and why you think it differs, and check with the leave-top-genes-out table.

**Effects and confounders this figure can reveal.** Different weighting of genes (an unstandardised global test is dominated by high-variance genes), non-directional versus set-level coordination, and sets versus all genes.

## Calibration of the status rule by simulation (`calibration`)

**What it shows.** How often the pass, borderline or fails status appears for simulated groups with no effect and with a planted effect, using the dataset's own gene means and dispersions.

**Axes and colours.** Horizontal: planted effect size (log fold change per tenfold dose step; 0 means no effect). Vertical: share of simulations. Colour: status.

**How to read it.** At effect 0 the green share is the false-positive rate of the rule, and it should be near or below 5%. As the planted effect grows, the green share is the power, the chance of detecting a real effect.

**What to look for.** A false-positive rate near 5%. The effect size at which the green share passes about 50% to 80% (the approximate detection limit).

**What not to conclude.** The numbers depend on the simulation's settings (library numbers, how many gene sets carry the effect, no step, no correlation structure beyond gene sets). They do not guarantee detection in your data.

**If you see this.** A high false-positive rate means do not trust passes in this pipeline. Low power at plausible effect sizes means interpret red tiles as "too weak to see".

**Effects and confounders this figure can reveal.** The simulation leaves out shared controls, plate pairs and lanes, correlation beyond gene sets and hidden biology; real data can be harder.

## Five global tests of a dose gradient (`investigation_global_tests`)

**What it shows.** For each group, five p-values side by side: the set-level project statistic, a gene-level version of the same statistic, and the Goeman global test (asymptotic, and calibrated against shuffled doses).

**Axes and colours.** Horizontal: test. Vertical: group, ordered by the set-level statistic. Fill: -log10 p; label: the p.

**How to read it.** Rows with the same shade across tests agree. A row that is dark in some columns and pale in others shows how the answer depends on the question and the calibration.

**What to look for.** Whether the gene-level statistic agrees with the set-level one (the signal is at gene level) or with neither (the signal needs gene-set aggregation). Whether Goeman's shuffle-calibrated p differs from its asymptotic p (a calibration issue).

**What not to conclude.** No test is the truth. Agreement among several tests with different assumptions is stronger than any one.

**If you see this.** A group that is significant only by the set-level statistic means coordinated small changes within gene sets, not large gene-level changes.

**Effects and confounders this figure can reveal.** Gene weighting (standardised or not), dependence on the control libraries (hits with controls versus treated-only), a few genes versus many, and calibration of the p-value.

