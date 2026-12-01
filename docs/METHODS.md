# Methods

The citations below are given from memory: check them against the originals before you cite them.

## Scores and models
Each lane turns counts into a log-scale matrix, then **GSVA** (Hanzelmann, Castelo, Guinney 2013) gives one score per library per gene set. For each group, treated libraries and their block's controls are modelled with **limma** (Ritchie et al. 2015) with empirical-Bayes moderation (Smyth 2004): L1 = plate + x, L2 = plate + x + x^2, where x = log10(1 + dose / lowest treated dose) and controls have x = 0. A set counts as a hit if its BH q-value is below `fdr` on L1 or L2 ("either"). The gradient-only model uses treated libraries.

## Shuffle null
Controls stay at dose 0; treated doses are permuted within plate, and the dose coordinate is recomputed. The statistic (either-hit count, or the global statistic) is recomputed on each shuffle. Empirical p = (1 + number of shuffles at least as extreme) / (B + 1), so a permutation p is never zero (Phipson and Smyth 2010). **Status:** pass = real above the null 95th percentile and p <= `cut_pass`; borderline = p above `cut_pass` up to `cut_borderline`; otherwise fails. These are the default cuts. They were set in the example analysis after seeing results there, so treat them as starting values, not standards; change them in the configuration if your question calls for it.

## Fast permutation engine
With plate fixed and only the dose labels permuted, the scores are projected off the plate columns once (Frisch-Waugh-Lovell). Each shuffle then needs only a small matrix product for the slopes, residual variances, the prior (limma's `squeezeVar`) and BH. The moderated t and joint F are the same quantities limma reports. On the example dataset the fast engine gave identical per-shuffle counts to the exact limma path ([validation](VALIDATION.md)). The exact engine remains the reference.

## Adaptive shuffling
After each block, the exact binomial (Clopper-Pearson) interval for the exceedance probability is converted to an interval for the empirical p. If the interval lies wholly inside one zone and at least `B_min` shuffles have run, shuffling stops. The alternative rule stops when `h` shuffles at least as extreme have been seen (Besag and Clifford 1991). The null 95th percentile used in the status is computed on the shuffles actually run. Because shuffle k always uses seed `seed_base + k`, a stopped run is a prefix of the full run.

## Global gradient statistic
Mean over sets of the squared moderated slope t from the treated-only linear model. Its null is the same within-plate shuffle. It is a project-built statistic and has no cut.

## Step check
Step vector per group = score of the lowest treated dose minus the same-plate control, averaged over plates. Three definitions are computed: the lowest dose present on each plate, the group's overall lowest dose (only plates where it exists), and all treated libraries on the plate. Spearman correlations of the vectors between all pairs of groups are compared for pairs that share controls and pairs that do not, and against 10,000 random draws of the same number of pairs. The same comparison is made for treated-only slopes as a contrast.

## Count audit
Assigned counts per library are compared with raw read pairs (if given) and with a reference count total (if given). A median ratio far from 1 with a small spread points to a uniform scale difference, for example both reads of a pair counted.

## Minimum detectable slope
For each group, the smallest slope (in residual SDs per unit of x) detectable with the chosen power and alpha, from the actual design after removing plate: (t_{1-alpha/2, df} + t_{power, df}) / sqrt(Sxx).

## Optional modules
**Heatmaps (ComplexHeatmap).** Spearman correlation between groups of the step vectors and of the treated-only gradients, with control block and vehicle annotations.
**Variance partition.** For 1,000 random genes, a random-effects model `expression ~ (1|group) + (1|plate) + (1|vehicle) + (1|control status)` and each component's share of the variance (Hoffman and Schadt 2016, from memory). variancePartition is used when it runs; with lme4 2.0.1 it fails here, so the same model is fitted with lme4 directly. Carrier is nested in control block for some groups, so shares are descriptive.
**Global test (globaltest).** Goeman's global test of association between the dose coordinate and the expression of all genes (or of the genes in a set), with plate as a covariate, linear model, treated libraries only (Goeman et al. 2004, from memory). It is non-directional and asks a different question from the gene-set hit count.
**fgsea.** Preranked gene-set test on the moderated t of the treated-only gradient, with the multilevel permutation procedure (Korotkevich et al., from memory). Permutes gene labels, so it ignores correlation between genes and can be optimistic.
**sva.** `num.sv` (Leek method) on the group's libraries given the plate-plus-dose model, then the first surrogate variable's R2 with plate and with dose (Leek and Storey 2007, from memory). It can absorb real effects.
**Simulation calibration.** Per-gene means and fitted dispersions from the dataset (DESeq2), library depths resampled from the dataset's size factors, three plates times seven doses plus one control per plate, negative binomial counts. For a planted effect beta, genes of ten random gene sets (20 to 150 genes) are multiplied by exp(sign * beta * log10(dose / lowest dose)), with a random sign per set and no step at the lowest dose. The whole pipeline (per-group TMM lane, gene-set scores, limma, adaptive fast null) is run on each simulated group and the status counted. At beta = 0 the share called "pass" is the false-positive rate of the rule.

## Limits
GSVA and limma scores are not independent of the gene sets chosen. The shuffle null keeps the plate structure but not the shared controls' dependence between groups. Lanes are a chosen list, not all possible processing choices. Nothing here shows mechanism.

## References (from memory; verify)
Smyth GK 2004 Stat Appl Genet Mol Biol 3:3. Ritchie ME et al. 2015 Nucleic Acids Res 43:e47. Hanzelmann S et al. 2013 BMC Bioinformatics 14:7. Love MI et al. 2014 Genome Biol 15:550. Robinson MD, Oshlack A 2010 Genome Biol 11:R25. Phipson B, Smyth GK 2010 Stat Appl Genet Mol Biol 9:39. Besag J, Clifford P 1991 Biometrika 78:301. Clopper CJ, Pearson ES 1934 Biometrika 26:404. Frisch R, Waugh FV 1933 Econometrica 1:387. Lovell MC 1963 J Am Stat Assoc 58:993. Wu D et al. 2010 Bioinformatics 26:2176 (roast). Wu D, Smyth GK 2012 Nucleic Acids Res 40:e133 (camera).
