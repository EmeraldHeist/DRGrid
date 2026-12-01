# Glossary (plain wording)

**Experiment words**
- **Library:** one sequenced sample. In your files it is **one column of the count matrix** and **one row of the library table**; the two files are matched by the library id. An experiment with 294 sequenced samples has 294 libraries, and that includes control samples. Example: if chemical A was tested at 7 doses on 3 plates with one sample per dose per plate, it has 21 treated libraries, plus its control libraries.
- **Group:** the chemical or treatment a library belongs to.
- **Dose:** the concentration or amount applied. Controls have dose 0.
- **Plate (or batch):** the physical unit a set of libraries was prepared on. Plate effects can mimic or hide a dose effect, so plate is always in the models.
- **Control block:** groups that share the same control libraries. Shared controls make their results correlated.
- **Carrier or vehicle:** the solvent a chemical is dissolved in. If a solvent is used only by some groups, solvent and group cannot be separated.
- **Step:** the difference between control libraries and treated libraries. It may come from the chemical, the solvent, well position or timing, so it is not attributable to the chemical on its own.
- **Gradient:** the slope of expression across the treated doses only. Only dose varies within it, so it is the safer estimate of a dose response.

**Analysis words**
- **Gene set:** a list of genes with a shared function or pathway.
- **GSVA:** a method that turns one library's genes into one score per gene set.
- **limma:** a standard method for fitting models to expression data with moderated (more stable) variance estimates.
- **L1 / L2:** the two fitted models, linear (plate + dose) and linear plus curved (plate + dose + dose²).
- **Hit:** a gene set whose dose effect has a Benjamini–Hochberg q-value below the chosen false-discovery level (default 0.05) on L1 or L2.
- **Lane:** one recipe for processing the same counts (count scale, filter, normalisation, scope).
- **TMM, VST:** two normalisations. TMM (trimmed mean of M-values) rescales libraries by composition; VST (variance-stabilising transform) from DESeq2 stabilises variance across the expression range.
- **Shuffle null:** the same analysis after scrambling dose labels within plate. It shows how many hits chance gives in this design.
- **Empirical p:** (1 + number of shuffles at least as extreme as the real data) / (number of shuffles + 1). It is never zero.
- **Pass, borderline, fails:** a group's status in a lane against its own null, by the configured cuts.
- **Adaptive shuffling:** stopping the shuffles early once the answer is clearly in one zone.
- **Treated-only model:** the same analysis using treated libraries alone (controls excluded).
- **Leave one plate out:** repeating the analysis with each plate removed in turn; a response that depends on one plate is less trustworthy.
- **Minimum detectable slope:** the smallest gradient the design could detect with the chosen power (default 80%) and alpha (0.05).
- **Global statistic:** a summary of whether a group shows any gradient at all, without counting hits.
- **Flag (OK / REVIEW / STOP):** a prompt, not a gate: the rule is printed beside it, and you decide.
- **Post hoc:** a rule chosen after seeing results. Its error rates are above their nominal level, so list it as such.
