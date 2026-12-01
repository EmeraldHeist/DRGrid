# Writes docs/CITING.md and docs/references.bib from the citation() records of the installed R and packages.
# Run from the DRGrid folder:  Rscript scripts/make_citations.R
pk <- list(
  list("R", "the language and environment DRGrid runs in", NULL),
  list("limma", "linear models and moderated statistics for the dose tests", NULL),
  list("edgeR", "TMM normalisation, low-count filtering and CPM", NULL),
  list("DESeq2", "variance-stabilising transform and size factors", NULL),
  list("GSVA", "per-library gene-set scores", NULL),
  list("data.table", "fast tables", NULL), list("yaml", "reading configuration files", NULL),
  list("ggplot2", "figures", NULL), list("patchwork", "combining figures", NULL),
  list("rmarkdown", "the HTML report", NULL), list("knitr", "the HTML report", NULL), list("jsonlite", "run provenance files", NULL),
  list("testthat", "the test suite", NULL),
  list("ComplexHeatmap", "optional: step and gradient heatmaps", NULL), list("variancePartition", "optional: variance partition", NULL),
  list("lme4", "optional: mixed models for variance partition", NULL), list("fgsea", "optional: preranked gene-set test", NULL),
  list("globaltest", "optional: Goeman global test", NULL), list("sva", "optional: hidden-batch check", NULL))
txt <- c("# Credits and how to cite", "",
  "## Citing DRGrid", "", "See [`CITATION.cff`](../CITATION.cff) (GitHub's \"Cite this repository\" button uses it).", "",
  "## The example dataset", "",
  "The worked example uses a public experiment. If you use the example or its data, cite the paper and the data deposit:", "",
  "- Villeneuve DL, Blackwell BR, Bush K, Harrill J, Harris F, Hazemi M, Le M, Stacy E, Flynn KM. Transcriptomics-based points of departure for *Daphnia magna* exposed to 18 per- and polyfluoroalkyl substances. *Environmental Toxicology and Chemistry* 2025;44(9):2470-2484. doi:[10.1002/etc.5838](https://doi.org/10.1002/etc.5838). PubMed 38450772.",
  "- Data: Gene Expression Omnibus series [GSE245268](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245268); raw reads under BioProject PRJNA1018977. DRGrid does not redistribute these data (see [the example](../examples/villeneuve_pfas/README.md) for how to download them).", "",
  "The authors are not affiliated with DRGrid and have not endorsed it or reviewed the example analysis.", "",
  "## Software DRGrid builds on", "",
  "DRGrid stands on the following software. The citation text below comes from each package's own `citation()` record as installed when this file was written; please cite the ones you rely on. Bibliographic entries are in [`references.bib`](references.bib).", "",
  "| Software | Used for | Version when written |", "|---|---|---|")
bib <- character(); entries <- character()
for (p in pk) { nm <- p[[1]]
  ver <- if (nm == "R") paste(R.version$major, R.version$minor, sep = ".") else if (requireNamespace(nm, quietly = TRUE)) as.character(packageVersion(nm)) else "not installed"
  txt <- c(txt, sprintf("| %s | %s | %s |", nm, p[[2]], ver)) }
txt <- c(txt, "", "pandoc (https://pandoc.org) converts the report to HTML; it has no formal citation.", "")
for (p in pk) { nm <- p[[1]]; if (nm != "R" && !requireNamespace(nm, quietly = TRUE)) next
  ct <- if (nm == "R") citation() else citation(nm)
  entries <- c(entries, paste0("### ", nm), "", paste0("> ", gsub("\n", "\n> ", paste(format(ct, style = "text"), collapse = "\n\n> "))), "")
  bib <- c(bib, paste(toBibtex(ct), collapse = "\n"), "") }
txt <- c(txt, "## Citation text", "", entries,
  "## Statistical methods", "",
  "The statistical methods DRGrid implements (Benjamini-Hochberg false-discovery control, permutation p-values that are never zero, exact binomial intervals, sequential Monte Carlo stopping, the Frisch-Waugh-Lovell projection) are described with their original references in [METHODS.md](METHODS.md). Those references are given from memory there and should be checked before you cite them.")
writeLines(txt, "docs/CITING.md"); writeLines(bib, "docs/references.bib"); cat("wrote docs/CITING.md and docs/references.bib\n")
