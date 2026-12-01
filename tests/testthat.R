# Run from the DRGrid folder:  Rscript tests/testthat.R
suppressPackageStartupMessages({library(testthat); library(data.table); library(limma); library(edgeR); library(DESeq2); library(GSVA); library(ggplot2); library(yaml)})
.test_root <- normalizePath(".")
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)
source("tests/testthat/helper-synth.R")
res <- as.data.frame(test_dir("tests/testthat", reporter = "summary", stop_on_failure = FALSE))
cat("\nTests: ", sum(res$nb), " run, ", sum(res$failed), " failed, ", sum(res$error), " errors\n", sep = "")
if (sum(res$failed) + sum(res$error) > 0) quit(status = 1)
