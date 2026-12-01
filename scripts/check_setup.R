# Check R and package versions without installing anything:  Rscript scripts/check_setup.R
this <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); root <- normalizePath(file.path(dirname(this), ".."))
source(file.path(root, "R", "init.R")); invisible(drg_check_setup())
