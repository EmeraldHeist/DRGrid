test_that("setup check runs and reports required packages", {
  chk <- drg_check_setup(quiet = TRUE)
  expect_true(is.list(chk)); expect_true(is.logical(chk$ok)); expect_true("limma" %in% drg_required_packages())
})

test_that("init scaffolds a project and refuses to overwrite", {
  tmpl <- file.path(.test_root, "config", "config_template.yml"); skip_if_not(file.exists(tmpl))
  d <- file.path(tempfile(), "proj")
  suppressMessages(capture.output(drg_init_project(d, template = tmpl)))
  expect_true(file.exists(file.path(d, "config.yml"))); expect_true(file.exists(file.path(d, "data", "README.txt")))
  expect_error(drg_init_project(d, template = tmpl), "not empty")
  y <- yaml::read_yaml(file.path(d, "config.yml")); expect_true(length(y$lanes) >= 3); expect_equal(y$input$counts, "data/counts.tsv")
})

test_that("a missing input file gives a plain message", {
  cfgp <- tempfile(fileext = ".yml"); yaml::write_yaml(list(input = list(counts = "nope.tsv", metadata = "nope2.tsv", gene_sets = "nope3.gmt")), cfgp)
  expect_error(drg_load_config(cfgp), "file not found")
})
