# drgrid: configuration ---------------------------------------------------
# One YAML file describes a run. Defaults live here; every default is editable.

drg_defaults <- function() {
  list(
    project = list(name = "drgrid_run", output_dir = "runs", seed_base = 12345L,
                   notes = ""),
    input = list(
      counts = NULL, counts_format = "tsv", counts_object = NULL,
      value_type = "counts",              # counts | log (log skips count checks and count-scale lanes)
      metadata = NULL, metadata_format = "tsv", metadata_object = NULL,
      columns = list(library = "library", group = "group", dose = "dose", plate = "plate",
                     is_control = "is_control", block = "block", vehicle = "vehicle",
                     well = "well", raw_reads = "raw_reads", reference_total = "reference_total"),
      control_label = "CONTROL",
      gene_sets = NULL, gene_sets_format = "rds"   # rds (named list) | gmt
    ),
    design = list(fdr = 0.05, min_set_size = 5L, max_set_size = 500L,
                  power = 0.80, alpha = 0.05),
    flags = list(
      depth_mad_z = 3.5,                  # library depth outlier: |robust z| above this
      assigned_over_raw_review = 1.0,     # assigned counts / raw reads above this -> REVIEW
      assigned_over_raw_stop_fraction = 0.5,  # if more than this fraction of libraries exceed it -> STOP
      scale_ratio_review = c(0.9, 1.1),   # median ratio to reference counts outside this -> REVIEW
      size_factor_ratio_review = 10,      # max/min DESeq2 size factor above this -> REVIEW
      zero_fraction_review = 0.6,         # library zero fraction above this -> REVIEW
      min_libs_per_cell_review = 1L,      # design cell with fewer libraries than this -> REVIEW
      control_well_confound_review = TRUE
    ),
    lanes = list(),
    gsva = list(minSize = 5L, maxSize = 500L, kcdf = "Gaussian"),
    nulls = list(
      engine = "limma",                   # limma (exact) | fast
      adaptive = TRUE,
      B_min = 100L, B_max = 1000L, block_size = 100L,
      ci_level = 0.99,                    # interval used for the zone-based stopping rule
      stopping = "zone",                  # zone | besag_clifford | none
      confirm_blocks = 1L,                # zone rule: the interval must stay in the same zone for this many consecutive blocks
      h = 20L,                            # Besag-Clifford: stop after h shuffles at least as extreme
      seed_base = NULL,                   # default: project$seed_base
      treated_only = FALSE,               # also run the shuffle null for the treated-only model (controls excluded), same lanes, groups and shuffled labels
      cut_pass = 0.05, cut_borderline = 0.10,
      cut_guard_margin = 0,               # if > 0, never stop early while p is within this distance of a cut (0.01 is a reasonable starting value; not validated)
      groups = "all"                      # "all" or a vector of group names
    ),
    tests = list(rotation = FALSE, global_stat = TRUE, step_check = TRUE),
    stability = list(enabled = FALSE, groups = NULL, plates = TRUE, plate_label_shuffle = TRUE, treated_only = FALSE,
                     B_max = 200L, lanes = NULL),
    report = list(title = "drgrid robustness report", author = "", render = TRUE, example_notes = NULL),   # optional YAML of worked readings per figure
    extras = list(
      enabled = FALSE, heatmap = TRUE,
      variance_partition = list(enabled = TRUE, n_genes = 1000L),
      fgsea = list(enabled = TRUE, lanes = NULL),
      globaltest = list(enabled = TRUE, lanes = NULL),
      sva = list(enabled = TRUE, lane = NULL),
      simulation = list(enabled = FALSE, n_null = 40L, n_alt = 20L, betas = c(0.15, 0.3), n_planted_sets = 10L, seed = 4242L)
    ),
    run = list(cores = 1L)
  )
}

#' Load and validate a run configuration
#' @param path path to a YAML file
#' @return a list with defaults filled in; paths are resolved relative to the YAML file
drg_load_config <- function(path) {
  stopifnot(file.exists(path))
  user <- yaml::read_yaml(path)
  cfg <- utils::modifyList(drg_defaults(), user, keep.null = TRUE)
  if (!is.null(user$lanes)) cfg$lanes <- user$lanes   # modifyList does not merge unnamed lists
  cfg$.config_path <- normalizePath(path)
  cfg$.base <- dirname(cfg$.config_path)
  res <- function(p) if (is.null(p)) NULL else if (grepl("^(/|~)", p)) path.expand(p) else normalizePath(file.path(cfg$.base, p), mustWork = FALSE)
  cfg$input$counts <- res(cfg$input$counts)
  cfg$input$metadata <- res(cfg$input$metadata)
  cfg$input$gene_sets <- res(cfg$input$gene_sets)
  cfg$project$output_dir <- res(cfg$project$output_dir)
  if (!is.null(cfg$report$example_notes)) cfg$report$example_notes <- res(cfg$report$example_notes)
  if (is.null(cfg$nulls$seed_base)) cfg$nulls$seed_base <- cfg$project$seed_base
  for (i in seq_along(cfg$lanes)) {
    l <- cfg$lanes[[i]]
    cfg$lanes[[i]] <- utils::modifyList(list(name = paste0("lane", i), scope = "pooled", count_scale = 1,
                                             filter = "pooled_count", filter_min_count = 10L, filter_min_libs = 20L,
                                             filter_before_norm = TRUE, norm = "deseq2_vst",
                                             saved_scores = NULL), l, keep.null = TRUE)
  }
  drg_validate_config(cfg)
  cfg
}

#' Check a configuration and stop with a plain message if something essential is missing
drg_validate_config <- function(cfg) {
  need <- c("counts", "metadata", "gene_sets")
  miss <- need[vapply(need, function(n) is.null(cfg$input[[n]]), logical(1))]
  if (length(miss)) stop("config: missing input path(s): ", paste(miss, collapse = ", "))
  for (n in need) if (!file.exists(cfg$input[[n]])) stop("config: file not found: ", cfg$input[[n]])
  if (!cfg$input$value_type %in% c("counts", "log")) stop("config: input$value_type must be counts or log")
  if (!cfg$nulls$engine %in% c("limma", "fast")) stop("config: nulls$engine must be limma or fast")
  if (!cfg$nulls$stopping %in% c("zone", "besag_clifford", "none")) stop("config: nulls$stopping must be zone, besag_clifford or none")
  nm <- vapply(cfg$lanes, function(l) l$name, "")
  if (anyDuplicated(nm)) stop("config: lane names must be unique")
  if (cfg$input$value_type == "log") {
    bad <- vapply(cfg$lanes, function(l) l$count_scale != 1 || l$norm != "none", logical(1))
    if (any(bad)) stop("config: log-scale input needs lanes with count_scale 1 and norm 'none'")
  }
  invisible(TRUE)
}

#' Write the configuration actually used next to the results
drg_write_config_copy <- function(cfg, dir) {
  out <- cfg[setdiff(names(cfg), c(".config_path", ".base"))]
  yaml::write_yaml(out, file.path(dir, "config_used.yml"))
  invisible(file.path(dir, "config_used.yml"))
}
