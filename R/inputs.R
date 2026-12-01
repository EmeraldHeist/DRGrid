# drgrid: reading and validating inputs -----------------------------------

.std_cols <- c("library", "group", "dose", "plate", "is_control", "block", "vehicle", "well", "raw_reads", "reference_total")

.as_logical <- function(x) {
  if (is.logical(x)) return(x)
  y <- tolower(trimws(as.character(x)))
  y %in% c("true", "t", "1", "yes", "control", "ctrl")
}

#' Read the expression matrix (genes x libraries)
drg_read_counts <- function(cfg) {
  p <- cfg$input$counts
  if (identical(cfg$input$counts_format, "rds")) {
    x <- readRDS(p)
    if (is.list(x) && !is.matrix(x) && !is.data.frame(x)) {
      nm <- cfg$input$counts_object
      if (is.null(nm) || !nm %in% names(x)) stop("counts rds is a list; set input$counts_object to one of: ", paste(names(x), collapse = ", "))
      x <- x[[nm]]
    }
    x <- as.matrix(x)
  } else {
    d <- data.table::fread(p, data.table = FALSE)
    rn <- d[[1]]; d <- d[, -1, drop = FALSE]
    x <- as.matrix(d); rownames(x) <- rn
  }
  if (anyDuplicated(rownames(x))) stop("duplicate gene identifiers in the expression matrix")
  storage.mode(x) <- "double"
  x
}

#' Read the library table and rename its columns to the standard names
drg_read_metadata <- function(cfg) {
  p <- cfg$input$metadata
  if (identical(cfg$input$metadata_format, "rds")) {
    m <- readRDS(p)
    if (is.list(m) && !is.data.frame(m)) m <- m[[cfg$input$metadata_object]]
    m <- data.table::as.data.table(m)
  } else m <- data.table::fread(p)
  cm <- cfg$input$columns
  out <- data.table::data.table(row = seq_len(nrow(m)))
  for (s in .std_cols) {
    src <- cm[[s]]
    out[[s]] <- if (!is.null(src) && src %in% names(m)) m[[src]] else NA
  }
  out$row <- NULL
  out[, library := as.character(library)]
  out[, is_control := .as_logical(is_control)]
  out[, dose := suppressWarnings(as.numeric(dose))]
  out[, plate := as.character(plate)]
  out[, group := as.character(group)]
  out[, block := as.character(block)]
  out[, vehicle := as.character(vehicle)]
  out[, well := as.character(well)]
  out[, raw_reads := suppressWarnings(as.numeric(raw_reads))]
  out[, reference_total := suppressWarnings(as.numeric(reference_total))]
  out[is_control == TRUE, group := cfg$input$control_label]
  out
}

#' Read gene sets as a named list of gene identifiers
drg_read_gene_sets <- function(cfg) {
  p <- cfg$input$gene_sets
  if (identical(cfg$input$gene_sets_format, "gmt")) {
    ln <- strsplit(readLines(p), "\t")
    sets <- setNames(lapply(ln, function(z) z[-(1:2)]), vapply(ln, `[`, "", 1))
  } else sets <- readRDS(p)
  lapply(sets, function(z) unique(as.character(z)))
}

#' Read everything and build the data object used by all modules
#' @return list(counts, meta, sets, groups, validation)
drg_read_inputs <- function(cfg) {
  drg_log("reading inputs")
  counts <- drg_read_counts(cfg)
  meta <- drg_read_metadata(cfg)
  sets <- drg_read_gene_sets(cfg)
  val <- list()
  common <- intersect(colnames(counts), meta$library)
  if (!length(common)) stop("no library ids in common between the expression matrix and the metadata")
  val$libraries_in_matrix_not_in_meta <- setdiff(colnames(counts), meta$library)
  val$libraries_in_meta_not_in_matrix <- setdiff(meta$library, colnames(counts))
  if (anyDuplicated(meta$library)) stop("duplicate library ids in the metadata")
  meta <- meta[match(common, library)]
  counts <- counts[, meta$library, drop = FALSE]
  trt <- meta[is_control == FALSE]
  if (!nrow(trt)) stop("no treated libraries (is_control == FALSE)")
  groups <- list()
  for (g in unique(trt$group)) {
    tg <- trt[group == g]
    b <- unique(tg$block); b <- b[!is.na(b)]
    if (length(b) > 1L) stop("group ", g, " has more than one control block: ", paste(b, collapse = ", "))
    ctrl <- if (length(b) == 1L) meta[is_control == TRUE & block == b] else meta[is_control == TRUE]
    groups[[g]] <- list(group = g, block = if (length(b)) b else NA_character_,
                        treated = tg$library, controls = ctrl$library)
  }
  val$n_genes <- nrow(counts); val$n_libraries <- ncol(counts)
  val$n_treated <- nrow(trt); val$n_controls <- sum(meta$is_control)
  val$n_groups <- length(groups); val$n_sets <- length(sets)
  val$input_files <- c(counts = cfg$input$counts, metadata = cfg$input$metadata, gene_sets = cfg$input$gene_sets)
  val$sha256 <- vapply(val$input_files, drg_sha256, "")
  list(counts = counts, meta = meta, sets = sets, groups = groups, validation = val)
}

#' Rows of the library table for one group in the standard order: treated first, then controls
#' @return data.table with library, dose, plate, treated, plate_f and the dose coordinate x
drg_group_frame <- function(dat, g, treated_only = FALSE, dose_coding = "log10_rel_min") {
  gr <- dat$groups[[g]]
  ids <- if (treated_only) gr$treated else c(gr$treated, gr$controls)
  q <- data.table::copy(dat$meta[match(ids, library)])
  q[, treated := seq_len(.N) <= length(gr$treated)]
  pos <- q$dose[q$treated & q$dose > 0]
  md <- if (length(pos)) min(pos) else NA_real_
  q[, x := log10(1 + dose / md)]
  q[, plate_f := factor(plate)]
  attr(q, "min_dose") <- md
  q
}
