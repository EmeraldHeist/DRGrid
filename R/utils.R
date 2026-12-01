# drgrid: utilities -------------------------------------------------------
# Small helpers used by every module: logging, flags, hashing, file checks.

#' Print a timestamped message to the console and to the run log
#' @param ... text pieces pasted together
drg_log <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", paste0(..., collapse = ""))
  message(msg)
  lf <- getOption("drgrid.logfile")
  if (!is.null(lf)) cat(msg, "\n", file = lf, append = TRUE)
  invisible(msg)
}

#' Make one "flag" row. A flag is a prompt for the analyst, not a gate.
#' @param check short name of the check
#' @param status one of OK, REVIEW, STOP
#' @param rule the rule that produced the status, in plain words (printed in the report)
#' @param detail what was found
drg_flag <- function(check, status = c("OK", "REVIEW", "STOP"), rule, detail) {
  status <- match.arg(status)
  data.table::data.table(check = check, status = status, rule = rule, detail = detail)
}

#' Combine flag tables
drg_bind_flags <- function(...) {
  x <- unlist(lapply(list(...), function(z) if (data.table::is.data.table(z)) list(z) else z), recursive = FALSE)
  data.table::rbindlist(x, use.names = TRUE, fill = TRUE)
}

#' Create a directory if needed and return its path
drg_dir <- function(...) {
  p <- file.path(...)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

#' md5 of an R object (used as a cache key)
drg_hash <- function(x) {
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f))
  saveRDS(x, f, version = 2)
  unname(tools::md5sum(f))
}

#' SHA-256 of a file (macOS shasum or Linux sha256sum), falling back to md5
drg_sha256 <- function(path) {
  out <- tryCatch(system2("shasum", c("-a", "256", shQuote(path)), stdout = TRUE, stderr = FALSE), error = function(e) NULL)
  if (is.null(out) || !length(out)) {
    out <- tryCatch(system2("sha256sum", shQuote(path), stdout = TRUE, stderr = FALSE), error = function(e) NULL)
  }
  if (is.null(out) || !length(out)) return(paste0("md5:", unname(tools::md5sum(path))))
  strsplit(out[1], " ")[[1]][1]
}

#' Percent label
drg_pct <- function(x, digits = 1) sprintf(paste0("%.", digits, "f%%"), 100 * x)

#' Run a code block, store its result under a cache key in the run folder, and reuse it next time
#' @param cache_dir folder for cached .rds files
#' @param key a short text key
#' @param hash md5 of everything the result depends on
#' @param expr code to evaluate when no valid cache exists
drg_cached <- function(cache_dir, key, hash, expr) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(cache_dir, paste0(key, ".rds"))
  if (file.exists(f)) {
    old <- readRDS(f)
    if (identical(old$hash, hash)) {
      drg_log("cache hit: ", key)
      return(old$value)
    }
  }
  drg_log("computing: ", key)
  value <- eval.parent(substitute(expr))
  saveRDS(list(hash = hash, value = value), f)
  value
}

#' BH adjust ignoring NA
drg_bh <- function(p) {
  q <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  q[ok] <- p.adjust(p[ok], method = "BH")
  q
}

#' Save a ggplot as PNG (and a small caption text file next to it)
#' @param p ggplot object
#' @param path_stem output path without extension
#' @param caption plain-wording caption saved to <stem>.caption.txt
drg_save_plot <- function(p, path_stem, caption = "", width = 8, height = 5) {
  ggplot2::ggsave(paste0(path_stem, ".png"), p, width = width, height = height, dpi = 150)
  if (requireNamespace("svglite", quietly = TRUE)) try(ggplot2::ggsave(paste0(path_stem, ".svg"), p, width = width, height = height), silent = TRUE)
  if (nzchar(caption)) writeLines(caption, paste0(path_stem, ".caption.txt"))
  invisible(paste0(path_stem, ".png"))
}

#' A consistent plot theme
drg_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(face = "bold"),
                   legend.position = "bottom")
}

# status colours used by every figure and the report
drg_status_colors <- c(OK = "#2e7d4f", REVIEW = "#c98a00", STOP = "#b3261e",
                       pass = "#2e7d4f", borderline = "#c98a00", fails = "#b3261e", `not run` = "#9a9a94")
