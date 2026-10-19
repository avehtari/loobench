#!/usr/bin/env Rscript
## schema_census.R --- list the arms with per-rep files whose columns
## differ from the columns that the code writes. Read-only.
##
## For each `<root>/<cell>/S<S>[_<tag>]/` with per-rep files: the methods
## come from the arm's `_sweep_manifest.json` (fallback: the matching
## `inst/manifest/sweeps.csv` row); the expected columns are
## `schema_for(methods)`. A rep is "old" when a required column is
## missing or when it has a column the current code does not write.
## Output: one row per arm, with the cost of re-running the old reps
## (`est_worker_h` of the manifest row times the old fraction).
##
##   Rscript exec/schema_census.R [--root refs_loobench] [--out logs/schema_census.csv]

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
ROOT <- arg("--root", "refs_loobench")
OUT  <- arg("--out", file.path("logs", "schema_census.csv"))

options(loobench.root = ".")
suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
man <- utils::read.csv(file.path("inst", "manifest", "sweeps.csv"), stringsAsFactors = FALSE)

methods_of <- function(arm_dir, cell, S, tag) {
  j <- file.path(arm_dir, "_sweep_manifest.json")
  if (file.exists(j)) {
    m <- tryCatch(jsonlite::fromJSON(j), error = function(e) NULL)
    if (!is.null(m$methods)) return(list(ids = unlist(m$methods), src = "json"))
  }
  r <- man[man$cell == cell & man$S == S & man$tag == tag, , drop = FALSE]
  if (nrow(r) == 1L) return(list(ids = strsplit(r$methods, ";")[[1]], src = "manifest"))
  list(ids = character(0), src = "none")
}

rows <- list()
cells <- list.dirs(ROOT, recursive = FALSE, full.names = TRUE)
cells <- cells[!startsWith(basename(cells), "_")]
for (cd in cells) for (ad in list.dirs(cd, recursive = FALSE, full.names = TRUE)) {
  f <- list.files(ad, pattern = "_rep[0-9]+\\.rds$", full.names = TRUE)
  if (!length(f)) next
  cell <- basename(cd)
  arm <- basename(ad)
  S <- as.integer(sub("^S([0-9]+).*$", "\\1", arm))
  tag <- if (grepl("_", arm)) sub("^S[0-9]+_", "", arm) else ""
  mo <- methods_of(ad, cell, S, tag)
  need <- if (length(mo$ids)) tryCatch(schema_for(mo$ids), error = function(e) character(0)) else character(0)
  per <- lapply(f, function(p) {
    nm <- tryCatch(names(readRDS(p)), error = function(e) NULL)
    if (is.null(nm)) return(c(old = 1L, miss = NA_integer_, extra = NA_integer_, bad = 1L))
    miss <- setdiff(need, nm)
    extra <- setdiff(nm, need)
    c(old = as.integer(length(miss) > 0L || length(extra) > 0L),
      miss = length(miss), extra = length(extra), bad = 0L)
  })
  per <- do.call(rbind, per)
  ## the column names that differ, from the first old rep
  i_old <- which(per[, "old"] == 1L & per[, "bad"] == 0L)
  what <- if (length(i_old)) {
    nm <- names(readRDS(f[i_old[1]]))
    m <- setdiff(need, nm)
    x <- setdiff(nm, need)
    paste(c(if (length(m)) paste0("-", m), if (length(x)) paste0("+", x)), collapse = " ")
  } else ""
  r <- man[man$cell == cell & man$S == S & man$tag == tag, , drop = FALSE]
  h <- if (nrow(r) == 1L) as.numeric(r$est_worker_h) else NA_real_
  n_old <- sum(per[, "old"])
  rows[[length(rows) + 1L]] <- data.frame(
    cell = cell, arm = arm, methods_src = mo$src, n_reps = length(f), n_old = n_old,
    n_unreadable = sum(per[, "bad"]), est_worker_h = h,
    rerun_h = if (is.finite(h)) h * n_old / length(f) else NA_real_,
    diff_cols = substr(what, 1L, 300L), stringsAsFactors = FALSE)
}
tab <- do.call(rbind, rows)
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(tab, OUT, row.names = FALSE)
old <- tab[tab$n_old > 0, , drop = FALSE]
cat(sprintf("arms %d, arms with old reps %d, old reps %d, re-run cost %.0f worker-h\n",
            nrow(tab), nrow(old), sum(tab$n_old), sum(old$rerun_h, na.rm = TRUE)))
for (i in seq_len(nrow(old)))
  cat(sprintf("%-22s %-12s %3d/%3d old  %6.1f h  %s\n", old$cell[i], old$arm[i], old$n_old[i],
              old$n_reps[i], old$rerun_h[i], substr(old$diff_cols[i], 1L, 120L)))
