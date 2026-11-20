## helper-audit.R --- the synthetic sweep tree that `test-audit.R` and
## `test-audit-report.R` both score.
##
## It is a helper file because both test files use it. testthat sources
## each test file in its own environment, so a top-level definition in
## one test file is not visible in another. testthat sources a
## `helper-*.R` file into the shared environment before the tests run.
##
## Everything here is synthetic. No fit, no CmdStan, no fixture. The
## frames are built from `schema_for()`, and they are written with the
## package's own path helpers (`resume_dir_for()`, `per_rep_path()`,
## `ij_sidecar_path()`), so a change of the naming convention breaks the
## tests instead of silently making them test nothing.
##
## The cells are the real registry entries `sleep` (reference
## `cvbridge_mm`) and `roaches_p` (reference plain `cvbridge`), so the
## per-cell reference exception is tested as data, the way
## `audit_table()` reads it.

## The methods the synthetic frames carry. `schema_for()` turns them
## into the column contract that a worker writes.
AUDIT_TOY_METHODS <- c("psis", "psis_mm", "mixis", "mixis_bal",
                       "cvbridge", "cvbridge_mmall",
                       "brute", "brute_mm")
AUDIT_TOY_COLS <- schema_for(AUDIT_TOY_METHODS)

AUDIT_FOLDS <- 1:4
## Per-fold reference level; the cell total is -50.
AUDIT_BASE <- -10 - AUDIT_FOLDS
## Per-rep, per-fold offsets of the two S arms. The reference arm is
## half as noisy, so the drift ratio is exactly 2.
AUDIT_REF_OFFSET <- c(-0.05, 0, 0.05)
AUDIT_MET_OFFSET <- c(-0.1, 0, 0.1)
## Per-rep cell-total error of the two scored methods.
AUDIT_PSIS_ERR <- c(1, 0, -4)
AUDIT_MIXIS_ERR <- c(2.5, 3, 3.5)

## One synthetic per-rep frame: every schema column, typed, with the
## named overrides applied. A scalar override is recycled over folds.
audit_toy_frame <- function(cell, rep_id, S, folds = AUDIT_FOLDS, ...) {
  vals <- list(...)
  bad <- setdiff(names(vals), AUDIT_TOY_COLS)
  if (length(bad))
    stop(sprintf("audit_toy_frame(): not a schema column: %s",
                 paste(bad, collapse = ", ")))
  n <- length(folds)
  head <- data.frame(cell = rep(cell, n), rep_id = rep(as.integer(rep_id), n),
                     fold = as.integer(folds), S = rep(as.integer(S), n),
                     stringsAsFactors = FALSE)
  rest <- setdiff(AUDIT_TOY_COLS, names(head))
  fill <- lapply(rest, function(nm) {
    if (startsWith(nm, "mm_")) rep(NA, n)
    else if (nm %in% c("fit_full_init_kind", "fit_mix_init_kind",
                       "la_isc_engine_used")) rep(NA_character_, n)
    else rep(NA_real_, n)
  })
  names(fill) <- rest
  df <- cbind(head, as.data.frame(fill, stringsAsFactors = FALSE))
  df <- Reduce(function(acc, nm) {
    acc[[nm]] <- rep(vals[[nm]], length.out = n)
    acc
  }, names(vals), init = df)
  df[, AUDIT_TOY_COLS, drop = FALSE]
}

audit_write_rep <- function(root, cell, S, df, tag = "") {
  spec <- resolve_model(cell)
  dir <- resume_dir_for(spec, S, tag = tag, root = root)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  safe_saveRDS(df, per_rep_path(dir, spec, df$rep_id[[1L]]))
  dir
}

## The same content as `audit_toy_root()`, but written the way the queue
## writes a real tree: one tag directory per arm. `sleep` keeps every
## method in `S400_fast`; `roaches_p` splits them, `psis` in
## `S400_fast` and `mixis` in `S400_slow`, so `.lb_arm_for_method()`
## has to find each method in a different directory. The reference goes
## to `S1600_ref`. A reader that looks in `S<S>` only finds nothing in
## a tagged tree.
audit_toy_root_tagged <- function() {
  root <- new_tempdir()
  drop_cols <- function(df, ids) {
    keep <- setdiff(names(df), unlist(lapply(ids, method_columns)))
    df[, keep, drop = FALSE]
  }
  invisible(lapply(1:3, function(r) {
    audit_write_rep(root, "sleep", 1600L, audit_ref_rep("sleep", r), "ref")
    audit_write_rep(root, "sleep", 400L, audit_method_rep("sleep", r), "fast")
    audit_write_rep(root, "roaches_p", 1600L, audit_ref_rep("roaches_p", r),
                    "ref")
    m <- audit_method_rep("roaches_p", r)
    audit_write_rep(root, "roaches_p", 400L, drop_cols(m, "mixis"), "fast")
    audit_write_rep(root, "roaches_p", 400L, drop_cols(m, c("psis", "mixis_bal")),
                    "slow")
  }))
  root
}

## The `.lb_ij_sidecar()` shape of `R/worker.R`, with the terms of one
## bridge method.
## `methods` names the records the sidecar carries, and `rescued` is
## the per-fold component choice of the `cvbridge_mm` record (NULL: the
## record carries none, as a sidecar of a writer without the field).
audit_sidecar <- function(cell, rep_id, S, mcse, methods = "cvbridge",
                          rescued = NULL) {
  rec <- function(id) {
    r <- list(method = id, n_folds = length(AUDIT_FOLDS),
              n_fold_ij = length(AUDIT_FOLDS), n_draws = 100L,
              ij_total_mcse = mcse, complete = TRUE,
              note = "r_eff corrected")
    if (identical(id, "cvbridge_mm") && !is.null(rescued))
      r$rescued <- stats::setNames(as.logical(rep(rescued,
                                                  length.out = length(AUDIT_FOLDS))),
                                   as.character(AUDIT_FOLDS))
    r
  }
  terms <- lapply(methods, rec)
  names(terms) <- methods
  list(cell = cell, rep_id = as.integer(rep_id), S = as.integer(S),
       n_folds = length(AUDIT_FOLDS), folds = AUDIT_FOLDS, n_chains_full = 4L,
       terms = terms, created = Sys.time())
}

## One rep of the reference arm (S = 1600): the plain bridge only, never
## rescued. The MM component is 100 nat away, so a wrong composition
## gives a large error.
audit_ref_rep <- function(cell, rep_id, S = 1600L) {
  audit_toy_frame(
    cell, rep_id, S,
    elpd_cvbridge = AUDIT_BASE + AUDIT_REF_OFFSET[[rep_id]],
    mcse_cvbridge = 0.05, mcse_cvbridge_lognormal = 0.0499, gap_cvbridge = 1,
    elpd_cvbridge_mmall = AUDIT_BASE - 100,
    mcse_cvbridge_mmall = 0.05, mcse_cvbridge_mmall_lognormal = 0.0499,
    gap_cvbridge_mmall = 1,
    mm_cvbridge_mmall_applied = FALSE)
}

## One rep of the method arm (S = 400): the two scored methods plus the
## bridge components, so `cvbridge_mm` composes here too.
audit_method_rep <- function(cell, rep_id, S = 400L) {
  audit_toy_frame(
    cell, rep_id, S,
    elpd_cvbridge = AUDIT_BASE + AUDIT_MET_OFFSET[[rep_id]],
    mcse_cvbridge = 0.2, mcse_cvbridge_lognormal = 0.198, gap_cvbridge = 1,
    elpd_cvbridge_mmall = AUDIT_BASE - 100,
    mcse_cvbridge_mmall = 0.2, mcse_cvbridge_mmall_lognormal = 0.198,
    gap_cvbridge_mmall = 1,
    mm_cvbridge_mmall_applied = FALSE,
    elpd_psis = AUDIT_BASE + AUDIT_PSIS_ERR[[rep_id]] / 4,
    mcse_psis = 0.1, mcse_psis_loopkg = 0.11, k_psis = 0.2,
    mcse_psis_ij = 0.45,
    elpd_mixis = AUDIT_BASE + AUDIT_MIXIS_ERR[[rep_id]] / 4,
    mcse_mixis = 0.3, k_mixis = 0.1, k_mixis_common = 0.1,
    mcse_mixis_total = 1.5)
}

## Two cells x two S arms x three reps x four folds, plus one IJ
## sidecar on rep 1 of the `sleep` method arm.
audit_toy_root <- function() {
  root <- new_tempdir()
  invisible(lapply(c("sleep", "roaches_p"), function(cell) {
    lapply(1:3, function(r) {
      audit_write_rep(root, cell, 1600L, audit_ref_rep(cell, r))
      audit_write_rep(root, cell, 400L, audit_method_rep(cell, r))
    })
  }))
  spec <- resolve_model("sleep")
  d <- resume_dir_for(spec, 400L, root = root)
  safe_saveRDS(audit_sidecar("sleep", 1L, 400L, 0.77),
               ij_sidecar_path(d, spec, 1L))
  root
}
