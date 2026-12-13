## audit.R --- load a sweep, compose the composites, aggregate per rep,
## score against the cell reference, and build the one audit table.
##
## The column names are one schema (`R/schema.R`), so there is one
## loader and one scoring path for every cell class and fold kind.
##
## The rules below are described in AUDIT.md (aggregation, scoring,
## verdict, `diag_OK`), REFERENCES.md (reference per cell) and
## METHODS.md (per-method diagnostics). Do not re-derive a rule from a
## method name or a file location.
##
## Three rules that need care
##
## 1. The reference is the per-fold mean over reps, never the same-rep
##    reference. Method and reference use independent MCMC seeds, so
##    pairing only adds the reference's own noise to `sd`.
## 2. A cell-total MCSE is taken once per rep. A quadrature sum of a
##    cell-total scalar over folds inflates it by `sqrt(n_folds)`.
## 3. Composition happens in this file and nowhere else. The worker
##    emits the components and the rescue flag (`mm_<id>_applied`). A
##    worker never writes an `elpd_hyb_*` column (`schema_for()`
##    excludes them).
##
## Nothing in this file writes a file. `load_sweep()`, `audit_table()`
## and `reference_drift()` read files; every other function is pure on
## data.frames.

# ── Constants ──────────────────────────────────────────────────────────

## The uniform per-fold diagnostic threshold on a Pareto-k value
## (METHODS.md, AUDIT.md).
.LB_FLAG_K <- 0.7

## Cell-level PSIS-hostility override: when at least 8 % of the
## (rep, fold) records of a cell have `k_psis > 0.7`, the cell counts as
## hostile to PSIS. The comparison is `>= 8.0`.
.LB_CELL_HOSTILE <- 8.0

## The two informational signals of the `diag_OK` rubric
## (`sd_signal`, `mcse_signal`): both are "above 1 nat".
.LB_SIGNAL_NAT <- 1

## Which built-in methods carry a per-rep cell-total MCSE, and in which
## column. The worker writes these columns, so the whole PSIS family and
## the MixIS methods take the cell total and not the per-fold RSS.
## `mcse_source` records which branch ran. A user entry names its own
## column in the field `mcse_total` ([method_entry()]), and
## `.lb_rep_mcse()` reads that field for an id that this map does not
## hold.
.LB_MCSE_TOTAL_COL <- list(
  psis            = "mcse_psis_ij",
  psis_int_an     = "mcse_psis_int_an_ij",
  psis_int_la     = "mcse_psis_int_la_ij",
  psis_int_qu     = "mcse_psis_int_qu_ij",
  psis_int_la_isc = "mcse_psis_int_la_isc_ij",
  mixis           = "mcse_mixis_total",
  mixis_bal       = "mcse_mixis_bal_total",
  ## The integrated MixIS methods: their per-rep joint total. The per-fold
  ## RSS drops the positive cross-fold covariance.
  mixis_int_an     = "mcse_mixis_int_an_total",
  mixis_int_qu     = "mcse_mixis_int_qu_total",
  mixis_int_la     = "mcse_mixis_int_la_total",
  mixis_bal_int_an = "mcse_mixis_bal_int_an_total",
  mixis_bal_int_qu = "mcse_mixis_bal_int_qu_total",
  mixis_bal_int_la = "mcse_mixis_bal_int_la_total",
  ## The two ISC MixIS methods: the same closed form on the corrected
  ## fold matrix, so the same per-rep joint total.
  mixis_int_la_isc     = "mcse_mixis_int_la_isc_total",
  mixis_bal_int_la_isc = "mcse_mixis_bal_int_la_isc_total")

## `"ij"` is the covariance-aware infinitesimal-jackknife cell total;
## `"total"` is a method's own joint cell-total predictor.
.LB_MCSE_TOTAL_SOURCE <- list(
  psis = "ij", psis_int_an = "ij",
  psis_int_la = "ij", psis_int_qu = "ij", psis_int_la_isc = "ij",
  mixis = "total", mixis_bal = "total",
  mixis_int_an = "total", mixis_int_qu = "total", mixis_int_la = "total",
  mixis_bal_int_an = "total", mixis_bal_int_qu = "total",
  mixis_bal_int_la = "total",
  mixis_int_la_isc = "total", mixis_bal_int_la_isc = "total")

## The two bridge methods and their composite keep their cell total in
## the IJ SIDECAR `<cell>_rep<NNN>_ij.rds`, not in a column: a fold
## contributes an influence VECTOR that must be summed per draw before
## squaring (`R/worker.R` `.lb_ij_total_from_terms()`). A sidecar
## without a `cvbridge_mm` record gives that row no sidecar total, and
## a `cvbridge_mm` record whose stored component choice differs from the
## choice of this audit gives none either
## (`.lb_sidecar_rescue_match()`).
##
## `psis_mm` and `psis_mm_int_<mode>` keep their covariance-aware cell
## total in the sidecar too, when the sweep ran them with
## `config$ij_mcse = TRUE` (`R/est_mm.R`), and so do the integrated CV
## bridges `cvbridge_int_<mode>` (`R/est_integrated_cv.R`). A rep without
## a record of the method takes the per-fold RSS.
.LB_MCSE_SIDECAR <- c("cvbridge", "cvbridge_mmall", "cvbridge_mm", "psis_mm",
                      "psis_mm_int_an", "psis_mm_int_qu", "psis_mm_int_la",
                      "psis_mm_int_la_isc", "cvbridge_int_an", "cvbridge_int_qu",
                      "cvbridge_int_la")

## The per-fold bias predictor of each method, summed per rep into
## `bias_pred` (`tot_bias_pred`). Sources:
##
##   brute            `bias_jensen_truncgpd_brute_hybrid`
##   brute_int_<m>    `bias_jensen_truncgpd_brute_int_<m>_hybrid`
##   (m = an, la, qu, la_isc)
##   brute_marg      `bias_jensen_truncgpd_brute_marg`: the
##                          estimator has no bound, so its hybrid column
##                          is NA and the physical one has `p_max = Inf`
##   brute_mmraw         the post-MM column where MM ran, the
##                          `brute` hybrid column elsewhere
##   brute_mm            the post-MM column where `mm_brute_mm_applied`,
##                          the hybrid column elsewhere
##   psis, psis_int_<m>, psis_int_la_isc, psis_marg
##                          `bias_jensen_truncgpd_<id>`
##   psis_mm
##                          "hybside": 0 where `k_psis > 0.7` (MM ran),
##                          the PSIS predictor elsewhere; the MM side has
##                          no valid predictor
##   psis_mm_int_<m>        (m = an, la, qu, la_isc)
##                          "hybside" on `mm_<id>_applied`: 0 where MM is
##                          applied, `bias_jensen_truncgpd_psis_int_<m>`
##                          elsewhere
##   mixis, mixis_bal, mixis_int*, mixis_bal_int*
##                          `bias_jensen_<id>`
##
## A frame without the column gives NULL, i.e. `bias_pred = NA`. The
## `p_max = Inf` brute-force column `bias_jensen_truncgpd_brute`
## is a different predictor and is not a fallback.
#' @noRd
.lb_method_bias_pred <- function(df, method) {
  has <- function(nm) nm %in% names(df) && any(is.finite(.lb_num_col(df, nm)))
  col <- function(nm) .lb_num_col(df, nm)
  bf_hyb <- "bias_jensen_truncgpd_brute_hybrid"
  bf_mm <- "bias_jensen_truncgpd_brute_mmraw"
  if (identical(method, "brute"))
    return(if (has(bf_hyb)) col(bf_hyb) else NULL)
  if (identical(method, "brute_marg")) {
    nm <- "bias_jensen_truncgpd_brute_marg"
    return(if (has(nm)) col(nm) else NULL)
  }
  if (grepl("^brute_int_", method)) {
    nm <- sprintf("bias_jensen_truncgpd_%s_hybrid", method)
    return(if (has(nm)) col(nm) else NULL)
  }
  if (identical(method, "brute_mmraw")) {
    if (!has(bf_hyb) && !has(bf_mm)) return(NULL)
    mm <- col(bf_mm)
    return(ifelse(is.finite(mm), mm, col(bf_hyb)))
  }
  if (identical(method, "brute_mm")) {
    if (!has(bf_hyb)) return(NULL)
    ap <- .lb_brute_mm_applied(df)$applied
    return(ifelse(ap, col(bf_mm), col(bf_hyb)))
  }
  if (method %in% c("psis", "psis_marg") ||
        grepl("^psis_int_(an|la|qu|la_isc)$", method)) {
    nm <- sprintf("bias_jensen_truncgpd_%s", method)
    return(if (has(nm)) col(nm) else NULL)
  }
  if (identical(method, "psis_mm")) {
    nm <- "bias_jensen_truncgpd_psis"
    if (!has(nm) || !("k_psis" %in% names(df))) return(NULL)
    k <- col("k_psis")
    return(ifelse(is.finite(k) & k > .LB_FLAG_K, 0, col(nm)))
  }
  ## The integrated MM ids take the same construction with their own
  ## flag: 0 where MM is applied, the plain integrated PSIS predictor
  ## (`psis_int_<m>`) elsewhere. A failed MM fold reports
  ## the plain PSIS value, so it takes the PSIS predictor.
  if (grepl("^psis_mm_int_(an|la|qu|la_isc)$", method)) {
    plain <- sub("^psis_mm_int_", "psis_int_", method)
    nm <- sprintf("bias_jensen_truncgpd_%s", plain)
    ap_nm <- sprintf("mm_%s_applied", method)
    if (!has(nm) || !(ap_nm %in% names(df))) return(NULL)
    ap <- as.logical(df[[ap_nm]])
    ap[is.na(ap)] <- FALSE
    return(ifelse(ap, 0, col(nm)))
  }
  if (grepl("^mixis(_bal)?(_int_(an|la|qu|la_isc))?$", method)) {
    nm <- sprintf("bias_jensen_%s", method)
    return(if (has(nm)) col(nm) else NULL)
  }
  NULL
}

# ── Small column helpers ───────────────────────────────────────────────

## A numeric column, or an all-NA vector of the right length when the
## frame does not carry it.
#' @noRd
.lb_num_col <- function(df, nm) {
  n <- nrow(df)
  if (is.null(nm) || !nzchar(nm) || !(nm %in% names(df)))
    return(rep(NA_real_, n))
  suppressWarnings(as.numeric(df[[nm]]))
}

## The first value of a column that may be absent. `x[[1L]]` on a NULL
## column is "subscript out of bounds", which says nothing about the
## missing column.
#' @noRd
.lb_first <- function(x, default = NA) {
  x <- unique(x[!is.na(x)])
  if (!length(x)) default else x[[1L]]
}

## The `elpd_` column one method id owns. A composite owns the single
## column its registry entry declares. A derived row owns `elpd_<id>`
## when it declares that column, in any position of `columns`.
#' @noRd
.lb_elpd_col <- function(id) {
  entry <- .lb_find_method(id)
  if (is.null(entry))
    stop(sprintf("unknown method id: %s", paste(id, collapse = ", ")))
  own <- sprintf("elpd_%s", id)
  if (identical(entry$kind, "estimator") || own %in% entry$columns) return(own)
  entry$columns[[1L]]
}

# ── The bridge trust rule ──────────────────────────────────────────────

#' The `cvbridge_mm` bridge trust rule
#'
#' Vectorized over the per-fold rows of a loobench frame. A fold is
#' suspect, and is rescued to the MM-mean component, when the plain
#' bridge is not finite, its MCSE is at or above `gate`, or its
#' cross-density gap is above `gap_wide` (REFERENCES.md, METHODS.md).
#' Pareto-k values of the bridge are not part of this rule.
#'
#' This is the re-derivation. `compose_hybrids()` uses the worker flag
#' `mm_cvbridge_mmall_applied` when it exists, else this function, so a
#' re-threshold needs no re-run.
#'
#' `.lb_bridge_suspect()` (`R/est_bridge.R`) has a similar name but is a
#' different function: it takes one estimator result.
#'
#' @param df A loobench per-fold frame.
#' @param gate MCSE threshold, `METHOD_REGISTRY$cvbridge$config$mcse_gate`.
#' @param gap_wide Cross-density gap threshold, in nats.
#' @return Logical vector, one entry per row.
#' @noRd
.lb_cvbridge_mm_suspect <- function(df, gate = 0.3, gap_wide = 50) {
  if (!is.data.frame(df))
    stop(sprintf(".lb_cvbridge_mm_suspect(): needs a per-fold frame, got %s",
                 paste(class(df), collapse = "/")))
  bw  <- .lb_num_col(df, "elpd_cvbridge")
  mse <- .lb_num_col(df, "mcse_cvbridge")
  gap <- .lb_num_col(df, "gap_cvbridge")
  !is.finite(bw) | .lb_mcse_missing(df, "mcse_cvbridge", bw) |
    (is.finite(mse) & mse >= gate) |
    (is.finite(gap) & gap > gap_wide) |
    .lb_dcheck_missing(df, "dcheck_ratio_cvbridge")
}

## A finite bridge value without a finite MCSE (the worker rule
## `.lb_bridge_suspect()` flags it too). A frame without the MCSE column
## gives FALSE on every row.
#' @noRd
.lb_mcse_missing <- function(df, mcse, elpd_values) {
  if (!(mcse %in% names(df))) return(rep(FALSE, nrow(df)))
  is.finite(elpd_values) & !is.finite(.lb_num_col(df, mcse))
}

## A bridge fold without a `d_check` MCSE ([.lb_bb_core()]): the ratio
## column exists and its value is NA or not positive; the fold MCSE is
## then NA. A frame without the column gives FALSE on every row.
#' @noRd
.lb_dcheck_missing <- function(df, ratio) {
  if (!(ratio %in% names(df))) return(rep(FALSE, nrow(df)))
  r <- .lb_num_col(df, ratio)
  !(is.finite(r) & r > 0)
}

## Which folds of a frame take the rescue component of one composite, and
## the rule that decided it. The order is fixed:
##   1. the composite's own flag, when `compose_hybrids()` already ran;
##   2. the worker's flag for the rescue component;
##   3. the re-derivation from the diagnostics.
#' @noRd
.lb_composite_applied <- function(df, id) {
  entry <- .lb_find_method(id)
  own <- sprintf("mm_%s_applied", id)
  if (own %in% names(df)) {
    ap <- as.logical(df[[own]])
    ap[is.na(ap)] <- FALSE
    return(list(applied = ap, rule = own))
  }
  gate <- sprintf("mm_%s_applied", entry$components[[2L]])
  have_gate <- gate %in% names(df)

  if (!identical(id, "cvbridge_mm"))
    stop(sprintf(".lb_composite_applied(): no rule for composite %s", id))
  cfg <- METHOD_REGISTRY$cvbridge$config
  if (have_gate) {
    ap <- as.logical(df[[gate]])
    ## An NA flag cannot certify the plain component, so it is suspect.
    ap[is.na(ap)] <- TRUE
    rule <- sprintf("%s (NA = suspect)", gate)
  } else {
    ap <- .lb_cvbridge_mm_suspect(df, cfg$mcse_gate, cfg$gap_wide)
    rule <- sprintf(paste0("!is.finite(elpd_cvbridge) | !is.finite(mcse_cvbridge) | ",
                           "mcse_cvbridge >= %g | gap_cvbridge > %g"),
                    cfg$mcse_gate, cfg$gap_wide)
    if ("dcheck_ratio_cvbridge" %in% names(df))
      rule <- paste(rule, "| !(is.finite(dcheck_ratio_cvbridge) &",
                    "dcheck_ratio_cvbridge > 0)")
  }
  ## A non-finite plain value always takes the rescue. The predicate
  ## already does it; the stored flag does not.
  list(applied = ap | !is.finite(.lb_num_col(df, "elpd_cvbridge")),
       rule = rule)
}

## The moment-matching trigger of `brute_mm`, re-derived from the
## diagnostics:
## `abs(bias) > bias_gate | k_brute > k_gate`. The one definition of the
## trigger; the `brute_mm` composition and the `brute_mm` %flag both
## read it.
##
## The bias input is the hybrid predictor column when the frame has a
## finite value there. A per-rep file without that column has only the
## `p_max = Inf` column, and its sweep used that column for the
## trigger. `keep` is the records where at least one input is finite,
## and `any_input` states whether the frame can be judged at all.
##
## The bias column is the default one, whose MCSE divides by `S relESS`.
## A per-rep file without the `_sdiv` columns holds the `S`-divided
## value there, which is also the value its sweep used for the trigger.
#' @noRd
.lb_au_brute_mm_trigger <- function(df) {
  cfg <- METHOD_REGISTRY$brute_mm$config
  bcol <- if (any(is.finite(.lb_num_col(df, "bias_jensen_truncgpd_brute_hybrid"))))
    "bias_jensen_truncgpd_brute_hybrid"
  else "bias_jensen_truncgpd_brute"
  b <- .lb_num_col(df, bcol)
  k <- .lb_num_col(df, "k_brute")
  list(fired = (is.finite(b) & abs(b) > cfg$bias_gate) |
         (is.finite(k) & k > cfg$k_gate),
       keep = is.finite(b) | is.finite(k),
       any_input = any(is.finite(b)) || any(is.finite(k)),
       rule = sprintf("abs(%s) > %g | k_brute > %g", bcol,
                      cfg$bias_gate, cfg$k_gate))
}

## Which folds of a frame take the MM value of `brute_mm`: the stored
## flag `mm_brute_mm_applied` (the trigger and the post-MM check), else
## the trigger alone (`.lb_au_brute_mm_trigger()`), for a per-rep file
## without the flag.
#' @noRd
.lb_brute_mm_applied <- function(df) {
  gate <- "mm_brute_mm_applied"
  if (gate %in% names(df)) {
    ap <- as.logical(df[[gate]])
    rule <- gate
  } else {
    r <- .lb_au_brute_mm_trigger(df)
    ap <- r$fired
    rule <- r$rule
  }
  ap[is.na(ap)] <- FALSE
  list(applied = ap, rule = rule)
}

# ── 1. load_sweep ──────────────────────────────────────────────────────

## The MCSE patch file of a sweep directory, `_mcse_patch.rds`: a
## data.frame with `rep_id`, `fold`, `column` and `value`. It replaces
## fold MCSE values that a sweep could not compute and that a later run
## recomputed from refits with the same seeds (the per-draw
## log-likelihood is not stored, so a per-rep file cannot be repaired
## in place). Only `mcse_*` columns can be patched, and only a value that
## is not finite or is 0 in the per-rep file; a finite stored value
## stays. The number of replaced values is the attribute
## `mcse_patched`.
.LB_MCSE_PATCH_FILE <- "_mcse_patch.rds"

#' @noRd
.lb_apply_mcse_patch <- function(df, dir) {
  attr(df, "mcse_patched") <- 0L
  p_file <- file.path(dir, .LB_MCSE_PATCH_FILE)
  if (!file.exists(p_file)) return(df)
  p <- readRDS(p_file)
  need <- c("rep_id", "fold", "column", "value")
  if (!is.data.frame(p) || !all(need %in% names(p)))
    stop(sprintf("load_sweep(%s): %s must be a data.frame with columns %s",
                 dir, .LB_MCSE_PATCH_FILE, paste(need, collapse = ", ")))
  bad_col <- setdiff(unique(p$column), grep("^mcse_", names(df), value = TRUE))
  if (length(bad_col))
    stop(sprintf("load_sweep(%s): %s names column(s) that are not mcse_ columns of the sweep: %s",
                 dir, .LB_MCSE_PATCH_FILE, paste(bad_col, collapse = ", ")))
  key_df <- paste(df$rep_id, df$fold)
  n <- 0L
  for (i in seq_len(nrow(p))) {
    j <- match(paste(as.integer(p$rep_id[i]), as.integer(p$fold[i])), key_df)
    if (is.na(j)) next
    old <- df[[p$column[i]]][j]
    if (!is.finite(old) || old == 0) {
      df[[p$column[i]]][j] <- as.numeric(p$value[i])
      n <- n + 1L
    }
  }
  attr(df, "mcse_patched") <- n
  df
}

## The post-MM patch file of a sweep directory, `_postmm_patch.rds`: a
## data.frame with `rep_id`, `fold`, `column`, `old` and `value`. It
## replaces stored MCSE, bias and relESS values with values that a
## corrected estimator computed from refits with the same seeds. Only
## the columns that match `.LB_POSTMM_PATCH_COLS` can be patched. Each
## row replaces one value, and only when the stored value equals `old`
## (relative difference at most 1e-12, or both NA). Another stored value
## stops the load: the patch belongs to other per-rep files. A row whose
## (rep, fold) is not in the frame, a duplicated (rep, fold, column) and
## a value that is not finite where `old` is finite also stop the load.
## Exception: the post-MM Jensen columns of `psis_mm` and
## `psis_mm_int_<m>` (`.LB_POSTMM_NA_OK_COLS`) can become NA (not NaN).
## The audit does not read them. When the post-MM summand is constant on
## its largest draws, the GPD fit of the tail gives k = Inf, and the bias
## is NA. The `_wlik` variant columns are not in the exception. The
## loader logs the number of such rows and the first one.
## The number of replaced values is the attribute `postmm_patched`.
.LB_POSTMM_PATCH_FILE <- "_postmm_patch.rds"
.LB_POSTMM_PATCH_COLS <- "^(mcse_|bias_jensen_truncgpd_|rel_ess_truncgpd_)"
.LB_POSTMM_NA_OK_COLS <- "^bias_jensen_truncgpd_psis_mm(_int_(an|la|qu|la_isc))?$"

## `reps_in_frame = TRUE` uses only the rows of the reps that `df` holds,
## for a caller that reads one per-rep file at a time.
#' @noRd
.lb_apply_postmm_patch <- function(df, dir, reps_in_frame = FALSE) {
  attr(df, "postmm_patched") <- 0L
  p_file <- file.path(dir, .LB_POSTMM_PATCH_FILE)
  if (!file.exists(p_file)) return(df)
  p <- readRDS(p_file)
  need <- c("rep_id", "fold", "column", "old", "value")
  if (!is.data.frame(p) || !all(need %in% names(p)))
    stop(sprintf("load_sweep(%s): %s must be a data.frame with columns %s",
                 dir, .LB_POSTMM_PATCH_FILE, paste(need, collapse = ", ")))
  if (isTRUE(reps_in_frame))
    p <- p[as.integer(p$rep_id) %in% as.integer(df$rep_id), , drop = FALSE]
  if (!nrow(p)) return(df)
  cols <- unique(as.character(p$column))
  bad_col <- cols[!grepl(.LB_POSTMM_PATCH_COLS, cols) | !cols %in% names(df)]
  if (length(bad_col))
    stop(sprintf(paste0("load_sweep(%s): %s names column(s) that are not ",
                        "post-MM MCSE, bias or relESS columns of the sweep: %s"),
                 dir, .LB_POSTMM_PATCH_FILE, paste(bad_col, collapse = ", ")))
  key_df <- paste(df$rep_id, df$fold)
  key_p <- paste(as.integer(p$rep_id), as.integer(p$fold))
  dup <- duplicated(paste(key_p, p$column))
  if (any(dup))
    stop(sprintf("load_sweep(%s): %s has %d duplicated (rep_id, fold, column) row(s), first %s %s",
                 dir, .LB_POSTMM_PATCH_FILE, sum(dup), key_p[which(dup)[1L]],
                 p$column[which(dup)[1L]]))
  v <- as.numeric(p$value)
  lost <- is.finite(as.numeric(p$old)) & !is.finite(v)
  na_ok <- lost & is.na(v) & !is.nan(v) &
    grepl(.LB_POSTMM_NA_OK_COLS, as.character(p$column))
  if (any(na_ok))
    lb_log("load_sweep(%s): %s sets %d finite post-MM Jensen value(s) to NA (no GPD fit of the tail), first %s %s",
           dir, .LB_POSTMM_PATCH_FILE, sum(na_ok), key_p[which(na_ok)[1L]],
           p$column[which(na_ok)[1L]])
  lost <- lost & !na_ok
  if (any(lost))
    stop(sprintf("load_sweep(%s): %s replaces %d finite value(s) with a value that is not finite, first %s %s",
                 dir, .LB_POSTMM_PATCH_FILE, sum(lost), key_p[which(lost)[1L]],
                 p$column[which(lost)[1L]]))
  j <- match(key_p, key_df)
  if (anyNA(j))
    stop(sprintf("load_sweep(%s): %s has %d row(s) whose (rep_id, fold) is not in the sweep, first %s",
                 dir, .LB_POSTMM_PATCH_FILE, sum(is.na(j)), key_p[which(is.na(j))[1L]]))
  for (i in seq_len(nrow(p))) {
    cl <- as.character(p$column[i])
    stored <- as.numeric(df[[cl]][j[i]])
    old <- as.numeric(p$old[i])
    same <- (is.na(stored) && is.na(old)) ||
      (is.finite(stored) && is.finite(old) &&
         abs(stored - old) <= 1e-12 * max(abs(old), .Machine$double.xmin))
    if (!same)
      stop(sprintf(paste0("load_sweep(%s): %s row %d (rep %s, fold %s, %s) ",
                          "expects the stored value %.17g, the sweep has %.17g"),
                   dir, .LB_POSTMM_PATCH_FILE, i, p$rep_id[i], p$fold[i], cl,
                   old, stored))
    df[[cl]][j[i]] <- as.numeric(p$value[i])
  }
  attr(df, "postmm_patched") <- nrow(p)
  df
}

## The MCSE-form marker of a sweep directory. A registry method with a
## variant column (`mcse_<id>_loopkg` or `mcse_<id>_lognormal`) writes
## the delta-form fold MCSE to `mcse_<id>` and the comparison form to the
## variant column. A frame that has `mcse_<id>` and lacks the variant
## column has the log-normal fold MCSE form (with the `r_eff` of the
## likelihood for the PSIS family) in `mcse_<id>`. The function logs one
## line per directory that names these columns, and returns them.
#' @noRd
.lb_mcse_form_marker <- function(nm, dir) {
  ids <- intersect(method_ids("estimator"), names(METHOD_REGISTRY))
  vars <- unlist(lapply(ids, function(id)
    grep("^mcse_.+_(loopkg|lognormal)$", method_columns(id), value = TRUE)),
    use.names = FALSE)
  base <- sub("_(loopkg|lognormal)$", "", vars)
  old <- unique(base[base %in% nm & !(vars %in% nm)])
  if (length(old))
    lb_log(paste0("load_sweep(%s): the per-rep files have %s without the ",
                  "variant column, so these columns hold the log-normal fold ",
                  "MCSE form; do not pool them with delta-form sweeps in an ",
                  "MCSE calibration"),
           dir, paste(old, collapse = ", "))
  ## A bridge method whose frame lacks `dcheck_ratio_<id>` has the
  ## expected-derivative fold MCSE in `mcse_<id>` ([.lb_bb_core()]).
  rat <- unlist(lapply(ids, function(id)
    grep("^dcheck_ratio_", method_columns(id), value = TRUE)), use.names = FALSE)
  mc <- sub("^dcheck_ratio_", "mcse_", rat)
  meand <- unique(mc[mc %in% nm & !(rat %in% nm)])
  if (length(meand))
    lb_log(paste0("load_sweep(%s): the per-rep files have %s without ",
                  "dcheck_ratio_<id>, so these columns hold the ",
                  "expected-derivative bridge MCSE; do not pool them with ",
                  "d_check sweeps in an MCSE calibration"),
           dir, paste(meand, collapse = ", "))
  invisible(old)
}

#' Read every per-rep file of one sweep directory
#'
#' Reads `<cell>_rep<NNN>.rds` (the files [assemble_per_rep()] writes,
#' one row per fold) into one data.frame, ordered by `rep_id` then
#' `fold`. There is one schema, so there is no per-directory loader.
#'
#' # Checks
#'
#' Each file must hold exactly one `rep_id`. Two files that claim the
#' same `rep_id` are an error: a duplicated rep would enter every mean
#' and every cross-rep SD twice. A `rep_id` that disagrees with the rep
#' number in the file name is an error too. A file whose column set
#' differs from the first file's is an error naming the file and the
#' columns, because the per-rep contract is one [schema_for()] set.
#'
#' # The IJ sidecars
#'
#' `<cell>_rep<NNN>_ij.rds` holds the covariance-aware cell-total MCSE
#' of the bridge methods, and of `psis_mm`, `psis_mm_int_<m>` and
#' `cvbridge_int_<m>` when the sweep ran them with `config$ij_mcse = TRUE`
#' ([ij_sidecar_path()],
#' `R/worker.R`). It is
#' returned as `attr(<result>, "ij")`, a list keyed by rep id as a
#' character. The loader does not merge it into the frame as a recycled
#' column: a cell-total scalar repeated on every fold row leads to a
#' quadrature sum over folds, which inflates it by `sqrt(n_folds)`.
#' [aggregate_per_rep()] reads the attribute by default.
#'
#' # The MCSE patch file
#'
#' An optional `_mcse_patch.rds` (columns `rep_id`, `fold`, `column`,
#' `value`) replaces fold MCSE values (`mcse_*` columns) that are not
#' finite or are 0 in the per-rep files, for example values recomputed
#' later from refits with the same seeds. A finite stored value stays.
#'
#' # The post-MM patch file
#'
#' An optional `_postmm_patch.rds` (columns `rep_id`, `fold`, `column`,
#' `old`, `value`) replaces post-MM MCSE, bias and relESS values
#' (`mcse_*`, `bias_jensen_truncgpd_*`, `rel_ess_truncgpd_*`) with values
#' recomputed from refits with the same seeds. A row applies only when
#' the stored value equals `old`; another value stops the load. A value
#' that is not finite where `old` is finite also stops the load, except
#' NA (not NaN) in `bias_jensen_truncgpd_psis_mm` and
#' `bias_jensen_truncgpd_psis_mm_int_<m>`. The audit does not read these
#' columns. When the post-MM summand is constant on its largest draws,
#' the GPD fit of the tail gives k = Inf, and the bias is NA.
#' The loader applies this file before the MCSE patch file.
#'
#' # The fold MCSE form
#'
#' A per-rep file with `mcse_<id>` of a PSIS, bridge or brute-force method
#' and without its variant column (`mcse_<id>_loopkg`,
#' `mcse_<id>_lognormal`) holds the log-normal fold MCSE form in
#' `mcse_<id>`; the current estimators write the delta form there. The
#' loader logs one line per directory that names these columns, and
#' returns them in the attribute `mcse_lognormal_cols`.
#'
#' @param dir A sweep directory, normally from [resume_dir_for()].
#' @return A data.frame of every fold row of every rep, with attributes
#'   `ij` (named list of sidecars), `dir`, `cell`, `S`, `n_files`,
#'   `mcse_patched` (the number of patched values), `postmm_patched` (the
#'   number of values the post-MM patch file replaced) and
#'   `mcse_lognormal_cols` (see above).
#' @export
#' @examples
#' d <- file.path(tempdir(), "sleep", "S400")
#' dir.create(d, recursive = TRUE, showWarnings = FALSE)
#' # load_sweep(d) after a sweep has written per-rep files
load_sweep <- function(dir) {
  if (!is.character(dir) || length(dir) != 1L || !dir.exists(dir))
    stop(sprintf("load_sweep(): not a directory: %s",
                 if (is.character(dir) && length(dir)) dir else "<invalid>"))
  files <- sort(list.files(dir, pattern = "^.+_rep[0-9]+\\.rds$",
                           full.names = TRUE))
  if (!length(files))
    stop(sprintf("load_sweep(%s): no <cell>_rep<NNN>.rds file here", dir))

  parts <- lapply(files, function(f) {
    d <- tryCatch(.lb_read_frame(f), error = function(e) e)
    if (inherits(d, "error"))
      stop(sprintf("load_sweep(%s): %s cannot be read: %s", dir, basename(f),
                   conditionMessage(d)))
    if (!is.data.frame(d) || !nrow(d))
      stop(sprintf("load_sweep(%s): %s is not a non-empty data.frame", dir,
                   basename(f)))
    if (!("rep_id" %in% names(d)))
      stop(sprintf("load_sweep(%s): %s has no rep_id column", dir,
                   basename(f)))
    rid <- unique(suppressWarnings(as.integer(d$rep_id)))
    if (length(rid) != 1L || is.na(rid[[1L]]))
      stop(sprintf("load_sweep(%s): %s holds %d rep_id value(s); a per-rep file holds one",
                   dir, basename(f), length(rid)))
    d
  })

  rep_ids <- vapply(parts, function(d) as.integer(d$rep_id[[1L]]), integer(1))
  dup <- unique(rep_ids[duplicated(rep_ids)])
  if (length(dup))
    stop(sprintf("load_sweep(%s): duplicated rep id(s) %s in file(s) %s",
                 dir, paste(dup, collapse = ", "),
                 paste(basename(files[rep_ids %in% dup]), collapse = ", ")))

  named <- suppressWarnings(as.integer(sub("^.*_rep0*([0-9]+)\\.rds$", "\\1",
                                           basename(files))))
  bad <- which(!is.na(named) & named != rep_ids)
  if (length(bad))
    stop(sprintf("load_sweep(%s): %s holds rep_id %d; its name says rep %d",
                 dir, basename(files[bad[[1L]]]), rep_ids[bad[[1L]]],
                 named[bad[[1L]]]))

  ## Every file has the same column set. The order can differ when the
  ## id map renamed the columns of a file, so each part takes the column
  ## order of the first file before the bind.
  ref_nm <- names(parts[[1L]])
  off <- Filter(function(i) !setequal(names(parts[[i]]), ref_nm) ||
                  length(names(parts[[i]])) != length(ref_nm),
                seq_along(parts))
  if (length(off)) {
    i <- off[[1L]]
    stop(sprintf(paste0("load_sweep(%s): %s has a different column set than ",
                        "%s\n  only in %s: %s\n  only in %s: %s"),
                 dir, basename(files[i]), basename(files[1L]),
                 basename(files[i]),
                 paste(setdiff(names(parts[[i]]), ref_nm), collapse = ", "),
                 basename(files[1L]),
                 paste(setdiff(ref_nm, names(parts[[i]])), collapse = ", ")))
  }

  ## All files have one column set, so one check covers the directory.
  mcse_lognormal_cols <- .lb_mcse_form_marker(ref_nm, dir)

  parts <- lapply(parts, function(d) d[, ref_nm, drop = FALSE])
  df <- do.call(rbind, parts)
  df <- df[order(df$rep_id, df$fold), , drop = FALSE]
  ## The post-MM patch compares with the values of the per-rep files, so
  ## it goes before the MCSE patch, which fills missing values.
  df <- .lb_apply_postmm_patch(df, dir)
  df <- .lb_apply_mcse_patch(df, dir)
  rownames(df) <- NULL

  side <- sort(list.files(dir, pattern = "^.+_rep[0-9]+_ij\\.rds$",
                          full.names = TRUE))
  ## A sidecar that cannot be read is left out, and the line names the
  ## file and the reason: the cell-total MCSE of its rep then comes from
  ## another source.
  ij <- lapply(side, function(f)
    tryCatch(lb_alias_ij(readRDS(f)), error = function(e) {
      lb_log("load_sweep(%s): %s cannot be read and is left out: %s", dir,
             basename(f), conditionMessage(e))
      NULL
    }))
  keys <- vapply(seq_along(side), function(i) {
    r <- ij[[i]]$rep_id %||% suppressWarnings(
      as.integer(sub("^.*_rep0*([0-9]+)_ij\\.rds$", "\\1", basename(side[[i]]))))
    as.character(as.integer(r))
  }, character(1))
  names(ij) <- keys
  ij <- Filter(Negate(is.null), ij)

  attr(df, "ij") <- ij
  attr(df, "dir") <- dir
  attr(df, "cell") <- .lb_first(as.character(df$cell), NA_character_)
  attr(df, "S") <- .lb_first(suppressWarnings(as.integer(df$S)), NA_integer_)
  attr(df, "n_files") <- length(files)
  attr(df, "mcse_lognormal_cols") <- mcse_lognormal_cols
  df
}

# ── 2. compose_hybrids ─────────────────────────────────────────────────

## Compose one composite into a frame, or leave the frame untouched when
## the components are not both present.
#' @noRd
.lb_compose_one <- function(df, id, spec) {
  entry <- .lb_find_method(id)
  if (!is.null(spec) && !.method_valid_for(id, spec)) return(df)
  plain <- sprintf("elpd_%s", entry$components[[1L]])
  resc  <- sprintf("elpd_%s", entry$components[[2L]])
  if (!all(c(plain, resc) %in% names(df))) return(df)
  ap <- .lb_composite_applied(df, id)
  df[[entry$columns[[1L]]]] <- ifelse(ap$applied, .lb_num_col(df, resc),
                                      .lb_num_col(df, plain))
  df[[sprintf("mm_%s_applied", id)]] <- ap$applied
  df
}

#' Fill the composite (`hyb_*`) columns of a per-fold frame
#'
#' The only place where a composition rule runs. A worker writes the
#' components and the rescue flag; `schema_for()` excludes the composite
#' columns.
#'
#' For each composite of [METHOD_REGISTRY] whose two component `elpd_`
#' columns are both present, this adds
#'
#' * `elpd_<composite>`: the per-fold value, and
#' * `mm_<composite>_applied`: logical, the fold took the rescue
#'   component.
#'
#' A composite whose parts are absent is skipped without a message: a
#' sweep that ran only `cvbridge` has no `elpd_cvbridge_mm`.
#'
#' # The rules
#'
#' | composite | rescue taken when |
#' |---|---|
#' | `cvbridge_mm` | the bridge trust rule calls the fold suspect |
#'
#' Each rule uses the worker's stored flag when it exists, else a
#' re-derivation from the diagnostics, so a re-threshold needs no
#' re-run. For `cvbridge_mm` an `NA` flag counts as suspect, and a
#' non-finite plain value always takes the rescue (REFERENCES.md).
#'
#' @param df A per-fold frame, typically from [load_sweep()].
#' @param spec Optional cell id or [model_entry()]; when given, a
#'   composite that is not valid on the cell's class and fold kind is
#'   skipped.
#' @return `df` with the composite columns added. Attributes of `df`
#'   (including `ij`) are preserved.
#' @export
#' @examples
#' d <- data.frame(elpd_cvbridge = c(-1, -2), mcse_cvbridge = c(0.01, 0.5),
#'                 gap_cvbridge = 1, elpd_cvbridge_mmall = c(-1.1, -2.1))
#' compose_hybrids(d)$elpd_cvbridge_mm
compose_hybrids <- function(df, spec = NULL) {
  if (!is.data.frame(df) || !nrow(df))
    stop("compose_hybrids(): `df` must be a non-empty data.frame")
  if (!is.null(spec)) spec <- resolve_model(spec)
  keep <- attributes(df)[setdiff(names(attributes(df)),
                                 c("names", "row.names", "class"))]
  out <- Reduce(function(acc, id) .lb_compose_one(acc, id, spec),
                method_ids("composite"), init = df)
  for (nm in names(keep)) attr(out, nm) <- keep[[nm]]
  out
}

# ── 3. Per-method flag rules ───────────────────────────────────────────

## The cell-level PSIS hostility score, `100 * mean(k_psis > 0.7)` over
## every (rep, fold) record of a (cell, S).
#' @noRd
.lb_cell_hostile_score <- function(df) {
  v <- .lb_num_col(df, "k_psis")
  v <- v[is.finite(v)]
  if (!length(v)) return(NA_real_)
  100 * mean(v > .LB_FLAG_K)
}

## One `%flag` rule gives `fired` / `keep` / `rule` on a per-fold frame.
## `keep` is the denominator: the records where every component
## diagnostic is finite. The rules follow; `.lb_flag_fired()` chooses
## one of them per method id.

## No diagnostic for this method on this frame: `flag_rule` is NA,
## `pct_flagged` is NA and `diag_OK` is "N/A".
#' @noRd
.lb_au_flag_none <- function(df)
  list(fired = rep(FALSE, nrow(df)), keep = rep(FALSE, nrow(df)),
       rule = NA_character_)

## One Pareto-k column above the threshold, over the finite records.
#' @noRd
.lb_au_flag_simple <- function(df, nm) {
  if (!(nm %in% names(df))) return(.lb_au_flag_none(df))
  v <- .lb_num_col(df, nm)
  list(fired = is.finite(v) & v > .LB_FLAG_K, keep = is.finite(v),
       rule = sprintf("%s > %g", nm, .LB_FLAG_K))
}

## MixIS: a fold is flagged when the maximum of its two Pareto-k
## values is above the threshold. A fold whose two Pareto-k values are
## both NA counts as flagged and stays in the denominator. A degenerate
## mixture leaves both NA (`.lb_mixis_terms()` guard). The diagnostic
## then cannot confirm the fold, so the fold is a warning and not a
## missing record. `.lb_mixis_na_mask()` makes the elpd of the same
## folds NA.
#' @noRd
.lb_au_flag_mixis <- function(df, a, b) {
  if (!any(c(a, b) %in% names(df))) return(.lb_au_flag_none(df))
  va <- .lb_num_col(df, a)
  vb <- .lb_num_col(df, b)
  v <- suppressWarnings(pmax(va, vb, na.rm = TRUE))
  v[!is.finite(v)] <- NA_real_
  dead <- !is.finite(va) & !is.finite(vb)
  list(fired = (is.finite(v) & v > .LB_FLAG_K) | dead,
       keep = is.finite(v) | dead,
       rule = sprintf("max(%s, %s) > %g, or both NA", a, b, .LB_FLAG_K))
}

## Integrated MixIS: the `mixis` rule on the method's own k columns.
#' @noRd
.lb_au_flag_mixis_int <- function(df, id)
  .lb_au_flag_mixis(df, sprintf("k_%s", id), sprintf("k_%s_common", id))

## The bridge methods: the same bridge trust rule that rescues the
## reference.
## Every record can be judged, so the denominator is every record.
#' @noRd
.lb_au_flag_bridge <- function(df, elpd, mcse, gap, gate, wide,
                               ratio = NULL) {
  if (!(elpd %in% names(df))) return(.lb_au_flag_none(df))
  e <- .lb_num_col(df, elpd)
  m <- .lb_num_col(df, mcse)
  g <- .lb_num_col(df, gap)
  fired <- !is.finite(e) | .lb_mcse_missing(df, mcse, e) |
    (is.finite(m) & m >= gate) | (is.finite(g) & g > wide)
  rule <- sprintf("!is.finite(%s) | !is.finite(%s) | %s >= %g | %s > %g",
                  elpd, mcse, mcse, gate, gap, wide)
  if (!is.null(ratio) && ratio %in% names(df)) {
    fired <- fired | .lb_dcheck_missing(df, ratio)
    rule <- sprintf("%s | !(is.finite(%s) & %s > 0)", rule, ratio, ratio)
  }
  list(fired = fired, keep = rep(TRUE, nrow(df)), rule = rule)
}

## The two-term bridge trust rule, for a method without a gap column.
#' @noRd
.lb_au_flag_bridge2 <- function(df, elpd, mcse, gate) {
  if (!(elpd %in% names(df))) return(.lb_au_flag_none(df))
  e <- .lb_num_col(df, elpd)
  m <- .lb_num_col(df, mcse)
  list(fired = !is.finite(e) | .lb_mcse_missing(df, mcse, e) |
         (is.finite(m) & m >= gate),
       keep = rep(TRUE, nrow(df)),
       rule = sprintf("!is.finite(%s) | !is.finite(%s) | %s >= %g", elpd,
                      mcse, mcse, gate))
}

## Integrated brute force: the `brute` dangerous-fold rule on
## the method's own columns, `k > 0.7 AND abs(bias) > 1` over the folds
## where both are finite. `tiers` lists the (k, bias) column pairs in
## order of preference; the first pair with finite values in both
## columns is used. Without a bias column, `k_<id> > 0.7` alone.
#' @noRd
.lb_au_flag_bf_int <- function(df, id, tiers) {
  finite_in <- function(nm) any(is.finite(.lb_num_col(df, nm)))
  hit <- Filter(function(p) finite_in(p[[1L]]) && finite_in(p[[2L]]), tiers)
  if (!length(hit)) return(.lb_au_flag_simple(df, sprintf("k_%s", id)))
  kn <- hit[[1L]][[1L]]
  bn <- hit[[1L]][[2L]]
  kv <- .lb_num_col(df, kn)
  bv <- .lb_num_col(df, bn)
  list(fired = is.finite(kv) & kv > .LB_FLAG_K & is.finite(bv) & abs(bv) > 1,
       keep = is.finite(kv) & is.finite(bv),
       rule = sprintf("%s > %g & abs(%s) > 1", kn, .LB_FLAG_K, bn))
}

## The `int` methods (`an`, `la`, `qu`): the truncGPD k and the hybrid bias, as
## `brute`. Per-rep files without `k_truncgpd_<id>` use the raw
## k with the hybrid bias (the dangerous-fold rule), then the raw k
## with the physical bias.
#' @noRd
.lb_au_flag_bf_int_b <- function(df, id) {
  kt <- sprintf("k_truncgpd_%s", id)
  kr <- sprintf("k_%s", id)
  bh <- sprintf("bias_jensen_truncgpd_%s_hybrid", id)
  bp <- sprintf("bias_jensen_truncgpd_%s", id)
  .lb_au_flag_bf_int(df, id, list(c(kt, bh), c(kr, bh), c(kr, bp)))
}

## The `marg` method has no bound, so its bias column is the physical one
## (`p_max = Inf`); see `.lb_method_bias_pred()`.
#' @noRd
.lb_au_flag_bf_int_a <- function(df, id) {
  kt <- sprintf("k_truncgpd_%s", id)
  kr <- sprintf("k_%s", id)
  bp <- sprintf("bias_jensen_truncgpd_%s", id)
  .lb_au_flag_bf_int(df, id, list(c(kt, bp), c(kr, bp)))
}

## PSIS + MM (METHODS.md): the post-MM `k_w` on the folds where MM
## ran, `k_psis` (stored as `k_psis_mm`) on the other folds. `k_F` is
## in no PSIS + MM rule. NULL when the frame does not carry the three
## columns; per-rep files without them use `k_<id>`, which is
## `max(k_w, k_F)` where MM ran.
#' @noRd
.lb_au_flag_mm_k <- function(df, id) {
  need <- sprintf(c("k_%s", "k_w_%s", "mm_%s_applied"), id)
  if (!all(need %in% names(df))) return(NULL)
  ap <- as.logical(df[[need[3L]]])
  ap[is.na(ap)] <- FALSE
  ifelse(ap, .lb_num_col(df, need[2L]), .lb_num_col(df, need[1L]))
}

## `psis_mm`: the PSIS + MM rule on its own columns.
#' @noRd
.lb_au_flag_psis_mm <- function(df) {
  v <- .lb_au_flag_mm_k(df, "psis_mm")
  if (is.null(v)) return(.lb_au_flag_simple(df, "k_psis_mm"))
  list(fired = is.finite(v) & v > .LB_FLAG_K, keep = is.finite(v),
       rule = sprintf(paste0("k_w_psis_mm where MM ran, else ",
                             "k_psis_mm; > %g"), .LB_FLAG_K))
}

## The integrated MM ids: the `psis_mm` rule on their own columns.
#' @noRd
.lb_au_flag_mm_int <- function(df, id) {
  v <- .lb_au_flag_mm_k(df, id)
  if (is.null(v)) return(.lb_au_flag_simple(df, sprintf("k_%s", id)))
  list(fired = is.finite(v) & v > .LB_FLAG_K, keep = is.finite(v),
       rule = sprintf("k_w_%s where MM ran, else k_%s; > %g", id, id,
                      .LB_FLAG_K))
}

## `brute`: the dangerous-fold rule (METHODS.md), k above 0.7 and the
## bias predictor above 1 nat, over the folds where both are finite.
## The column pair is `.lb_bf_danger_cols()`, which the dangerous-fold
## count also uses. Without a bias column: `k_brute > 0.7` alone.
#' @noRd
.lb_au_flag_brute <- function(df) {
  d <- .lb_bf_danger_cols(df)
  if (!is.null(d))
    return(list(fired = is.finite(d$k) & d$k > .LB_FLAG_K & is.finite(d$b) &
                  abs(d$b) > 1,
                keep = is.finite(d$k) & is.finite(d$b),
                rule = d$rule))
  if (!("k_brute" %in% names(df))) return(.lb_au_flag_none(df))
  .lb_au_flag_simple(df, "k_brute")
}

## `cvbridge_mm`: the rescue rate of the composite.
#' @noRd
.lb_au_flag_cvbridge_mm <- function(df) {
  ap <- .lb_composite_applied(df, "cvbridge_mm")
  if (!("elpd_cvbridge" %in% names(df))) return(.lb_au_flag_none(df))
  list(fired = ap$applied, keep = rep(TRUE, nrow(df)),
       rule = sprintf("rescue rate of %s", ap$rule))
}

## `brute_mm`: the rate of the moment-matching trigger, from the one
## definition of the trigger (`.lb_au_brute_mm_trigger()`). The stored flag also includes
## the post-MM check, so the code uses it only as a fallback. The
## denominator differs from the composition: here it is the records that
## at least one input can judge.
#' @noRd
.lb_au_flag_brute_mm <- function(df) {
  r <- .lb_au_brute_mm_trigger(df)
  if (r$any_input)
    return(list(fired = r$fired, keep = r$keep, rule = r$rule))
  if (!("mm_brute_mm_applied" %in% names(df))) return(.lb_au_flag_none(df))
  ap <- .lb_brute_mm_applied(df)
  list(fired = ap$applied, keep = rep(TRUE, nrow(df)), rule = ap$rule)
}

## The `%flag` rule of one method: which `.lb_au_flag_*()` rule above
## applies to the method id.
#' @noRd
.lb_flag_fired <- function(df, method) {
  ## A method that the built-in registry does not have is a user method
  ## (`method_entry()`, `read_methods()`), registered for this call. Its
  ## `flag` field gives the rule; the `switch()` below covers the
  ## built-in ids only.
  if (is.null(METHOD_REGISTRY[[method]])) {
    entry <- .lb_find_method(method)
    if (!is.null(entry)) return(.lb_user_flag_fired(df, entry))
  }
  cfg_b <- METHOD_REGISTRY$cvbridge$config
  switch(method,
    psis            = .lb_au_flag_simple(df, "k_psis"),
    psis_mm         = .lb_au_flag_psis_mm(df),
    psis_marg       = .lb_au_flag_simple(df, "k_psis_marg"),
    psis_int_an     = .lb_au_flag_simple(df, "k_psis_int_an"),
    psis_int_la     = .lb_au_flag_simple(df, "k_psis_int_la"),
    psis_int_qu     = .lb_au_flag_simple(df, "k_psis_int_qu"),
    psis_int_la_isc = .lb_au_flag_simple(df, "k_psis_int_la_isc"),
    psis_mm_int_an  = .lb_au_flag_mm_int(df, "psis_mm_int_an"),
    psis_mm_int_la  = .lb_au_flag_mm_int(df, "psis_mm_int_la"),
    psis_mm_int_qu  = .lb_au_flag_mm_int(df, "psis_mm_int_qu"),
    psis_mm_int_la_isc = .lb_au_flag_mm_int(df, "psis_mm_int_la_isc"),
    brute_mmraw     = .lb_au_flag_simple(df, "k_brute_mmraw"),
    ## `k_mixis` is not the primary MixIS diagnostic, but it stays inside
    ## the maximum.
    mixis           = .lb_au_flag_mixis(df, "k_mixis", "k_mixis_common"),
    ## `mixis_bal` emits both k columns, so it is scored like `mixis`.
    mixis_bal       = .lb_au_flag_mixis(df, "k_mixis_bal",
                                        "k_mixis_bal_common"),
    mixis_int_an     = .lb_au_flag_mixis_int(df, "mixis_int_an"),
    mixis_int_la     = .lb_au_flag_mixis_int(df, "mixis_int_la"),
    mixis_int_qu     = .lb_au_flag_mixis_int(df, "mixis_int_qu"),
    mixis_bal_int_an = .lb_au_flag_mixis_int(df, "mixis_bal_int_an"),
    mixis_bal_int_la = .lb_au_flag_mixis_int(df, "mixis_bal_int_la"),
    mixis_bal_int_qu = .lb_au_flag_mixis_int(df, "mixis_bal_int_qu"),
    ## The ISC MixIS ids: the `mixis` rule on their own k columns.
    mixis_int_la_isc = .lb_au_flag_mixis_int(df, "mixis_int_la_isc"),
    mixis_bal_int_la_isc = .lb_au_flag_mixis_int(df, "mixis_bal_int_la_isc"),
    cvbridge        = .lb_au_flag_bridge(df, "elpd_cvbridge", "mcse_cvbridge",
                                         "gap_cvbridge", cfg_b$mcse_gate,
                                         cfg_b$gap_wide,
                                         "dcheck_ratio_cvbridge"),
    cvbridge_mmall  = .lb_au_flag_bridge(df, "elpd_cvbridge_mmall",
                                         "mcse_cvbridge_mmall",
                                         "gap_cvbridge_mmall",
                                         cfg_b$mcse_gate, cfg_b$gap_wide,
                                         "dcheck_ratio_cvbridge_mmall"),
    ## The entry declares `elpd_` and `mcse_` only, so the predicate has
    ## two terms and no gap term. `mlbridge_marg` is a reference on its
    ## only cell, so it normally carries no method row.
    mlbridge_marg   = .lb_au_flag_bridge2(df, "elpd_mlbridge_marg",
                                          "mcse_mlbridge_marg",
                                          cfg_b$mcse_gate),
    ## The bridge trust rule of `cvbridge` on the method's own columns,
    ## with the `cvbridge` constants. The `Inf` thresholds in the
    ## `cvbridge_marg` config switch its MM rescue off; they are not a
    ## diagnostic threshold. Per-rep files without `gap_cvbridge_marg` use
    ## the two-term rule of `mlbridge_marg`.
    cvbridge_marg   = if ("gap_cvbridge_marg" %in% names(df))
      .lb_au_flag_bridge(df, "elpd_cvbridge_marg", "mcse_cvbridge_marg",
                         "gap_cvbridge_marg", cfg_b$mcse_gate, cfg_b$gap_wide,
                         "dcheck_ratio_cvbridge_marg")
    else .lb_au_flag_bridge2(df, "elpd_cvbridge_marg", "mcse_cvbridge_marg",
                             cfg_b$mcse_gate),
    ## The integrated CV bridge: the `cvbridge` trust rule on its own
    ## columns.
    cvbridge_int_an = .lb_au_flag_bridge(df, "elpd_cvbridge_int_an",
                                         "mcse_cvbridge_int_an",
                                         "gap_cvbridge_int_an",
                                         cfg_b$mcse_gate, cfg_b$gap_wide,
                                         "dcheck_ratio_cvbridge_int_an"),
    cvbridge_int_qu = .lb_au_flag_bridge(df, "elpd_cvbridge_int_qu",
                                         "mcse_cvbridge_int_qu",
                                         "gap_cvbridge_int_qu",
                                         cfg_b$mcse_gate, cfg_b$gap_wide,
                                         "dcheck_ratio_cvbridge_int_qu"),
    cvbridge_int_la = .lb_au_flag_bridge(df, "elpd_cvbridge_int_la",
                                         "mcse_cvbridge_int_la",
                                         "gap_cvbridge_int_la",
                                         cfg_b$mcse_gate, cfg_b$gap_wide,
                                         "dcheck_ratio_cvbridge_int_la"),
    brute_int_an    = .lb_au_flag_bf_int_b(df, "brute_int_an"),
    brute_int_la    = .lb_au_flag_bf_int_b(df, "brute_int_la"),
    brute_int_qu    = .lb_au_flag_bf_int_b(df, "brute_int_qu"),
    brute_int_la_isc = .lb_au_flag_bf_int_b(df, "brute_int_la_isc"),
    brute_marg      = .lb_au_flag_bf_int_a(df, "brute_marg"),
    brute           = .lb_au_flag_brute(df),
    cvbridge_mm     = .lb_au_flag_cvbridge_mm(df),
    brute_mm        = .lb_au_flag_brute_mm(df),
    .lb_au_flag_none(df))
}

## The `%flag` rule of a user method: the `flag` field of its entry
## (`method_entry()`), in three forms.
##
##   a column name   `<column> > 0.7`, the rule of
##                   `.lb_au_flag_simple()`; no `%flag` when the frame
##                   does not carry the column
##   a function (df) its result, `list(fired, keep, rule)`
##   NULL            `k_<id> > 0.7` when the frame carries `k_<id>`; for
##                   a derived row without that column, the component's
##                   `k_<component> > 0.7`; else no `%flag` for the
##                   method
##
## A column rule uses `.lb_au_flag_simple()`, so it reads the same
## threshold and writes the same rule text as a built-in rule. "No
## `%flag`" is `.lb_au_flag_none()`: `flag_rule` is NA, `pct_flagged` is
## NA and `diag_OK` is "N/A".
##
## A flag function runs inside `tryCatch()`. A function that fails, or
## returns a shape other than `list(fired, keep, rule)`, gives `none`
## and one log line that names the method and the reason. The audit of
## the other methods continues. In the result, NA in `fired` counts as
## not fired and NA in `keep` as not counted.
#' @noRd
.lb_user_flag_fired <- function(df, entry) {
  id <- entry$id
  flag <- entry$flag
  if (is.null(flag)) {
    nm <- sprintf("k_%s", id)
    if (nm %in% names(df)) return(.lb_au_flag_simple(df, nm))
    ## A derived row is a second estimate of its component, and it often
    ## has no diagnostic of its own. It then takes the Pareto-k of the
    ## component. This rule applies to a user entry; the built-in
    ## derived row `brute_mmraw` has its own rule in
    ## `.lb_flag_fired()`.
    if (identical(entry$kind, "derived")) {
      ck <- sprintf("k_%s", (entry$components %||% "")[[1L]])
      if (ck %in% names(df)) return(.lb_au_flag_simple(df, ck))
    }
    return(.lb_au_flag_none(df))
  }
  if (!is.function(flag))
    return(.lb_au_flag_simple(df, as.character(flag)[[1L]]))
  reject <- function(why) {
    lb_log("audit: method %s: the flag function %s; no %%flag for this method",
           id, why)
    .lb_au_flag_none(df)
  }
  r <- tryCatch(flag(df), error = function(e) e)
  if (inherits(r, "error"))
    return(reject(sprintf("failed (%s)", conditionMessage(r))))
  ## `[[` and not `$`: `$` matches a list name partially, so `$keep`
  ## would return an element named `keeper`.
  if (!is.list(r) || is.null(r[["fired"]]) || is.null(r[["keep"]]))
    return(reject("returned no list with `fired` and `keep`"))
  as_mask <- function(x) {
    v <- tryCatch(as.logical(x), error = function(e) NULL)
    if (!is.logical(v) || length(v) != nrow(df)) return(NULL)
    v[is.na(v)] <- FALSE
    v
  }
  fired <- as_mask(r[["fired"]])
  keep <- as_mask(r[["keep"]])
  if (is.null(fired) || is.null(keep))
    return(reject(sprintf(paste0("returned `fired` or `keep` that is not ",
                                 "logical of length %d"), nrow(df))))
  rule <- r[["rule"]] %||% sprintf("flag function of %s", id)
  if (!is.character(rule) || length(rule) != 1L || is.na(rule))
    return(reject("returned a `rule` that is not one string"))
  list(fired = fired, keep = keep, rule = rule)
}

## `%flag` as a percentage, with the cell-level hostility override.
## Returns `pct`, the `rule` string and whether the override applied.
##
## The override reads the method id, so it applies to `psis_mm` only. A
## user method uses its own rule, with no override.
#' @noRd
.lb_flag_rate <- function(df, method, hostile = TRUE) {
  f <- .lb_flag_fired(df, method)
  out <- list(pct = NA_real_, rule = f$rule, hostile_override = FALSE)
  if (is.na(f$rule) || !sum(f$keep)) return(out)
  out$pct <- 100 * sum(f$fired & f$keep) / sum(f$keep)
  ## Only `psis_mm` takes the cell-level override: on a cell where at
  ## least 8 % of the records have `k_psis > 0.7`, the flag rate is at
  ## least that share (LOO and LOGO cells).
  if (isTRUE(hostile) && identical(method, "psis_mm")) {
    hs <- .lb_cell_hostile_score(df)
    if (is.finite(hs) && hs >= .LB_CELL_HOSTILE) {
      out$hostile_override <- TRUE
      out$pct <- max(out$pct, hs)
      out$rule <- sprintf("%s, overridden by cell_hostile_score >= %g",
                          out$rule, .LB_CELL_HOSTILE)
    }
  }
  out
}

# ── 4. aggregate_per_rep ───────────────────────────────────────────────

## Per-fold MCSE of one method, with the composite's component choice
## applied.
##
## Brute-force family: the per-fold MCSE is the truncGPD one
## (METHODS.md):
##
##   brute         `mcse_truncgpd_brute_hybrid`
##   brute_mmraw      `mcse_truncgpd_brute_mmraw` where MM ran, the
##                       hybrid `brute` MCSE elsewhere
##   brute_mm            the same two columns, chosen by
##                       `mm_brute_mm_applied`
##
## A per-rep file without these columns uses the plain per-fold
## `mcse_<id>` columns. `brute_int_*` keeps its
## plain MCSE.
#' @noRd
.lb_method_mcse <- function(df, method) {
  has <- function(nm) nm %in% names(df) && any(is.finite(.lb_num_col(df, nm)))
  tg_bf <- "mcse_truncgpd_brute_hybrid"
  tg_mm <- "mcse_truncgpd_brute_mmraw"
  if (identical(method, "brute") && has(tg_bf))
    return(.lb_num_col(df, tg_bf))
  if (identical(method, "brute_mmraw") && has(tg_bf)) {
    mm <- .lb_num_col(df, tg_mm)
    return(ifelse(is.finite(mm), mm, .lb_num_col(df, tg_bf)))
  }
  if (identical(method, "brute_mm") && has(tg_bf)) {
    ap <- .lb_brute_mm_applied(df)$applied
    return(ifelse(ap, .lb_num_col(df, tg_mm), .lb_num_col(df, tg_bf)))
  }
  entry <- .lb_find_method(method)
  if (identical(entry$kind, "composite")) {
    plain <- sprintf("mcse_%s", entry$components[[1L]])
    resc  <- sprintf("mcse_%s", entry$components[[2L]])
    if (!all(c(plain, resc) %in% names(df))) return(NULL)
    ap <- .lb_composite_applied(df, method)$applied
    return(ifelse(ap, .lb_num_col(df, resc), .lb_num_col(df, plain)))
  }
  cn <- sprintf("mcse_%s", method)
  if (!(cn %in% names(df))) return(NULL)
  .lb_num_col(df, cn)
}

## Does the stored per-fold component choice of a `cvbridge_mm` sidecar
## record match the choice this audit makes on the rep?
##
## The IJ arm can be another run, or a run with another `mcse_gate` /
## `gap_wide`, than the arm whose elpd the audit scores. A borderline
## fold then takes the other component, and the stored total belongs to
## another estimator than the scored column. `rec$rescued` is named by
## fold id (`.lb_ij_sidecar()`, `R/worker.R`).
##
## Returns `ok` and the number of folds that differ. A record without a
## usable `rescued` entry gives `n_mismatch = NA_integer_`: it carries
## no selection to compare, and the caller counts it apart.
#' @noRd
.lb_sidecar_rescue_match <- function(rec, d) {
  stored <- rec$rescued
  if (is.null(stored) || !length(stored) || is.null(names(stored)))
    return(list(ok = FALSE, n_mismatch = NA_integer_))
  got <- as.logical(stored[as.character(suppressWarnings(as.integer(d$fold)))])
  want <- as.logical(.lb_composite_applied(d, "cvbridge_mm")$applied)
  bad <- is.na(got) | is.na(want) | got != want
  list(ok = !any(bad), n_mismatch = as.integer(sum(bad)))
}

## The sidecar branch of `.lb_rep_mcse()`: the rep-level total of a
## method that keeps it in the IJ sidecar. `value` is NULL when the
## branch does not apply. `n_mismatch` is the count the caller
## summarizes: a number of folds, or NA when the record stored no
## component choice.
#' @noRd
.lb_sidecar_total <- function(d, method, ij_rec) {
  none <- list(value = NULL, n_mismatch = NULL)
  if (!(method %in% .LB_MCSE_SIDECAR) || is.null(ij_rec)) return(none)
  rec <- ij_rec$terms[[method]]
  v <- rec$ij_total_mcse
  if (is.null(v) || length(v) != 1L || !is.finite(v)) return(none)
  if (identical(method, "cvbridge_mm")) {
    m <- .lb_sidecar_rescue_match(rec, d)
    if (!isTRUE(m$ok)) return(list(value = NULL, n_mismatch = m$n_mismatch))
  }
  list(value = as.numeric(v), n_mismatch = NULL)
}

## The cell-total MCSE of one rep, and the source it came from.
##
## A `cvbridge_mm` sidecar total is used only when its stored per-fold
## component choice matches the choice the audit makes on this rep;
## otherwise the rep takes the fallback and reports
## `n_rescue_mismatch`, the number of folds that differ, or
## `NA_integer_` when the record stored no choice. The caller
## summarizes both cases in one line per method.
#' @noRd
.lb_rep_mcse <- function(d, method, ij_rec) {
  side <- .lb_sidecar_total(d, method, ij_rec)
  if (!is.null(side$value))
    return(list(value = side$value, source = "sidecar"))
  out <- .lb_rep_mcse_fallback(d, method)
  if (!is.null(side$n_mismatch)) out$n_rescue_mismatch <- side$n_mismatch
  out
}

## Everything but the sidecar: the per-rep cell-total column of the
## method, then the per-fold RSS.
#' @noRd
.lb_rep_mcse_fallback <- function(d, method) {
  ## The built-in map first, then the `mcse_total` field of the entry.
  ## The lookup is by entry, so it also serves a user entry of kind
  ## `"derived"`.
  col <- .LB_MCSE_TOTAL_COL[[method]] %||% .lb_find_method(method)$mcse_total
  if (!is.null(col) && col %in% names(d)) {
    v <- .lb_num_col(d, col)
    v <- v[is.finite(v)]
    ## Taken once per rep. A quadrature sum of a cell-total scalar over
    ## folds inflates it by sqrt(n_folds).
    ##
    ## `mixed`: the column holds one scalar per rep, repeated on every
    ## fold row. Values that differ inside a rep are not a cell total,
    ## and the first one can be any of them.
    ## `aggregate_per_rep()` reports it.
    if (length(v)) {
      spread <- if (length(v) > 1L)
                  (max(v) - min(v)) / max(abs(v[[1L]]), .Machine$double.eps)
                else 0
      return(list(value = v[[1L]],
                  source = .LB_MCSE_TOTAL_SOURCE[[method]] %||% "total",
                  mixed = isTRUE(spread > 1e-12)))
    }
  }
  m <- .lb_method_mcse(d, method)
  if (is.null(m)) return(list(value = NA_real_, source = NA_character_))
  ## A fold with a finite elpd and a non-finite MCSE drops out of the
  ## RSS, which then understates the cell-total MCSE. `n_dropped` counts
  ## such folds, so the audit can show them.
  e <- .lb_num_col(d, .lb_elpd_col(method))
  n_dropped <- sum(is.finite(e) & !is.finite(m))
  m <- m[is.finite(m)]
  if (!length(m)) return(list(value = NA_real_, source = NA_character_,
                              n_dropped = n_dropped))
  list(value = sqrt(sum(m^2)), source = "rss", n_dropped = n_dropped)
}

#' One row per rep: cell total, cell-total MCSE, flag rate
#'
#' The per-rep half of the per-rep aggregation (AUDIT.md).
#' The error against the reference is formed later, by
#' [score_vs_reference()], because the reference is the per-fold mean
#' over reps and is therefore not a property of one rep.
#'
#' # The fold-count assertion
#'
#' Every rep must carry `n_folds_expected` fold rows. A short rep is a
#' data defect: the assembler refuses one (`assemble_per_rep()`), and a
#' partial cell total looks plausible and shows no sign of the error.
#' The error names the rep. When
#' `n_folds_expected` is `NULL` it is the number of distinct folds in
#' `df`, which is the cell's fold set for any complete sweep.
#'
#' A rep with a non-finite method value on some fold keeps its fold rows
#' but gets `total = NA`, so it drops out of the scoring instead of
#' contributing a partial sum.
#'
#' # The MCSE source
#'
#' `mcse_source` records which branch produced `mcse_total`:
#'
#' | value | meaning |
#' |---|---|
#' | `"sidecar"` | `ij_total_mcse` of the IJ sidecar (the bridge methods, and `psis_mm`, `psis_mm_int_<m>` and `cvbridge_int_<m>` from a sweep with `config$ij_mcse = TRUE`) |
#' | `"ij"` | the per-rep `mcse_<id>_ij` column (the PSIS family) |
#' | `"total"` | the per-rep `mcse_<id>_total` column (the MixIS methods), or the column that the `mcse_total` field of a user entry names ([method_entry()]) |
#' | `"rss"` | `sqrt(sum_folds mcse^2)`, the fallback |
#' | `NA` | the method reports no MCSE |
#'
#' The fallback applies when the cell-total source is absent, or present
#' and all-NA in that rep (AUDIT.md).
#'
#' @param df A per-fold frame from [load_sweep()], composites already
#'   filled by [compose_hybrids()].
#' @param method A method id (estimator or `hyb_*` composite).
#' @param n_folds_expected Expected fold count per rep; `NULL` derives it
#'   from `df`.
#' @param ij Named list of IJ sidecars keyed by rep id; defaults to
#'   `attr(df, "ij")`.
#' @return A data.frame with `rep_id`, `total`, `mcse_total`,
#'   `mcse_source`, `n_mcse_dropped` (folds with a finite elpd and a
#'   non-finite MCSE, left out of an `"rss"` total), `n_folds`,
#'   `pct_flagged` (within that rep), `bias_pred` and
#'   `n_bias_pred_dropped` (folds without a finite bias predictor, left
#'   out of `bias_pred`; `NA` when the rep has no `bias_pred`), plus the
#'   attributes `method`, `elpd_col` and `n_folds_expected`.
#' @export
#' @examples
#' d <- data.frame(rep_id = 1L, fold = 1:2, elpd_psis = c(-1, -2),
#'                 mcse_psis = c(0.1, 0.1), k_psis = c(0.2, 0.2))
#' aggregate_per_rep(d, "psis")
aggregate_per_rep <- function(df, method, n_folds_expected = NULL,
                              ij = attr(df, "ij")) {
  if (!is.data.frame(df) || !nrow(df))
    stop("aggregate_per_rep(): `df` must be a non-empty data.frame")
  if (is.null(.lb_find_method(method)))
    stop(sprintf("aggregate_per_rep(): unknown method id: %s", method))
  if (!all(c("rep_id", "fold") %in% names(df)))
    stop("aggregate_per_rep(): `df` needs rep_id and fold columns")
  col <- .lb_elpd_col(method)
  if (!(col %in% names(df)))
    stop(sprintf(paste0("aggregate_per_rep(%s): the frame has no `%s`. %s"),
                 method, col,
                 if (identical(.lb_find_method(method)$kind, "composite"))
                   "Call compose_hybrids() first."
                 else "The sweep did not run this method."))

  reps <- sort(unique(suppressWarnings(as.integer(df$rep_id))))
  expected <- as.integer(n_folds_expected %||% length(unique(df$fold)))
  got <- vapply(reps, function(r) sum(df$rep_id == r), integer(1))
  short <- which(got != expected)
  if (length(short))
    stop(sprintf(paste0("aggregate_per_rep(%s): rep %d has %d fold row(s), ",
                        "expected %d. A short rep is not a comparable cell ",
                        "total%s."),
                 method, reps[short[[1L]]], got[short[[1L]]], expected,
                 if (length(short) > 1L)
                   sprintf(" (%d rep(s) affected)", length(short)) else ""))

  cell_id <- if ("cell" %in% names(df)) as.character(.lb_first(df$cell, "?"))
             else "?"
  ## The reps whose cell-total MCSE column holds more than one value
  ## (`.lb_rep_mcse()`); one log line follows the loop.
  mixed_reps <- integer(0)
  ## The reps whose IJ sidecar total was refused: another component
  ## choice (with the fold count) or no stored choice.
  rescue_reps <- integer(0)
  rescue_folds <- 0L
  nochoice_reps <- integer(0)
  rows <- lapply(reps, function(r) {
    d <- df[df$rep_id == r, , drop = FALSE]
    e <- .lb_num_col(d, col)
    ## MixIS: a fold whose two Pareto-k are both NA comes from a degenerate
    ## mixture. Its elpd has no precision even when it is finite (for
    ## example, many folds of exactly 0 and one of -1e84). The value
    ## becomes NA, so the rep leaves the bias/sd scoring;
    ## `.lb_flag_fired()` counts the same folds as flagged. The estimator
    ## guard in `.lb_mixis_terms()` writes NA. This code covers per-rep
    ## files that hold a finite elpd on such a fold.
    kcols <- sprintf(c("k_%s", "k_%s_common"), method)
    ## Only when both columns exist: `.lb_num_col()` reads an absent
    ## column as all-NA, which would set every fold to NA in a frame
    ## that does not carry them.
    if (method %in% c("mixis", "mixis_bal") && all(kcols %in% names(d))) {
      ka <- .lb_num_col(d, kcols[[1L]])
      kb <- .lb_num_col(d, kcols[[2L]])
      e[!is.finite(ka) & !is.finite(kb)] <- NA_real_
    }
    ok <- is.finite(e)
    mc <- .lb_rep_mcse(d, method, ij[[as.character(r)]])
    if (isTRUE(mc$mixed)) mixed_reps <<- c(mixed_reps, as.integer(r))
    ## The IJ sidecar of this rep is not the sidecar of the scored
    ## column: it selected another component, or it stored no choice.
    ## The rep takes the fallback; two log lines follow the loop.
    nm <- mc$n_rescue_mismatch
    if (!is.null(nm)) {
      if (is.na(nm)) {
        nochoice_reps <<- c(nochoice_reps, as.integer(r))
      } else if (nm > 0L) {
        rescue_reps <<- c(rescue_reps, as.integer(r))
        rescue_folds <<- rescue_folds + as.integer(nm)
      }
    }
    ## The predicted bias of the rep: the sum over its finite folds.
    ## `n_bias_pred_dropped` counts the folds that the sum leaves out,
    ## so a partial sum is visible. A rep with no finite fold has no
    ## predicted bias, so it has no count either.
    v <- .lb_method_bias_pred(d, method)
    fin <- if (is.null(v)) logical(0) else is.finite(v)
    bp <- if (any(fin)) sum(v[fin]) else NA_real_
    n_bp_dropped <- if (any(fin)) sum(!fin) else NA_integer_
    data.frame(rep_id = as.integer(r),
               total = if (all(ok)) sum(e) else NA_real_,
               mcse_total = mc$value,
               mcse_source = mc$source %||% NA_character_,
               n_mcse_dropped = as.integer(mc$n_dropped %||% 0L),
               n_folds = sum(ok),
               pct_flagged = .lb_flag_rate(d, method, hostile = FALSE)$pct,
               bias_pred = bp,
               n_bias_pred_dropped = as.integer(n_bp_dropped),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  if (length(mixed_reps))
    lb_log(paste0("audit WARNING: %s / %s: the cell-total MCSE column holds ",
                  "more than one value inside a rep (%d rep(s), first rep ",
                  "%d); the audit takes the first finite value"),
           cell_id, method, length(mixed_reps), mixed_reps[[1L]])
  if (length(rescue_reps))
    lb_log(paste0("audit WARNING: %s / %s: the IJ sidecar selects another ",
                  "component than this audit (%d rep(s), %d fold(s)); those ",
                  "reps take the fallback cell-total MCSE"),
           cell_id, method, length(rescue_reps), rescue_folds)
  if (length(nochoice_reps))
    lb_log(paste0("audit WARNING: %s / %s: the IJ sidecar stores no component ",
                  "choice (%d rep(s)); those reps take the fallback ",
                  "cell-total MCSE"),
           cell_id, method, length(nochoice_reps))
  attr(out, "method") <- method
  attr(out, "elpd_col") <- col
  attr(out, "n_folds_expected") <- expected
  out
}

# ── 5. reference_per_fold ──────────────────────────────────────────────

#' The per-fold reference and its per-rep cell totals
#'
#' `elpd_ref_bar[fold]` is the mean over reps of the cell's reference
#' estimator on that fold (AUDIT.md). Every method error is measured
#' against it, never against the same-rep reference value.
#'
#' The reference estimator is `spec$reference$method`: it is data in
#' [MODEL_REGISTRY], so no cell name is hard-coded here. A composite
#' reference (`cvbridge_mm`) is composed per fold first, then summed, then
#' the cross-rep SD is taken. In that order, `ref_sd` measures the
#' variation of the composed reference that the methods are scored
#' against.
#'
#' `ref_sd` is the cross-rep SD of the per-rep cell-total reference. It
#' is the same value on every method row of the cell, and
#' `ref_sd / sqrt(ref_n_reps)` is the reference SE (AUDIT.md).
#'
#' @param df_ref A per-fold frame of the reference arm, from
#'   [load_sweep()].
#' @param spec Cell id or [model_entry()] entry; needs `$reference`.
#' @return A list with `method`, `column`, `S`, `per_fold` (data.frame
#'   `fold`, `elpd_ref_bar`, `n_reps_fold`), `per_rep` (data.frame
#'   `rep_id`, `total`), `ref_total`, `ref_sd`, `ref_n_reps` and
#'   `complete`.
#' @export
#' @examples
#' d <- data.frame(cell = "roaches_p", rep_id = rep(1:2, each = 2),
#'                 fold = rep(1:2, 2), elpd_cvbridge = c(-1, -2, -1.2, -1.8))
#' reference_per_fold(d, "roaches_p")$ref_total
reference_per_fold <- function(df_ref, spec) {
  spec <- resolve_model(spec)
  if (is.null(spec$reference) || is.null(spec$reference$method))
    stop(sprintf("reference_per_fold(%s): the cell declares no reference",
                 spec$id %||% "<unnamed>"))
  id <- spec$reference$method
  df_ref <- compose_hybrids(df_ref, spec)
  col <- .lb_elpd_col(id)
  if (!(col %in% names(df_ref)))
    stop(sprintf(paste0("reference_per_fold(%s): the reference arm has no ",
                        "`%s` (reference method %s)"), spec$id, col, id))

  v <- .lb_num_col(df_ref, col)
  fold <- suppressWarnings(as.integer(df_ref$fold))
  rep_id <- suppressWarnings(as.integer(df_ref$rep_id))
  bar <- tapply(v, fold, function(x) {
    x <- x[is.finite(x)]
    if (!length(x)) NA_real_ else mean(x)
  })
  nf <- tapply(v, fold, function(x) sum(is.finite(x)))
  per_fold <- data.frame(fold = as.integer(names(bar)),
                         elpd_ref_bar = as.numeric(bar),
                         n_reps_fold = as.integer(nf),
                         stringsAsFactors = FALSE)
  per_fold <- per_fold[order(per_fold$fold), , drop = FALSE]
  rownames(per_fold) <- NULL

  complete <- all(is.finite(per_fold$elpd_ref_bar))
  if (!complete)
    cat(sprintf(paste0("[audit] %s: the reference %s has no finite value on ",
                       "%d of %d fold(s); the cell total is not comparable\n"),
                spec$id, id, sum(!is.finite(per_fold$elpd_ref_bar)),
                nrow(per_fold)))
  ref_total <- if (complete) sum(per_fold$elpd_ref_bar) else NA_real_

  reps <- sort(unique(rep_id))
  expected <- nrow(per_fold)
  tot <- vapply(reps, function(r) {
    x <- v[rep_id == r]
    if (length(x) == expected && all(is.finite(x))) sum(x) else NA_real_
  }, numeric(1))
  per_rep <- data.frame(rep_id = as.integer(reps), total = tot,
                        stringsAsFactors = FALSE)
  good <- per_rep$total[is.finite(per_rep$total)]

  list(method = id, column = col,
       S = .lb_first(suppressWarnings(as.integer(df_ref$S)), NA_integer_),
       per_fold = per_fold, per_rep = per_rep,
       ref_total = ref_total,
       ref_sd = if (length(good) >= 2L) stats::sd(good) else NA_real_,
       ref_n_reps = length(good), complete = complete)
}

# ── 6. score_vs_reference ──────────────────────────────────────────────

#' Score one method's per-rep totals against the cell reference
#'
#' \deqn{err_r = total_r - \sum_f elpd\_ref\_bar[f]}
#'
#' with `elpd_ref_bar` the per-fold mean over reps
#' ([reference_per_fold()]). The method and the reference are fit with
#' independent MCMC seeds, so same-rep pairing would only add the
#' reference's own Monte Carlo noise to `sd`, `se` and `rmse`.
#'
#' Returns `NULL` when fewer than two reps have a finite error: a
#' cross-rep SD needs two reps.
#'
#' @param agg A frame from [aggregate_per_rep()].
#' @param ref A list from [reference_per_fold()], or a single number
#'   already holding the reference cell total.
#' @return A one-row data.frame with `n_reps`, `n_folds`, `bias`, `sd`,
#'   `se`, `rmse`, `mcse`, `mcse_sd_ratio`, `mcse_high`, `mcse_source`,
#'   `pct_flagged`, `bias_pred`, `rmse_pred`, `ref_sd` and
#'   `n_bias_pred_dropped_folds` (the (rep, fold) records that the
#'   per-rep sums of `bias_pred` left out); `NULL` when fewer than two
#'   reps are usable.
#' @export
#' @examples
#' agg <- data.frame(rep_id = 1:3, total = c(-10, -11, -12),
#'                   mcse_total = 0.5, mcse_source = "rss", n_folds = 2L,
#'                   pct_flagged = 0, bias_pred = NA_real_)
#' score_vs_reference(agg, list(ref_total = -11, ref_sd = 0.2,
#'                              ref_n_reps = 3L))$bias
score_vs_reference <- function(agg, ref) {
  if (!is.data.frame(agg) || !nrow(agg))
    stop("score_vs_reference(): `agg` must be a non-empty data.frame")
  ref_total <- if (is.list(ref)) ref$ref_total else suppressWarnings(as.numeric(ref))
  ref_sd <- if (is.list(ref)) ref$ref_sd %||% NA_real_ else NA_real_
  if (is.null(ref_total) || !length(ref_total) || !is.finite(ref_total))
    return(NULL)

  err <- suppressWarnings(as.numeric(agg$total)) - ref_total
  keep <- is.finite(err)
  if (sum(keep) < 2L) return(NULL)
  e <- err[keep]

  mc <- suppressWarnings(as.numeric(agg$mcse_total))[keep]
  mc <- mc[is.finite(mc)]
  mcse <- if (length(mc)) mean(mc) else NA_real_
  src <- unique(agg$mcse_source[keep])
  src <- src[!is.na(src)]
  bp <- suppressWarnings(as.numeric(agg$bias_pred))[keep]
  bp_ok <- is.finite(bp)
  bias_pred <- if (any(bp_ok)) mean(bp[bp_ok]) else NA_real_
  ## The folds that the per-rep sums left out, over the reps that enter
  ## `bias_pred`. NA when no rep has a predicted bias, and NA when the
  ## per-rep frame carries no count.
  has_nd <- "n_bias_pred_dropped" %in% names(agg)
  nd <- if (has_nd) suppressWarnings(as.integer(agg$n_bias_pred_dropped))[keep]
        else rep(NA_integer_, length(bp))
  n_bp_dropped <- if (has_nd && any(bp_ok) && !anyNA(nd[bp_ok]))
                    as.integer(sum(nd[bp_ok])) else NA_integer_
  pf <- suppressWarnings(as.numeric(agg$pct_flagged))[keep]
  pf <- pf[is.finite(pf)]

  sd_v <- stats::sd(e)
  data.frame(
    n_reps = sum(keep),
    n_folds = as.integer(round(mean(agg$n_folds[keep]))),
    bias = mean(e),
    sd = sd_v,
    se = sd_v / sqrt(length(e)),
    rmse = sqrt(mean(e^2)),
    mcse = mcse,
    mcse_sd_ratio = if (is.finite(mcse) && is.finite(sd_v) && sd_v > 0)
      mcse / sd_v else NA_real_,
    ## An independent self-certification flag, not part of the verdict.
    mcse_high = isTRUE(is.finite(mcse) && mcse > .LB_SIGNAL_NAT),
    mcse_source = if (length(src)) paste(src, collapse = "+") else NA_character_,
    ## Reps whose RSS MCSE left out a fold with a finite elpd and a
    ## non-finite MCSE: their `mcse` understates the cell-total MCSE.
    n_mcse_dropped_reps = if ("n_mcse_dropped" %in% names(agg))
      sum(agg$n_mcse_dropped[keep] > 0L, na.rm = TRUE) else 0L,
    pct_flagged = if (length(pf)) mean(pf) else NA_real_,
    bias_pred = bias_pred,
    ## The predicted RMSE from the method's own bias predictor and MCSE.
    rmse_pred = if (is.finite(bias_pred) && is.finite(mcse))
      sqrt(bias_pred^2 + mcse^2) else NA_real_,
    ref_sd = if (length(ref_sd)) ref_sd else NA_real_,
    n_bias_pred_dropped_folds = n_bp_dropped,
    stringsAsFactors = FALSE)
}

# ── 7. verdict and diag_OK ─────────────────────────────────────────────

## The verdict rule on `abs(bias)` (AUDIT.md).
#' @noRd
.lb_verdict_for <- function(abs_bias, sd_high = FALSE) {
  if (!length(abs_bias) || is.na(abs_bias)) return(NA_character_)
  if (abs_bias < 1) {
    if (isTRUE(sd_high)) return("high-sd")
    return("OK")
  }
  if (abs_bias < 2) return("borderline")
  "BAD"
}

## The `diag_OK` rubric (AUDIT.md). One rule for every cell class.
#' @noRd
.lb_diag_correct <- function(abs_bias, pct_flagged, sd_signal = FALSE,
                             mcse_signal = FALSE) {
  if (!length(pct_flagged) || !length(abs_bias) ||
      is.na(pct_flagged) || is.na(abs_bias)) return("N/A")
  if (pct_flagged == 0) {
    if (isTRUE(sd_signal) && abs_bias < 1) "high-sd-noflag"
    else if (abs_bias < 2) "YES"
    else "NO"
  } else {
    if (abs_bias < 1) {
      if (isTRUE(sd_signal)) "TP"
      else if (!isTRUE(mcse_signal)) "YES"
      else "FP"
    } else "YES"
  }
}

#' Add the verdict and the `diag_OK` rubric to a score frame
#'
#' Two axes (AUDIT.md). The verdict answers "is the mean acceptable?":
#'
#' | `abs(bias)` | verdict |
#' |---|---|
#' | `< 1` | `OK`, downgraded to `high-sd` when `sd > 1` |
#' | `1` to `< 2` | `borderline` |
#' | `>= 2` | `BAD` |
#'
#' `diag_OK` answers "did the diagnostic fire when it should have?" with
#' the six codes `YES` / `TP` / `FP` / `high-sd-noflag` / `NO` / `N/A`.
#' `NO` is the bad case: no flag fired and `abs(bias) >= 2`. The two
#' signals are `sd_signal = (sd > 1)` and
#' `mcse_signal = (is.finite(mcse) && mcse > 1)`.
#'
#' One rule for every cell class.
#'
#' @param scores A data.frame with `bias`, `sd`, `mcse` and
#'   `pct_flagged`, typically rows from [score_vs_reference()].
#' @return `scores` with the character columns `verdict` and `diag_OK`
#'   added.
#' @export
#' @examples
#' verdict(data.frame(bias = 0.2, sd = 0.3, mcse = 0.1, pct_flagged = 0))
verdict <- function(scores) {
  if (!is.data.frame(scores) || !nrow(scores))
    stop("verdict(): `scores` must be a non-empty data.frame")
  need <- c("bias", "sd", "mcse", "pct_flagged")
  miss <- setdiff(need, names(scores))
  if (length(miss))
    stop(sprintf("verdict(): missing column(s): %s",
                 paste(miss, collapse = ", ")))
  i <- seq_len(nrow(scores))
  ab <- abs(suppressWarnings(as.numeric(scores$bias)))
  sd_signal <- suppressWarnings(as.numeric(scores$sd)) > .LB_SIGNAL_NAT
  mc <- suppressWarnings(as.numeric(scores$mcse))
  mcse_signal <- is.finite(mc) & mc > .LB_SIGNAL_NAT
  pf <- suppressWarnings(as.numeric(scores$pct_flagged))

  scores$verdict <- vapply(i, function(j)
    .lb_verdict_for(ab[j], isTRUE(sd_signal[j])), character(1))
  scores$diag_OK <- vapply(i, function(j)
    .lb_diag_correct(ab[j], pf[j], isTRUE(sd_signal[j]),
                     isTRUE(mcse_signal[j])), character(1))
  scores
}

# ── 8. audit_table ─────────────────────────────────────────────────────

## Which registry methods the loaded frame can score.
#' @noRd
.lb_methods_present <- function(df, spec) {
  Filter(function(id) {
    if (!.method_valid_for(id, spec)) return(FALSE)
    ## A user method also needs the program of its `requires_program`
    ## role. A derived row has the role of its component
    ## (`.lb_check_user_methods()`), so an old column in the per-rep
    ## files does not give the row a score on a cell without it.
    if (identical(.lb_find_method(id)$family, "user") &&
          !.method_program_for(id, spec)) return(FALSE)
    .lb_elpd_col(id) %in% names(df)
  }, names(.lb_method_set()))
}

## The self-audit rule: a method that is the cell's reference, or a
## component of a composite reference, is not scored as a method on that
## cell at the reference's own S. That score would compare the reference
## with itself. At a lower method S (S = 4000 against the S = 16000
## reference) the family is scored: the audit reports the reference
## estimator's own finite-S error and its interval calibration
## (`reference_coverage`, `reference_mcse*`). `.lb_audit_cell()` applies
## the rule.
#' @noRd
.lb_reference_family <- function(spec) {
  id <- spec$reference$method %||% NULL
  if (is.null(id)) return(character(0))
  entry <- .lb_find_method(id)
  if (!is.null(entry) && identical(entry$kind, "composite"))
    c(id, entry$components)
  else id
}

## The (k, bias) column pair of the brute dangerous-fold rule
## (METHODS.md), in order of preference:
##   1. the truncGPD Pareto-k and the hybrid bias predictor, when both
##      have a finite value;
##   2. for per-rep files without those two columns, the
##      raw likelihood Pareto-k and the `p_max = Inf` bias column, when
##      the bias has a finite value.
## NULL when neither pair applies. The `brute` %flag
## (`.lb_flag_fired()`) and the per-cell dangerous-fold count
## (`.lb_dangerous_bf_folds()`) both use this one choice.
#' @noRd
.lb_bf_danger_cols <- function(df) {
  kt <- .lb_num_col(df, "k_truncgpd_brute")
  bh <- .lb_num_col(df, "bias_jensen_truncgpd_brute_hybrid")
  if (any(is.finite(kt)) && any(is.finite(bh)))
    return(list(k = kt, b = bh,
                rule = paste0("k_truncgpd_brute > 0.7 & ",
                              "abs(bias_jensen_truncgpd_brute_hybrid) > 1")))
  bb <- .lb_num_col(df, "bias_jensen_truncgpd_brute")
  if ("k_brute" %in% names(df) && any(is.finite(bb)))
    return(list(k = .lb_num_col(df, "k_brute"), b = bb,
                rule = paste0("k_brute > 0.7 & ",
                              "abs(bias_jensen_truncgpd_brute) > 1")))
  NULL
}

## Per-cell count of dangerous brute folds (AUDIT.md §3.4): the
## records that the `brute` %flag fires on, with the column pair
## of `.lb_bf_danger_cols()`. NA when no pair applies or no record has
## both values, so "no brute-force data" never reads as zero.
#' @noRd
.lb_dangerous_bf_folds <- function(df) {
  d <- .lb_bf_danger_cols(df)
  if (is.null(d)) return(NA_integer_)
  keep <- is.finite(d$k) & is.finite(d$b)
  if (!sum(keep)) return(NA_integer_)
  as.integer(sum(keep & d$k > .LB_FLAG_K & abs(d$b) > 1))
}

## Does one arm directory carry a per-rep file of the cell `id`?
##
## The name rule is the rule of `load_sweep()`: `<id>_rep<N>.rds` with
## any number of digits. A sidecar (`<id>_rep<N>_ij.rds`), a checkpoint
## directory and a heartbeat do not count.
#' @noRd
.lb_au_arm_has_reps <- function(dir, id) {
  f <- list.files(dir, pattern = "_rep[0-9]+\\.rds$")
  any(sub("_rep[0-9]+\\.rds$", "", f) == id)
}

## The tag of each sweep directory of one cell at one S: the `_<tag>`
## suffix of `<cell>/S<S>_<tag>`, and `""` for the untagged directory.
## The one parser of an arm name.
#' @noRd
.lb_au_arm_tags <- function(dirs, S) {
  sub(sprintf("^S%d_?", as.integer(S)), "", basename(dirs))
}

## The sort key of a list of arm tags: the position in `priority`, then
## the unknown tags, then the tags of `last`. `order(rank, tags)` puts
## an unknown tag after every listed one, alphabetically.
##
## The callers give their own `priority`, because the preferred arm is
## not the same question in each: `.lb_arms_for_method()` wants the
## cheapest arm that carries a method, and `.lb_drift_arm()` wants the
## arm that carries the reference column.
#' @noRd
.lb_au_arm_rank <- function(tags, priority, last = LB_ARM_LAST) {
  rank <- match(tags, priority)
  rank[is.na(rank)] <- length(priority) + 1L
  rank[tags %in% last] <- length(priority) + 2L
  rank
}

## Every sweep directory of one cell at one S, tagged or not.
##
## `resume_dir_for(spec, S)` gives `<cell>/S<S>`, but a sweep carries a
## tag: the queue writes `<cell>/S<S>_<tag>` (`slow`, `fast`, `bal`,
## `bfmm`, `isc`, `intloo`, `cwam`, `ref`, `ij`). The methods of one cell
## at one S are therefore in several directories, and a read of only
## `<cell>/S<S>` finds nothing on a real tree. The untagged directory
## comes first, then the tags in alphabetical order, so a tree that
## uses `S<S>` alone works too.
#' @noRd
.lb_sweep_dirs <- function(root, spec, S) {
  spec <- resolve_model(spec)
  base <- dirname(resume_dir_for(spec, S, root = root))
  hit <- list.files(base, pattern = sprintf("^S%d(_.+)?$", as.integer(S)),
                    include.dirs = TRUE, full.names = TRUE)
  hit <- hit[dir.exists(hit)]
  if (!length(hit)) return(character(0))
  tags <- .lb_au_arm_tags(hit, S)
  hit[order(nzchar(tags), tags)]
}

## Load every arm of one cell at one S: `load_sweep()` + the composition
## of the composites, named by tag ("" for the untagged directory). The
## `"ij"` attribute of each arm stays, because `aggregate_per_rep()`
## reads it per arm.
#' @noRd
.lb_load_arms <- function(root, spec, S) {
  spec <- resolve_model(spec)
  dirs <- .lb_sweep_dirs(root, spec, S)
  if (!length(dirs)) return(list())
  out <- lapply(dirs, function(d) {
    ## An arm that holds only IJ sidecars, checkpoint directories or a
    ## heartbeat is a sweep that has assembled no rep yet. That is not an
    ## error; skip the arm without a message.
    if (!.lb_au_arm_has_reps(d, spec$id)) return(NULL)
    ## A post-MM patch that does not fit its arm stops the audit: with the
    ## arm left out, the audit would score the method from another arm.
    raw <- tryCatch(load_sweep(d), error = function(e) {
      if (grepl(.LB_POSTMM_PATCH_FILE, conditionMessage(e), fixed = TRUE))
        stop(conditionMessage(e), call. = FALSE)
      cat(sprintf("[audit] %s: arm %s unreadable (%s)\n", spec$id,
                  basename(d), conditionMessage(e)))
      NULL
    })
    if (is.null(raw) || !nrow(raw)) return(NULL)
    df <- compose_hybrids(raw, spec)
    attr(df, "ij") <- attr(raw, "ij")
    attr(df, "arm_dir") <- d
    df
  })
  names(out) <- .lb_au_arm_tags(dirs, S)
  Filter(Negate(is.null), out)
}

## Check the user methods of the loaded arms against the record in the
## sweep manifest of each arm, and report the method columns that no
## entry describes.
##
## `_sweep_manifest.json` records, per user method of the sweep, the md5
## of its `estimate` function (`lb_sweep_user_methods()`). The audit
## warns and continues when the entry of this call has another md5, or
## when the manifest has no record of the method: the numbers of the arm
## then come from an estimator that the entry does not describe. Each
## manifest is read once, and only for an arm that carries the `elpd_`
## column of a user method.
##
## The audit writes one log line per cell and id for an `elpd_<id>`
## column whose id is neither built in nor given in `methods`. It cannot
## read the columns, the MCSE or the flag rule of that method, so it
## skips the method (`.lb_methods_present()`).
#' @noRd
.lb_audit_user_method_check <- function(spec, arms) {
  .lb_audit_unknown_methods(spec, arms)
  um <- .lb_user_methods()
  if (!length(um) || !length(arms)) return(invisible(NULL))
  md5 <- .lb_user_method_md5s()
  short <- function(x) substr(as.character(x), 1L, 8L)
  for (tag in names(arms)) {
    df <- arms[[tag]]
    ## A derived row has no `estimate` function and no digest. Its
    ## numbers come from its component, and the component is checked
    ## here, so a derived id is left out.
    ids <- Filter(function(id)
      !identical(um[[id]]$kind, "derived") &&
        sprintf("elpd_%s", id) %in% names(df), names(um))
    if (!length(ids)) next
    dir <- attr(df, "arm_dir") %||% NA_character_
    where <- if (is.na(dir)) "?" else basename(dir)
    mf <- if (is.na(dir)) NA_character_ else file.path(dir, "_sweep_manifest.json")
    rec <- if (!is.na(mf) && file.exists(mf))
             tryCatch(jsonlite::read_json(mf, simplifyVector = TRUE)$user_methods,
                      error = function(e) NULL)
    for (id in ids) {
      was <- as.character((rec %||% list())[[id]]$estimate_md5 %||% NA_character_)
      if (is.na(was))
        lb_log(paste0("audit WARNING: %s / arm %s: the sweep manifest records no ",
                      "definition of method %s; the estimator of this output is ",
                      "not known"), spec$id, where, id)
      else if (!identical(was, md5[[id]]))
        lb_log(paste0("audit WARNING: %s / arm %s: method %s ran with another ",
                      "definition (manifest estimate_md5 %s, the given entry %s)"),
               spec$id, where, id, short(was), short(md5[[id]]))
    }
  }
  invisible(NULL)
}

## The moment-matching tail rule that the sweep manifest of one arm
## records for `id`, or `"ess"` when it records none: output without a
## record comes from the rule of `loo::loo_moment_match()`
## (`lb_mm_tail_conflict()` reads a missing record the same way).
#' @noRd
.lb_arm_tail_reff <- function(dir, id) {
  mf <- if (is.null(dir) || !length(dir) || is.na(dir[[1L]])) NA_character_
        else file.path(dir, "_sweep_manifest.json")
  rec <- if (!is.na(mf) && file.exists(mf))
           tryCatch(jsonlite::read_json(mf,
                                        simplifyVector = TRUE)$method_settings,
                    error = function(e) NULL)
  v <- (rec %||% list())[[id]]$tail_reff
  if (is.null(v) || !length(v) || is.na(v[[1L]])) "ess" else as.character(v[[1L]])
}

## One log line per cell and id when two arms of the cell hold the
## output of two moment-matching tail rules. The rule changes the elpd,
## the MCSE and the Pareto-k of every fold where MM runs, so such arms
## are not one method (`METHODS.md` §4). The audit scores the row in
## the arm of `LB_ARM_PRIORITY` and states the mixture.
#' @noRd
.lb_audit_tail_check <- function(spec, arms) {
  if (!length(arms)) return(invisible(NULL))
  for (id in .lb_tail_reff_ids(names(.lb_method_set()))) {
    hits <- Filter(function(df) sprintf("elpd_%s", id) %in% names(df), arms)
    if (length(hits) < 2L) next
    rules <- vapply(hits, function(df)
      .lb_arm_tail_reff(attr(df, "arm_dir"), id), character(1))
    if (length(unique(rules)) < 2L) next
    lb_log(paste0("audit WARNING: %s: method %s has output of two ",
                  "moment-matching tail rules in one cell (%s); those arms ",
                  "are not comparable"),
           spec$id, id,
           paste(sprintf("arm %s: %s", names(hits), rules), collapse = ", "))
  }
  invisible(NULL)
}

## The tail rule behind every scored row of a moment-matching method:
## one row per (cell, method) with the arm that scored it and the rule
## that the manifest of that arm records. NULL when the table has no
## such row. One id scored from two rules in one audit gives one log
## line: its rows are then not comparable across the cells.
#' @noRd
.lb_audit_tail_provenance <- function(root, tbl, S) {
  ids <- .lb_tail_reff_ids(unique(as.character(tbl$method)))
  if (!length(ids)) return(NULL)
  sub <- tbl[tbl$method %in% ids, c("cell", "method", "arm"), drop = FALSE]
  if (!nrow(sub)) return(NULL)
  sub$tail_reff <- vapply(seq_len(nrow(sub)), function(i)
    .lb_arm_tail_reff(resume_dir_for(resolve_model(sub$cell[[i]]), S,
                                     tag = sub$arm[[i]], root = root),
                      sub$method[[i]]), character(1))
  rownames(sub) <- NULL
  for (id in unique(sub$method)) {
    r <- sub[sub$method == id, , drop = FALSE]
    if (length(unique(r$tail_reff)) < 2L) next
    lb_log(paste0("audit WARNING: method %s is scored with two ",
                  "moment-matching tail rules in one audit (%s); its rows ",
                  "are not comparable"),
           id, paste(sprintf("%s/%s: %s", r$cell, r$arm, r$tail_reff),
                     collapse = ", "))
  }
  sub
}

## One log line per cell and id for every `elpd_` column of the arms
## that this process cannot score. `elpd_<id>` names the method of every
## column set (`method_columns()`), so such a column is the output of a
## user method whose entry the call does not give.
#' @noRd
.lb_audit_unknown_methods <- function(spec, arms) {
  if (!length(arms)) return(invisible(NULL))
  set <- .lb_method_set()
  known <- names(set)
  ## Every column of a method of this call. An `elpd_` column of a
  ## method that the call knows is not an unscored method: an estimator
  ## can write `elpd_<derived id>`, the own column of a derived row, and
  ## that row is scored when the caller gives its entry.
  known_cols <- unlist(lapply(set, function(e) e$columns), use.names = FALSE)
  cols <- unique(unlist(lapply(arms, function(df)
    grep("^elpd_", names(df), value = TRUE))))
  cols <- setdiff(cols %||% character(0), known_cols)
  ids <- setdiff(sub("^elpd_", "", cols), known)
  for (id in sort(ids))
    lb_log(paste0("audit: %s: the per-rep files carry elpd_%s of a method that ",
                  "is neither built in nor given; the audit skips it. Give its ",
                  "method_entry() in `methods` (--methods-file) to score it."),
           spec$id, id)
  invisible(NULL)
}

## Tag preference when several arms carry one method. The ordinary
## method arms come first, in the queue's own order of cost. The `ij`
## arm is last: that sweep produces the covariance-aware cell-total MCSE
## in its sidecar, and no second elpd. The IJ value is still the default
## MCSE of a row that an ordinary arm scored. `.lb_audit_cell()` passes
## the sidecars of the `ij` arm to `aggregate_per_rep()`, and
## `mcse_source` records it. An unknown tag sorts after the listed ones,
## alphabetically.
##
## The caller (`.lb_audit_cell()`) tries the arms in this order and keeps
## the first that gives a usable score. It records that arm in the `arm`
## column and prints each fallback, so the arm of every row is known.
##
## `mm` is first: it carries `psis` and `psis_mm` on one set of fits, on
## the 15 non-integrated LOO cells at 100 reps. Its `k_F` is the Pareto-k
## of the integrand at the draws of the post-MM weights, and its MCSE is
## the MCSE that loo returns. The `fast` and `pmm` arms of these cells
## have neither, so `mm` replaces their PSIS and MM columns. `psis` in
## the same arm gives `psis_mm` its hybrid bias predictor and its
## cell-level flag override.
##
## `pmm` is next: `psis;psis_mm` on lsat, Mh and Mth at 100 reps, with
## the bias predictor columns (on lsat the `fast` arm has only 20 reps).
## The `pred` arms (20-rep arms) are not listed, so they sort after every
## listed tag. `audit_table(arm_priority = )` puts them first for an
## audit of those arms only. `balp` (`mixis_bal` with its bias predictor
## on five LOGO cells), `mixp` (`mixis` and `mixis_bal` with their bias
## predictors on phase2a and phase3) and `intmm` (`psis_int_an` and
## `psis_mm_int_an` on one set of fits, pupil_group) come before `fast`
## and `bal`, so they replace those columns of the `fast` and `bal` arms.
LB_ARM_PRIORITY <- c("mm", "pmm", "balp", "mixp", "intmm", "slow", "fast", "bal",
                     "bfmm", "cwam", "isc", "intloo", "ref", "")

## The arm that is never preferred for scoring, whatever else exists.
LB_ARM_LAST <- "ij"

## The arms that carry one method, best first, or an empty list. An
## unknown tag sorts after the listed ones and still before `ij`.
#' @noRd
.lb_arms_for_method <- function(arms, method, spec,
                                priority = LB_ARM_PRIORITY,
                                last = LB_ARM_LAST) {
  has <- vapply(arms, function(df) method %in% .lb_methods_present(df, spec),
                logical(1))
  if (!any(has)) return(list())
  cand <- arms[has]
  rank <- .lb_au_arm_rank(names(cand), priority, last)
  cand[order(rank, names(cand))]
}

## Merge two lists of IJ sidecars keyed by rep id. For a rep in both
## lists, the result has the header fields of the `first` sidecar and the
## union of the method records; a method with a record in both takes the
## record of `first`. A NULL record does not replace a record. The audit
## reads only the method records. A rep in one list keeps its sidecar
## unchanged. So the `psis_mm`
## record of a scoring arm is found also when the `ij` arm has a sidecar
## of the same rep with only the bridge records.
#' @noRd
.lb_merge_ij <- function(first, second) {
  out <- second %||% list()
  for (k in names(first %||% list())) {
    a <- first[[k]]
    b <- out[[k]]
    if (is.null(a)) next
    if (!is.null(b)) {
      terms <- b$terms %||% list()
      for (id in names(a$terms %||% list()))
        if (!is.null(a$terms[[id]])) terms[[id]] <- a$terms[[id]]
      a$terms <- terms
    }
    out[[k]] <- a
  }
  out
}

## Score method `m` of one cell in its arms. Try the arms in preference
## order (`LB_ARM_PRIORITY`, `ij` last) and keep the first that scores.
## A fallback is printed with the reason, and the arm that produced the
## row is returned for the `arm` column. `score` maps the per-rep
## aggregate to a scored row, or NULL when fewer than 2 reps are usable.
## Returns `list(sc, agg, df, arm)`, or NULL (no arm, or no arm scores;
## the second case is printed).
#' @noRd
.lb_score_in_arms <- function(spec, arms, m, arm_priority, ij_sidecars, score) {
  cand <- .lb_arms_for_method(arms, m, spec, priority = arm_priority)
  if (!length(cand)) return(NULL)
  for (i in seq_along(cand)) {
    df_i <- cand[[i]]
    ## The sidecars of the IJ sweep are the default cell-total MCSE of
    ## this method, whichever arm scores the elpd. Per rep and per
    ## method, their record comes before the record of the own sidecar
    ## of the scoring arm; a method that only the own sidecar holds keeps
    ## that record (`.lb_merge_ij()`). `aggregate_per_rep()` falls back
    ## to the per-rep cell-total column and then to the RSS;
    ## `mcse_source` records which one it used.
    agg_i <- aggregate_per_rep(df_i, m, ij = .lb_merge_ij(
      ij_sidecars, attr(df_i, "ij") %||% list()))
    sc_i <- score(agg_i)
    if (!is.null(sc_i)) {
      if (i > 1L)
        cat(sprintf(paste0("[audit] %s / %s: arm %s gave fewer than 2 ",
                           "usable rep(s); scored in %s instead\n"),
                    spec$id, m, names(cand)[[1L]], names(cand)[[i]]))
      return(list(sc = sc_i, agg = agg_i, df = df_i, arm = names(cand)[[i]]))
    }
  }
  cat(sprintf(paste0("[audit] %s / %s: skipped, fewer than 2 usable ",
                     "rep(s) in any arm (%s)\n"), spec$id, m,
              paste(names(cand), collapse = " ")))
  NULL
}

## The first part of the audit of one cell, shared by the audit against
## a reference and the audit without one: load every tag arm at `S`,
## check the user methods and the moment-matching tail rules, and
## collect what every row of the cell needs.
##
## NULL when the cell has no arm; the skip is printed. The IJ sidecars
## are returned and not announced, because only the audit against a
## reference prints that line.
#' @noRd
.lb_au_prep_cell <- function(root, spec, S) {
  arms <- .lb_load_arms(root, spec, S)
  if (!length(arms)) {
    cat(sprintf("[audit] %s: skipped, no method sweep at %s/S%d*\n", spec$id,
                file.path(root, spec$id), as.integer(S)))
    return(NULL)
  }
  .lb_audit_user_method_check(spec, arms)
  .lb_audit_tail_check(spec, arms)
  ## The dangerous-fold count comes from whichever arm carries `brute`;
  ## NA when no arm does, so "no brute row" never reads as "zero
  ## dangerous folds".
  dang <- vapply(arms, .lb_dangerous_bf_folds, integer(1))
  dang <- dang[!is.na(dang)]
  list(arms = arms,
       present = unique(unlist(lapply(arms, .lb_methods_present,
                                      spec = spec))),
       dang = if (length(dang)) max(dang) else NA_integer_,
       ij = attr(arms[["ij"]], "ij") %||% list())
}

## The `provenance` attribute of an audit table, with and without a
## reference. Provenance is an attribute and not a column: dplyr drops
## attributes, and a column adds an extra column to every downstream
## schema. `ref_S` is NA for a table without a reference.
#' @noRd
.lb_au_provenance <- function(root, tbl, cells, methods, S, ref_S,
                              arm_priority) {
  list(root = root, built_at = Sys.time(),
       package = tryCatch(as.character(utils::packageVersion("loobench")),
                          error = function(e) NA_character_),
       S = as.integer(S), ref_S = as.integer(ref_S),
       cells = cells, methods = methods %||% "all present",
       arm_priority = arm_priority,
       ## The ids of the user cells (model_entry() objects given to the
       ## call), character(0) without any.
       user_cells = names(.lb_user_cells()),
       ## The user methods (method_entry() objects given to the call):
       ## their ids, the md5 of each `estimate` function named by id,
       ## and their methods file. character(0) and NA without any.
       user_methods = .lb_user_method_ids(),
       user_methods_md5 = .lb_user_method_md5s(),
       methods_file = .lb_user_methods_file(),
       ## The moment-matching tail rule behind every scored row of such
       ## a method: one row per (cell, method, arm). NULL without such a
       ## row.
       method_settings = .lb_audit_tail_provenance(root, tbl, S))
}

## The first columns of an audit row. `arm` is the tag of
## `<cell>/S<S>_<tag>`, `""` for an untagged directory. The order of
## preference is `LB_ARM_PRIORITY`; `ij` is never preferred.
#' @noRd
.lb_au_row_head <- function(spec, S, method, arm) {
  data.frame(cell = spec$id, class = spec$class, fold_kind = spec$fold_kind,
             S = as.integer(S), method = method, arm = arm,
             stringsAsFactors = FALSE)
}

## The MCSE columns of an audit row.
#' @noRd
.lb_au_row_mcse <- function(sc) {
  data.frame(tot_mcse = sc$mcse, mcse_source = sc$mcse_source,
             n_mcse_dropped_reps = sc$n_mcse_dropped_reps,
             mcse_vs_sd = sc$mcse_sd_ratio, mcse_high = sc$mcse_high,
             stringsAsFactors = FALSE)
}

## The diagnostic columns of an audit row. `sd_vs_psis` is filled per
## cell after the rows of the cell are bound.
#' @noRd
.lb_au_row_flags <- function(fr, dang) {
  data.frame(pct_flagged = fr$pct, flag_rule = fr$rule %||% NA_character_,
             hostile_override = fr$hostile_override,
             sd_vs_psis = NA_real_, n_dangerous_brute_folds = dang,
             stringsAsFactors = FALSE)
}

## Every method row of one cell, or NULL when the cell is skipped.
#' @noRd
.lb_audit_cell <- function(root, cell, methods, S, ref_S,
                           arm_priority = LB_ARM_PRIORITY) {
  spec <- resolve_model(cell)
  ## A cell with no reference is skipped and the skip is stated, so it
  ## is never read as a missing sweep.
  if (is.null(spec$reference)) {
    cat(sprintf(paste0("[audit] %s: skipped, the registry declares no ",
                       "reference for this cell\n"), spec$id))
    return(NULL)
  }
  ## The methods of one cell at one S are in several tag arms
  ## (`.lb_sweep_dirs()`), so the audit loads every arm and scores each
  ## method in the arm that carries it.
  prep <- .lb_au_prep_cell(root, spec, S)
  if (is.null(prep)) return(NULL)
  arms <- prep$arms
  present <- prep$present

  ## Read the S = 16000 reference arm when it exists, else fall back to
  ## the method's own S, and record in the `ref` column which arm was read.
  ## The reference is in the `ref` tag; any other arm at `ref_S` is
  ## the fallback.
  ref_arms <- .lb_load_arms(root, spec, ref_S)
  used_S <- as.integer(ref_S)
  if (!length(ref_arms)) {
    cat(sprintf(paste0("[audit] %s: no reference arm at S = %d; falling back ",
                       "to the method arm S = %d. The `ref` tag records it\n"),
                spec$id, as.integer(ref_S), as.integer(S)))
    ref_arms <- arms
    used_S <- as.integer(S)
  }
  ref_df <- if ("ref" %in% names(ref_arms)) ref_arms[["ref"]] else ref_arms[[1L]]
  ## `reference_per_fold()` stops with an error when the arm carries no
  ## reference column. That is a missing arm and not a defect, so the
  ## cell is skipped with the reason, like every other skip here.
  ref <- tryCatch(reference_per_fold(ref_df, spec), error = function(e) {
    cat(sprintf("[audit] %s: skipped, reference arm %s unusable: %s\n",
                spec$id, basename(attr(ref_df, "arm_dir") %||% "?"),
                conditionMessage(e)))
    NULL
  })
  if (is.null(ref)) return(NULL)
  ref_label <- sprintf("%s@S%d", ref$method, used_S)

  ## The reference family is left out only where it would be scored
  ## against itself: at the reference's own S (`used_S`), which includes
  ## the fallback where the method arm is the reference.
  self_ref <- if (as.integer(S) >= used_S) .lb_reference_family(spec) else character(0)
  use <- setdiff(methods %||% present, self_ref)
  use <- intersect(use, present)
  if (!length(use)) {
    cat(sprintf("[audit] %s: skipped, no scorable method in %s\n", spec$id,
                paste(names(arms), collapse = "/")))
    return(NULL)
  }
  dang <- prep$dang

  ## The sidecars of the IJ sweep, keyed by rep id. They are the default
  ## cell-total MCSE of every bridge method of this cell, even when an
  ## ordinary arm scores the elpd: the IJ sweep runs the same reps of the
  ## same cell at the same S again, for this number only (AUDIT.md). An
  ## arm that produced no sidecar contributes nothing.
  ij_sidecars <- prep$ij
  if (length(ij_sidecars))
    cat(sprintf("[audit] %s: %d IJ sidecar(s) from the ij arm are the default cell-total MCSE\n",
                spec$id, length(ij_sidecars)))

  rows <- lapply(use, function(m) {
    r <- .lb_score_in_arms(spec, arms, m, arm_priority, ij_sidecars,
                           function(agg) score_vs_reference(agg, ref))
    if (is.null(r)) return(NULL)
    sc <- r$sc
    df <- r$df
    used_arm <- r$arm
    fr <- .lb_flag_rate(df, m, hostile = TRUE)
    sc$pct_flagged <- fr$pct
    sc <- verdict(sc)
    cbind(.lb_au_row_head(spec, S, m, used_arm),
          data.frame(
            ref = ref_label, ref_S = used_S, ref_sd = ref$ref_sd,
            ref_n_reps = as.integer(ref$ref_n_reps),
            n_reps = as.integer(sc$n_reps), n_folds = as.integer(sc$n_folds),
            tot_bias = sc$bias, tot_bias_pred = sc$bias_pred,
            tot_sd = sc$sd, tot_se = sc$se, tot_rmse = sc$rmse,
            stringsAsFactors = FALSE),
          .lb_au_row_mcse(sc),
          data.frame(rmse_pred = sc$rmse_pred, stringsAsFactors = FALSE),
          .lb_au_row_flags(fr, dang),
          data.frame(verdict = sc$verdict, diag_OK = sc$diag_OK,
                     stringsAsFactors = FALSE),
          ## Last column: the position of every other column stays.
          data.frame(
            n_bias_pred_dropped_folds = sc$n_bias_pred_dropped_folds,
            stringsAsFactors = FALSE))
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  ## `sd_vs_psis` is the cell's noise scale: this method's cross-rep
  ## SD in units of the `psis` row's SD. NA where the cell has no `psis`
  ## row.
  base <- out$tot_sd[out$method == "psis"]
  if (length(base) == 1L && is.finite(base) && base > 0)
    out$sd_vs_psis <- out$tot_sd / base
  out
}

#' The unified audit table
#'
#' One table for every cell, with one row per `(cell, method)` at one
#' method `S`.
#'
#' For each cell: read the method sweep, compose the composites, build
#' the per-fold reference from the reference arm, aggregate per rep,
#' score, and apply the verdict and the `diag_OK` rubric.
#'
#' # What is skipped
#'
#' * a cell whose registry entry has `reference = NULL` (the three
#'   `verbagg_m*` cells);
#' * a cell with no sweep directory at `S`;
#' * at the reference's own S, the cell's reference method and, for a
#'   composite reference, its components (the self-audit rule);
#' * a method with fewer than two usable reps.
#'
#' Every skip is printed. A missing reference must never be readable as
#' a missing sweep.
#'
#' # The `ref` column
#'
#' `<method id>@S<S>`, the estimator and the draw count of the arm the
#' row was scored against (AUDIT.md). The reference is normally
#' `S = 16000`. When that arm is absent, the audit uses the method arm
#' and the tag records it, so a same-S fallback cannot pass for a
#' converged reference. `ref_S` carries the same number as an integer,
#' so no downstream code parses the string.
#'
#' # The `n_bias_pred_dropped_folds` column
#'
#' `tot_bias_pred` is the mean over reps of a per-rep SUM over the folds
#' with a finite bias predictor. The last column counts the (rep, fold)
#' records that those sums left out, over the reps that enter
#' `tot_bias_pred`. It is 0 when every fold of every such rep is finite,
#' and `NA` when the row has no predicted bias (AUDIT.md §2.6).
#'
#' @param root Results root holding `<cell>/S<S>` directories.
#' @param cells Cell ids to score.
#' @param methods `NULL` (score every method the sweep carries), method
#'   ids (score those ids only), [method_entry()] objects, or a list of
#'   ids and entries (for example the result of [read_methods()]). The
#'   call registers an entry, so the audit reads the columns, the `flag`
#'   rule (AUDIT.md §3.2) and the MCSE of that method. Ids restrict the
#'   scored set; entries alone do not: they add their ids to the methods
#'   of the per-rep files. The audit skips a user method whose columns
#'   are in the per-rep files when this argument does not give its
#'   entry.
#' @param S Method draw count (4000 in the deliverable).
#' @param ref_S Reference draw count (16000; REFERENCES.md).
#' @param arm_priority Tag preference when several arms carry a method;
#'   the default is `LB_ARM_PRIORITY`. A validation audit puts its own tag
#'   first, e.g. `c("pred", LB_ARM_PRIORITY)`.
#' @return A data.frame with 31 columns (see AUDIT.md §1.5 and
#'   GLOSSARY.md §4), with
#'   `attr(, "provenance")` recording the root, the time and the
#'   arguments. For the user methods it records
#'   `user_methods` (the ids), `user_methods_md5` (the md5 of each
#'   `estimate` function, named by id) and `methods_file` (the methods
#'   file, `NA` for an entry that a session builds).
#' @export
#' @examples
#' # audit_table("refs_loobench", cells = "sleep", S = 4000)
audit_table <- function(root = lb_config()$refs_root,
                        cells = registry_ids(), methods = NULL,
                        S = 4000L, ref_S = 16000L,
                        arm_priority = LB_ARM_PRIORITY) {
  if (!is.character(cells) || !length(cells))
    stop("audit_table(): `cells` must be a non-empty character vector")
  ## Register the user methods before any column is read:
  ## `.lb_methods_present()` and `.lb_flag_fired()` both read the method
  ## set of this process.
  ma <- .lb_audit_methods_arg(methods, "audit_table()")
  on.exit(.lb_pop_methods(ma$old), add = TRUE)
  arm_priority <- unique(as.character(arm_priority))
  parts <- lapply(cells, function(c)
    .lb_audit_cell(root, c, ma$ids, S, ref_S, arm_priority = arm_priority))
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) {
    cat("[audit] no cell produced a row\n")
    return(NULL)
  }
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  attr(out, "provenance") <- .lb_au_provenance(root, out, cells, ma$ids, S,
                                               ref_S, arm_priority)
  out
}

# ── 8b. The audit of a cell without a reference ─────────────────────────

## The base method of `diff` in the audit without a reference: the first
## method of the cell in this order of expected accuracy (patterns on
## the method id; several matches of one pattern: registry order). The
## bridges first (the default reference is `cvbridge_mm`), then brute
## force, balanced MixIS, the PSIS family; plain `psis` last.
.LB_NOREF_BASE_ORDER <- c(
  "^cvbridge_mm$", "^cvbridge_marg$", "^mlbridge_marg$", "^cvbridge_mmall$",
  "^cvbridge$", "^cvbridge_int_", "^brute_mm$", "^brute_marg$", "^brute_int_",
  "^brute$",
  "^mixis_bal_int_", "^mixis_bal$", "^psis_mm_int_", "^psis_int_", "^psis_mm$",
  "^mixis_int_", "^mixis$", "^psis$")

## The base method among `methods`: the first match of
## `.LB_NOREF_BASE_ORDER`, else the first method in registry order.
#' @noRd
.lb_noref_base <- function(methods) {
  known <- names(.lb_method_set())
  in_reg <- c(intersect(known, methods), setdiff(methods, known))
  for (p in .LB_NOREF_BASE_ORDER) {
    hit <- in_reg[grepl(p, in_reg)]
    if (length(hit)) return(hit[[1L]])
  }
  in_reg[[1L]]
}

## Does the declared reference of a cell give a value? The arms as
## `.lb_audit_cell()` reads them: the `ref_S` arms, else the method arms
## at `S`. TRUE / FALSE; NA when the cell has no output at either S (a
## missing sweep, not a missing reference).
#' @noRd
.lb_reference_usable <- function(root, cell, S, ref_S) {
  spec <- resolve_model(cell)
  if (is.null(spec$reference)) return(FALSE)
  ref_arms <- .lb_load_arms(root, spec, ref_S)
  if (!length(ref_arms)) ref_arms <- .lb_load_arms(root, spec, S)
  if (!length(ref_arms)) return(NA)
  ref_df <- if ("ref" %in% names(ref_arms)) ref_arms[["ref"]] else ref_arms[[1L]]
  ## Unusable: the reference column is absent (an error), or some fold
  ## has no finite value (a non-finite total, so nothing can be scored).
  r <- tryCatch(suppressWarnings(utils::capture.output(
    v <- reference_per_fold(ref_df, spec))), error = function(e) NULL)
  !is.null(r) && isTRUE(is.finite(v$ref_total))
}

## Every method row of one cell without a reference, or NULL when the
## cell is skipped. The rows of [audit_table()] without the columns that
## need a reference value (`ref*`, `tot_bias`, `tot_rmse`, `rmse_pred`,
## `verdict`, `diag_OK`), plus `elpd` (the mean over reps of the cell
## total), `elpd_se`, and the difference to a base method.
#' @noRd
.lb_audit_cell_noref <- function(root, cell, methods, S,
                                 arm_priority = LB_ARM_PRIORITY) {
  spec <- resolve_model(cell)
  prep <- .lb_au_prep_cell(root, spec, S)
  if (is.null(prep)) return(NULL)
  arms <- prep$arms
  use <- intersect(methods %||% prep$present, prep$present)
  if (!length(use)) {
    cat(sprintf("[audit] %s: skipped, no scorable method in %s\n", spec$id,
                paste(names(arms), collapse = "/")))
    return(NULL)
  }
  dang <- prep$dang
  ## The IJ sidecars are the default cell-total MCSE here too; without a
  ## reference the audit does not announce them.
  ij_sidecars <- prep$ij

  totals <- list()
  rows <- lapply(use, function(m) {
    ## A reference value of 0: the "bias" is then the mean cell total.
    r <- .lb_score_in_arms(spec, arms, m, arm_priority, ij_sidecars,
                           function(agg) score_vs_reference(agg, 0))
    if (is.null(r)) return(NULL)
    sc <- r$sc
    fr <- .lb_flag_rate(r$df, m, hostile = TRUE)
    totals[[m]] <<- list(arm = r$arm, rep_id = r$agg$rep_id,
                         total = suppressWarnings(as.numeric(r$agg$total)))
    cbind(.lb_au_row_head(spec, S, m, r$arm),
          data.frame(
            n_reps = as.integer(sc$n_reps), n_folds = as.integer(sc$n_folds),
            elpd = sc$bias, elpd_se = sc$se, tot_sd = sc$sd,
            stringsAsFactors = FALSE),
          .lb_au_row_mcse(sc),
          data.frame(tot_bias_pred = sc$bias_pred, rmse_pred = sc$rmse_pred,
                     stringsAsFactors = FALSE),
          .lb_au_row_flags(fr, dang),
          data.frame(
            base = NA_character_, diff = NA_real_, diff_se = NA_real_,
            ## The reference the cell declares, when its value is
            ## missing or unusable (the fallback of `build_audit()`); NA
            ## for a cell without a reference.
            declared_ref = if (is.null(spec$reference)) NA_character_
                           else paste(spec$reference$method, collapse = ","),
            ## Last column, as in `audit_table()`.
            n_bias_pred_dropped_folds = sc$n_bias_pred_dropped_folds,
            stringsAsFactors = FALSE))
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  sdp <- out$tot_sd[out$method == "psis"]
  if (length(sdp) == 1L && is.finite(sdp) && sdp > 0)
    out$sd_vs_psis <- out$tot_sd / sdp

  ## The differences: to the method expected to be most accurate
  ## (`.LB_NOREF_BASE_ORDER`). The SE is paired over the common reps
  ## when both methods come from the same arm (the same fits), else the
  ## two SEs are combined as independent.
  base_m <- .lb_noref_base(out$method)
  b <- totals[[base_m]]
  e_base <- out$elpd[out$method == base_m]
  se_base <- out$elpd_se[out$method == base_m]
  out$base <- base_m
  out$diff <- out$elpd - e_base
  out$diff_se <- vapply(seq_len(nrow(out)), function(i) {
    m <- out$method[[i]]
    if (identical(m, base_m)) return(NA_real_)
    t <- totals[[m]]
    if (identical(t$arm, b$arm)) {
      k <- intersect(t$rep_id[is.finite(t$total)], b$rep_id[is.finite(b$total)])
      if (length(k) >= 2L) {
        d <- t$total[match(k, t$rep_id)] - b$total[match(k, b$rep_id)]
        return(stats::sd(d) / sqrt(length(d)))
      }
    }
    sqrt(out$elpd_se[[i]]^2 + se_base^2)
  }, numeric(1))
  out
}

#' The audit of cells without a reference
#'
#' A cell whose registry entry has `reference = NULL` has no reference
#' value, so [audit_table()] skips it. This table reports what can be
#' measured without one, per `(cell, method)` at one method `S`:
#'
#' * `elpd`, `elpd_se`, `tot_sd`: the mean, its SE and the cross-rep SD
#'   of the per-rep cell total;
#' * the MCSE columns, `tot_bias_pred` and `rmse_pred` (the method's own
#'   predictions), `pct_flagged`, `flag_rule`, `hostile_override`,
#'   `sd_vs_psis`, `n_dangerous_brute_folds` and
#'   `n_bias_pred_dropped_folds`, as in [audit_table()];
#' * `base`, `diff`, `diff_se`: the difference of `elpd` to the base
#'   method and its SE (paired over the reps when both methods come from
#'   the same arm). The base is the first method of the cell in an order
#'   of expected accuracy: the CV bridges (`cvbridge_mm` first), the
#'   bridges on the marginal model, brute force, balanced MixIS, the
#'   PSIS family, plain `psis` last;
#' * `declared_ref`: NA for a cell without a reference; the reference
#'   method of a cell whose reference value is missing or unusable,
#'   which [build_audit()] reports here instead.
#'
#' It has no realized bias, RMSE, verdict or `diag_OK` column: these
#' need a reference value.
#'
#' @inheritParams audit_table
#' @return A data.frame (one row per cell and method), with
#'   `attr(, "provenance")`; `NULL` when no cell gives a row.
#' @export
#' @examples
#' # audit_table_noref("myproject/refs", cells = "mymodel", S = 4000)
audit_table_noref <- function(root = lb_config()$refs_root, cells,
                              methods = NULL, S = 4000L,
                              arm_priority = LB_ARM_PRIORITY) {
  if (!is.character(cells) || !length(cells))
    stop("audit_table_noref(): `cells` must be a non-empty character vector")
  ma <- .lb_audit_methods_arg(methods, "audit_table_noref()")
  on.exit(.lb_pop_methods(ma$old), add = TRUE)
  arm_priority <- unique(as.character(arm_priority))
  parts <- lapply(cells, function(c)
    .lb_audit_cell_noref(root, c, ma$ids, S, arm_priority = arm_priority))
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(NULL)
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  attr(out, "provenance") <- .lb_au_provenance(root, out, cells, ma$ids, S,
                                               NA_integer_, arm_priority)
  out
}

# ── 9. reference_drift ─────────────────────────────────────────────────

## `trim(x) = x[abs(x - median(x)) / mad(x) <= 5]`, for at least three
## values and a positive MAD.
#' @noRd
.lb_drift_trim <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3L) return(x)
  m <- stats::mad(x)
  if (!is.finite(m) || m <= 0) return(x)
  x[abs(x - stats::median(x)) / m <= 5]
}

## The drift verdict rule, keyed on the raw ratio. A ratio near 1
## with a significant shift is the finite-S bias signature; a ratio near
## 2 with a shift is a different finding (REFERENCES.md).
##
## `n_high` is the number of usable reps of the `S_high` arm. The ratio
## is also not finite when that arm has at least two reps and the
## cross-rep SD of an arm is 0, and that condition is not a missing arm.
#' @noRd
.lb_drift_verdict <- function(ratio, z, n_high = 0L, n_low = 2L) {
  if (!length(ratio) || !is.finite(ratio)) {
    if (!(length(n_high) && isTRUE(as.integer(n_high) >= 2L)))
      return("no S=16000 arm")
    ## The SD of the low arm needs two reps too.
    if (!(length(n_low) && isTRUE(as.integer(n_low) >= 2L)))
      return("no S=4000 arm")
    return("zero spread in an arm")
  }
  if (ratio >= 1.8 && (!is.finite(z) || abs(z) < 2)) return("sqrt(S) OK")
  if (ratio < 1.8 && is.finite(z) && abs(z) >= 2) return("FINITE-S BIAS")
  if (ratio < 1.8) return("sub-sqrt(S) scaling")
  "shifted mean (check)"
}

## Per-rep reference cell totals of one arm, or NULL when the arm is
## absent or carries no usable value.
#' @noRd
.lb_drift_arm <- function(root, spec, S) {
  ## The arm is tag-suffixed on a real tree (`.lb_sweep_dirs()`): the
  ## reference is in `S<S>_ref`. Try the arms in a fixed order and
  ## keep the first that carries the reference: the `ref` tag, then the
  ## method arms in `LB_ARM_PRIORITY`, `ij` last. An alphabetical order
  ## would start with `bal` or `fast`, which do not carry the reference
  ## column.
  dirs <- .lb_sweep_dirs(root, spec, S)
  none <- list(dir = resume_dir_for(spec, S, root = root),
               totals = numeric(0), column = NA_character_)
  if (!length(dirs)) return(none)
  tags <- .lb_au_arm_tags(dirs, S)
  ## The one rank that differs from `.lb_arms_for_method()`: `ref` comes
  ## first, because only that arm is certain to carry the reference
  ## column.
  rank <- .lb_au_arm_rank(tags, c("ref", LB_ARM_PRIORITY))
  for (dir in dirs[order(rank, tags)]) {
    if (!.lb_au_arm_has_reps(dir, spec$id)) next
    ref <- tryCatch(reference_per_fold(load_sweep(dir), spec),
                    error = function(e) {
                      lb_log("[drift] %s: arm %s unusable (%s)", spec$id,
                             basename(dir), conditionMessage(e))
                      NULL
                    })
    if (is.null(ref)) next
    tot <- ref$per_rep$total[is.finite(ref$per_rep$total)]
    if (length(tot) < 2L) next
    return(list(dir = dir, totals = tot, column = ref$column))
  }
  none
}

#' Reference drift between the two S arms
#'
#' The table shows whether the cross-rep SD of the cell-total reference
#' shrinks by the `sqrt(S)` factor when `S` goes from `S_low` to
#' `S_high`. A ratio near 1 together with a significant mean shift is
#' the finite-S bias signature (REFERENCES.md).
#'
#' The same reference method is used on both S arms. The SD of a rescued
#' method is not comparable with the SD of an unrescued one: when only
#' one side is rescued, the ratio measures the variance reduction of the
#' rescue, not the `sqrt(S)` behavior. The method is
#' `spec$reference$method` on both sides, so the cell exception is data,
#' not code.
#'
#' \preformatted{
#' ratio = sd(S_low) / sd(S_high)            theoretical value 2
#' delta = mean(S_high) - mean(S_low)
#' se    = sqrt(sd_low^2/n_low + sd_high^2/n_high)
#' z     = delta / se
#' }
#'
#' @param root Results root.
#' @param cells Cell ids; cells with no reference are skipped.
#' @param S_low Method-arm draw count (4000).
#' @param S_high Reference-arm draw count (16000).
#' @return A data.frame, one row per cell, with `cell`, `fold_kind`,
#'   `ref`, `ref_col`, `dir_S4000`, `dir_S16000`, `n_S4000`, `n_S16000`,
#'   `sd_S4000`, `sd_S16000`, `ratio`, `delta_ref_value`, `se_delta`,
#'   `z`, `verdict`, `n_out_S4000`, `n_out_S16000`, `sd_S4000_trim`,
#'   `sd_S16000_trim` and `ratio_trim`. The `S4000` / `S16000` suffixes
#'   name the roles `S_low` / `S_high`.
#' @export
#' @examples
#' # reference_drift("refs_loobench", cells = "sleep")
reference_drift <- function(root = lb_config()$refs_root,
                            cells = registry_ids(),
                            S_low = 4000L, S_high = 16000L) {
  rows <- lapply(cells, function(c) {
    spec <- resolve_model(c)
    if (is.null(spec$reference)) {
      cat(sprintf("[drift] %s: skipped, no reference in the registry\n",
                  spec$id))
      return(NULL)
    }
    lo <- .lb_drift_arm(root, spec, S_low)
    hi <- .lb_drift_arm(root, spec, S_high)
    if (!length(lo$totals)) {
      cat(sprintf("[drift] %s: skipped, no usable arm at S = %d\n", spec$id,
                  as.integer(S_low)))
      return(NULL)
    }
    t4 <- lo$totals
    t16 <- hi$totals
    sd4 <- if (length(t4) >= 2L) stats::sd(t4) else NA_real_
    sd16 <- if (length(t16) >= 2L) stats::sd(t16) else NA_real_
    ratio <- if (is.finite(sd4) && is.finite(sd16) && sd16 > 0) sd4 / sd16
             else NA_real_
    delta <- if (length(t16) && length(t4)) mean(t16) - mean(t4) else NA_real_
    se <- if (is.finite(sd4) && is.finite(sd16))
      sqrt(sd4^2 / length(t4) + sd16^2 / length(t16)) else NA_real_
    z <- if (is.finite(delta) && is.finite(se) && se > 0) delta / se else NA_real_
    tr4 <- .lb_drift_trim(t4)
    tr16 <- .lb_drift_trim(t16)
    sd4t <- if (length(tr4) >= 2L) stats::sd(tr4) else NA_real_
    sd16t <- if (length(tr16) >= 2L) stats::sd(tr16) else NA_real_
    data.frame(
      cell = spec$id, fold_kind = spec$fold_kind,
      ref = sprintf("%s@S%d", spec$reference$method, as.integer(S_high)),
      ref_col = lo$column,
      dir_S4000 = lo$dir, dir_S16000 = hi$dir,
      n_S4000 = length(t4), n_S16000 = length(t16),
      sd_S4000 = sd4, sd_S16000 = sd16, ratio = ratio,
      delta_ref_value = delta, se_delta = se, z = z,
      verdict = .lb_drift_verdict(ratio, z, length(t16), length(t4)),
      n_out_S4000 = length(t4) - length(tr4),
      n_out_S16000 = length(t16) - length(tr16),
      sd_S4000_trim = sd4t, sd_S16000_trim = sd16t,
      ratio_trim = if (is.finite(sd4t) && is.finite(sd16t) && sd16t > 0)
        sd4t / sd16t else NA_real_,
      stringsAsFactors = FALSE)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    cat("[drift] no cell produced a row\n")
    return(NULL)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
