## adapter_brms.R --- the `brms` cells: family resolution, the weighted
## standata builder, and the per-family log-likelihood reconstruction.
##
## [adapter_brms()] is [adapter_base()] with seven overrides: `n_obs()`,
## `standata()`, `stan_source()`, `fit_sampling()`, `extract_log_lik()`,
## `log_lik_upars()` and `y_bound()`. `log_lik_fold()`, `log_density()`,
## `unconstrain()`, `fit_full()` and `fit_fold()` are inherited unchanged.
## `stan_source()` and `fit_sampling()` differ from the base only on the
## generated-quantities log-likelihood path (section below).
##
## The fold convention: a fold does not drop rows from the data. The
## base Stan program of every `brms` cell is a brms-generated
## `<cell>_brms_w.stan` whose data block declares
## `vector<lower=0>[N] weights` and whose likelihood is
## `target += weights[n] * <family>_lpdf(Y[n] | ...)`
## (`inst/stan/sleep_brms_w.stan`). A fold refit is therefore the full
## data with `weights[fold_obs] = 0` (LOO: the held-out observation;
## LOGO: every observation with `J_1 == fold`). `N`, `X`, `Y`, `J_1` and
## the group-level parameter blocks are identical between the full fit
## and every fold refit. R computes the held-out score from the fold
## refit's draws and the full standata row. A drop of rows would
## renumber `J_1`, recenter `X`, and make `log_lik` columns
## incomparable across folds.
##
## Consequence for [brms_standata()]: `train_idx` selects which rows get
## weight 1. It does not subset the data frame.

## ── Family resolution ─────────────────────────────────────────────────

## Add a new family here, once. `brms_log_lik_fun()` below is the only
## other place in this file with a family name.
.LB_FAMILY_BUILDERS <- list(
  gaussian      = function() stats::gaussian(),
  student       = function() brms::student(),
  poisson       = function() stats::poisson(),
  negbinomial   = function() brms::negbinomial(),
  bernoulli     = function() brms::bernoulli(),
  beta_binomial = function() brms::beta_binomial(),
  cumulative    = function() brms::cumulative())

#' Observation family of a brms cell, from its data file
#'
#' This function decides the family of a cell. The cell data files store
#' the family in three forms: a `brmsfamily` object, a character
#' `$family`, or only a `$family_name` string. The registry's `family`
#' field is descriptive only. Every runtime path resolves the family
#' through this function, because separate copies of this logic can
#' disagree on a cell (e.g. on bernoulli).
#'
#' @param bi cell data, as loaded by the adapter's `load_data()`: a list
#'   with `$family` and/or `$family_name`.
#' @return A `brmsfamily` (or base `family`) object. A pre-built family
#'   object is returned unchanged, so a non-default link stays.
#' @export
#' @examples
#' resolve_brms_family(list(family_name = "gaussian"))$family
#' resolve_brms_family(list(family = "cumulative"))$family
resolve_brms_family <- function(bi) {
  fam <- bi$family
  ## A pre-built family object has priority: return it unchanged, so a
  ## non-default link or parameter stays.
  if (inherits(fam, "brmsfamily") || inherits(fam, "family")) return(fam)
  nm <- bi$family_name
  if (is.null(nm) && is.character(fam)) nm <- fam
  if (is.null(nm))
    stop("resolve_brms_family: cell data has no resolvable family / family_name")
  builder <- .LB_FAMILY_BUILDERS[[nm]]
  if (!is.null(builder)) return(builder())
  ## Any other brms family by name. Its log-likelihood comes from the
  ## generated quantities of the base program (.lb_brms_gq_path()).
  tryCatch(brms::brmsfamily(nm), error = function(e)
    stop(sprintf("resolve_brms_family: brms does not know the family %s (%s)",
                 nm, conditionMessage(e)), call. = FALSE))
}

## Family name of a cell, as `brms_log_lik_fun()` keys it. `voice` is not
## a brms model (`adapter_opts$uses_brms = FALSE`); its hand-coded
## horseshoe program is keyed by `adapter_opts$log_lik_upars`.
.lb_family_name <- function(spec, data) {
  opts <- spec$adapter_opts %||% list()
  if (isFALSE(opts$uses_brms)) return(opts$log_lik_upars %||% "bernoulli_logit_beta")
  resolve_brms_family(data)$family
}

## ── Generated-quantities log-likelihood (any brms family) ─────────────
##
## Two paths give the log-likelihood of a brms cell:
##   "r"   the R rebuild below (`.LB_LOG_LIK_DENSITY`): 7 families, one
##         grouping factor on mu. The built-in cells use it.
##   "gq"  `vector[N] log_lik` in the generated quantities of the base
##         program. loobench adds it to a copy of the program
##         ([.lb_loglik_stan_source()]); moment matching runs the
##         generated quantities again at the moved draws, as for class
##         stan ([stan_log_lik_upars()]). Any brms family, any number of
##         grouping factors. The fits use 18 significant digits.
## The path is "gq" when `adapter_opts$log_lik = "gq"`, or when the family
## is not in the table and `adapter_opts$log_lik` is not "r".

#' @noRd
.lb_brms_gq_family <- function(opts, family_name) {
  if (isFALSE(opts$uses_brms)) return(FALSE)
  ## Exact matching: `opts$log_lik` would also match `log_lik_upars`.
  path <- opts[["log_lik", exact = TRUE]]
  if (identical(path, "gq")) return(TRUE)
  if (identical(path, "r")) return(FALSE)
  !family_name %in% names(.LB_LOG_LIK_DENSITY)
}

## The path of a cell (spec and its loaded data).
#' @noRd
.lb_brms_gq_path <- function(spec, data) {
  opts <- spec$adapter_opts %||% list()
  if (isFALSE(opts$uses_brms)) return(FALSE)
  .lb_brms_gq_family(opts, resolve_brms_family(data)$family)
}

## The path of a fit bundle.
#' @noRd
.lb_bundle_gq_path <- function(bundle) {
  cell <- .lb_bundle_cell(bundle)
  opts <- if (is.null(cell)) list() else resolve_model(cell)$adapter_opts %||% list()
  .lb_brms_gq_family(opts, .lb_bundle_family_name(bundle))
}

## The base program with `vector[N] log_lik` in its generated
## quantities. The likelihood of a brms program is the body of
## `if (!prior_only) { ... }` in the model block, with statements
## `target += weights[n] * <term>;` inside `for (n in 1:N)` loops. The
## copy puts that body in a local block of the generated quantities and
## replaces each statement with `log_lik[n] = <term>;`. A program that
## already declares `log_lik` in its generated quantities is returned
## unchanged. Refused, with the reason: no `if (!prior_only)` block,
## unnormalized densities (`_lupdf`, `_lupmf`: `normalize = FALSE`),
## `reduce_sum` / `map_rect` (threading), per-response weights
## (multivariate models), and a `target +=` statement without the
## `weights[n] *` factor.
#' @noRd
.lb_loglik_stan_source <- function(src_path) {
  who <- sprintf(".lb_loglik_stan_source(%s)", basename(src_path))
  lines <- readLines(src_path, warn = FALSE)
  code <- sub("//.*$", "", lines)
  gq_decl <- .lb_stan_decls(.lb_stan_block(code, "generated quantities"))
  if ("log_lik" %in% gq_decl) return(lines)
  mstart <- grep("^\\s*model\\s*\\{", code)
  ip <- grep("^\\s*if\\s*\\(\\s*!\\s*prior_only\\s*\\)\\s*\\{\\s*$", code)
  ip <- if (length(mstart)) ip[ip > mstart[1L]] else integer(0)
  if (!length(mstart) || !length(ip))
    stop(sprintf(paste0("%s: the model block has no `if (!prior_only) {` block; ",
                        "loobench copies the likelihood from it (brms code)"), who),
         call. = FALSE)
  ip <- ip[1L]
  ie <- .lb_dup_stan_block_end(code, ip)
  if (is.na(ie) || ie <= ip + 1L)
    stop(sprintf("%s: the `if (!prior_only)` block is empty or not closed", who),
         call. = FALSE)
  body <- code[(ip + 1L):(ie - 1L)]
  text <- paste(body, collapse = "\n")
  refuse <- c(
    "_lup[dm]f\\s*\\(" = "unnormalized densities (`_lupdf`, `_lupmf`; brms `normalize = FALSE`)",
    "\\b(reduce_sum|map_rect)\\b" = "threading (`reduce_sum`, `map_rect`)",
    "\\bweights_[A-Za-z0-9_]+\\[" = "per-response weights (a multivariate model)")
  for (k in names(refuse))
    if (grepl(k, text, perl = TRUE))
      stop(sprintf("%s: the likelihood uses %s; loobench cannot copy it into log_lik",
                   who, refuse[[k]]), call. = FALSE)
  stmts <- regmatches(text, gregexpr("target\\s*\\+=[^;]*;", text, perl = TRUE))[[1L]]
  if (!length(stmts))
    stop(sprintf("%s: the likelihood block has no `target +=` statement", who),
         call. = FALSE)
  ok <- grepl("^target\\s*\\+=\\s*weights\\[n\\]\\s*\\*", stmts, perl = TRUE)
  if (!all(ok))
    stop(sprintf(paste0("%s: a likelihood statement is not of the form ",
                        "`target += weights[n] * <term>;`: %s"),
                 who, gsub("\\s+", " ", stmts[!ok][1L])), call. = FALSE)
  if (!grepl("for\\s*\\(\\s*n\\s+in\\s+1\\s*:\\s*N\\s*\\)", text, perl = TRUE))
    stop(sprintf("%s: the likelihood is not in a `for (n in 1:N)` loop", who),
         call. = FALSE)
  body <- gsub("target\\s*\\+=\\s*weights\\[n\\]\\s*\\*\\s*", "log_lik[n] = ", body,
               perl = TRUE)
  add <- c("  // loobench: the log-likelihood of each observation, a copy of the",
           "  // likelihood of the model block without the weights.",
           "  vector[N] log_lik;",
           "  {",
           paste0("  ", body),
           "  }")
  gstart <- grep("^\\s*generated\\s+quantities\\s*\\{", code)
  if (!length(gstart)) return(c(lines, "generated quantities {", add, "}"))
  ## `after_start`: the lines go above the closing line of the block, so
  ## the block must close below the line that opens it.
  gend <- .lb_dup_stan_block_end(code, gstart[1L], after_start = TRUE)
  if (is.na(gend))
    stop(sprintf("%s: the generated quantities block is not closed", who),
         call. = FALSE)
  append(lines, add, after = gend - 1L)
}

## The patched base program on disk, one file per process and source
## ([.lb_dup_patched_stan_file()], as `.lb_alpha_stan_file()`).
#' @noRd
.lb_loglik_stan_file <- function(src_path) {
  .lb_dup_patched_stan_file(src_path, "loobench_loglik_stan", "bll_",
                            .lb_loglik_stan_source(src_path))
}

## ── Standata: full N, weights define the fold ─────────────────────────

## `brms::make_standata()` emits the `weights` data element only when the
## formula has a `weights()` addition term, so this function adds the
## term. It edits the string and does not use `update()`, to avoid
## formula-environment scoping errors. The `pforms` clause is necessary:
## without it, a distributional model (pupil_sigma's `sigma ~ (1 | subj)`)
## becomes its mean submodel without a warning, and the standata loses
## `Z_2_sigma_1`.
.lb_splice_weights <- function(formula, weights_col = ".bridge_w") {
  f_old <- if (inherits(formula, "brmsformula")) formula$formula
           else stats::as.formula(formula)
  f_str <- paste(deparse(f_old), collapse = " ")
  tilde <- regexpr(" ~ ", f_str, fixed = TRUE)
  if (tilde < 0)
    stop(sprintf(".lb_splice_weights: cannot locate ` ~ ` in formula: %s", f_str))
  lhs <- substr(f_str, 1L, tilde - 1L)
  rhs <- substr(f_str, tilde + 3L, nchar(f_str))
  w <- sprintf("weights(%s)", weights_col)
  ## An lhs that already has addition terms (`y | trials(n)`) takes `+ w`.
  new_lhs <- if (grepl("|", lhs, fixed = TRUE)) sprintf("%s + %s", lhs, w)
             else sprintf("%s | %s", lhs, w)
  bf_new <- brms::bf(stats::as.formula(sprintf("%s ~ %s", new_lhs, rhs),
                                       env = globalenv()))
  if (inherits(formula, "brmsformula") && length(formula$pforms) > 0)
    for (pf in formula$pforms) bf_new <- bf_new + pf
  bf_new
}

## make_standata() returns a classed list; the fit sites need a plain
## list. Drop only the class of the container; the elements keep their
## `dim`, so `X` stays a matrix.
.lb_plain_list <- function(x) {
  out <- unclass(x)
  attributes(out) <- list(names = names(out))
  out
}

## `train_idx` as a sorted integer vector, or NULL for the full fit.
## Same validation and the same messages as `adapter_stan()`'s
## `standata()`, so a caller sees one contract for both classes.
.lb_train_idx <- function(spec, n, train_idx) {
  if (is.null(train_idx)) return(NULL)
  ## The NA check runs before `which()` and before `sort()`, which both
  ## drop an NA: `c(1, NA)` would otherwise become the training set `1`
  ## and hold out every other row.
  na_msg <- sprintf("brms_standata(%s): train_idx has NA; it must be indices in 1:%d",
                    spec$id, n)
  if (is.logical(train_idx)) {
    if (length(train_idx) != n)
      stop(sprintf("brms_standata(%s): logical train_idx has length %d, need %d",
                   spec$id, length(train_idx), n))
    if (anyNA(train_idx)) stop(na_msg)
    train_idx <- which(train_idx)
  }
  idx <- suppressWarnings(as.integer(train_idx))
  if (anyNA(idx)) stop(na_msg)
  idx <- sort(unique(idx))
  if (length(idx) == 0L)
    stop(sprintf("brms_standata(%s): train_idx is empty", spec$id))
  if (min(idx) < 1L || max(idx) > n)
    stop(sprintf("brms_standata(%s): train_idx outside 1:%d", spec$id, n))
  idx
}

## 1 on the training rows, 0 on the held-out rows. `train_idx = NULL`
## means "no fold": every row trains.
.lb_fold_weights <- function(n, train_idx) {
  if (is.null(train_idx)) return(rep(1, n))
  as.numeric(seq_len(n) %in% train_idx)
}

#' Stan data list of a brms cell
#'
#' The `standata()` override of [adapter_brms()], exported so that tests
#' and other code can call it without an adapter object.
#'
#' Two builders, selected by `spec$adapter_opts$standata_builder`:
#'
#' * default: `brms::make_standata()` on the cell's formula with an
#'   added `weights()` term, the full data frame, the family from
#'   [resolve_brms_family()] and the cell's prior.
#' * `"horseshoe"`: `voice`, which has no brms path: the hand-coded
#'   `N`, `P`, `X`, `y`, `w`, `scale_global`, `mixis` list.
#'
#' `train_idx` does not subset rows. It sets the weight vector
#' (`weights`, or `adapter_opts$weights_var` for `voice`) to 1 on the
#' training rows and 0 elsewhere, so `N` and every design and grouping
#' element are identical for the full fit and for every fold refit (see
#' the file header). Thus column `i` of the `log_lik` of a fold bundle
#' is observation `i`, as in [adapter_stan()].
#'
#' The returned list has three attributes, because
#' [fit_bundle()] stores it unchanged and `extract_log_lik()` runs before
#' the bundle's `meta` identity exists:
#' `lb_train_idx` (the training rows, as in [adapter_stan()]),
#' `lb_cell` (the cell id) and `lb_family_name` (the resolved family,
#' which [brms_extract_log_lik()] needs and cannot re-derive from the
#' draws).
#'
#' @param spec cell id or registry entry.
#' @param data cell data from the adapter's `load_data()`: a list with
#'   `$data`, `$formula`, `$prior` and a resolvable family.
#' @param train_idx observation indices that stay in the likelihood
#'   (integer or logical); `NULL` for the full fit.
#' @return A plain list, ready for `CmdStanModel$sample(data = )`.
#' @export
#' @examples
#' \dontrun{
#' d  <- readRDS(lb_path("extdata/sleep_brms.rds"))
#' sd <- brms_standata("sleep", d)
#' c(sd$N, sum(sd$weights))
#' }
brms_standata <- function(spec, data, train_idx = NULL) {
  spec <- resolve_model(spec)
  opts <- spec$adapter_opts %||% list()
  df <- data$data
  if (is.null(df))
    stop(sprintf("brms_standata(%s): cell data has no $data frame", spec$id))
  n <- nrow(df)
  train_idx <- .lb_train_idx(spec, n, train_idx)
  sd <- if (identical(opts$standata_builder, "horseshoe"))
    .lb_horseshoe_standata(spec, data, train_idx)
  else .lb_make_standata(spec, data, df, train_idx)
  wvar <- opts$weights_var %||% "weights"
  ## Both checks are fast, and both failures occur in practice: a missing
  ## `weights()` term compiles and then samples the incorrect posterior
  ## for every fold.
  if (is.null(sd[[wvar]]))
    stop(sprintf("brms_standata(%s): standata has no %s element", spec$id, wvar))
  if (!identical(as.integer(sd$N), as.integer(n)))
    stop(sprintf("brms_standata(%s): standata N (%d) != nrow(data) (%d)",
                 spec$id, as.integer(sd$N), n))
  attr(sd, "lb_train_idx") <- train_idx %||% seq_len(n)
  attr(sd, "lb_cell") <- spec$id
  attr(sd, "lb_family_name") <- .lb_family_name(spec, data)
  sd
}

.lb_make_standata <- function(spec, data, df, train_idx) {
  wcol <- ".bridge_w"
  df[[wcol]] <- .lb_fold_weights(nrow(df), train_idx)
  .lb_plain_list(brms::make_standata(.lb_splice_weights(data$formula, wcol), df,
                                     family = resolve_brms_family(data),
                                     prior = data$prior))
}

## voice: `inst/extdata/voice_brms.rds` is the `loo::voice` data frame
## (`y` first, then the 312 predictor columns), so the builder reads the
## cell data file like every other cell.
.lb_horseshoe_standata <- function(spec, data, train_idx = NULL) {
  opts <- spec$adapter_opts %||% list()
  df <- data$data
  if (is.null(df) || !identical(names(df)[1L], "y"))
    stop(sprintf(".lb_horseshoe_standata(%s): expected $data with `y` first",
                 spec$id))
  y <- df$y
  X <- as.matrix(df[2:length(df)])
  N <- nrow(X)
  P <- ncol(X)
  p0 <- as.numeric(opts$p0 %||% 10)
  ## Regularized-horseshoe global scale, Piironen & Vehtari (2017),
  ## evaluated left to right.
  scale_global <- 2 * p0 / (P - p0) / sqrt(N - 1)
  out <- list(N = N, P = P, X = X, y = y,
              w = .lb_fold_weights(N, train_idx),
              scale_global = scale_global, mixis = 0L)
  names(out)[5L] <- opts$weights_var %||% "w"
  ## The data file also holds N and P. Stop when they differ from the
  ## shape of the frame.
  for (nm in c("N", "P"))
    if (!is.null(data[[nm]]) && !identical(as.integer(data[[nm]]),
                                           as.integer(out[[nm]])))
      stop(sprintf(".lb_horseshoe_standata(%s): %s is %d in the data file, %d in the frame",
                   spec$id, nm, as.integer(data[[nm]]), as.integer(out[[nm]])))
  out
}

## ── Per-family log-likelihood in R ────────────────────────────────────
##
## No brms-generated `<cell>_brms_w.stan` emits `log_lik` (verified over
## all 17 base files in `inst/stan`; only the hand-coded
## `voice_horseshoe_w.stan:47-56` has the generated-quantities block), and
## `brms::log_lik()` needs a `brmsfit`, which the fit sites do not build.
## So this section reconstructs the S x N matrix from the draws and the
## standata. It reproduces the linear predictor of the `model{}` block
## of each `_w.stan` (per family: see `brms_log_lik_fun()`). One S x N
## shape is used for the full data, one held-out observation and a
## held-out group.

## A parameter block as an S x k matrix. `name` matches either the exact
## scalar column (`sigma`) or the indexed block (`b[1]`, `b[2]`, ...) in
## Stan's own column order.
.lb_par_matrix <- function(draws, name, expect = NULL) {
  cols <- colnames(draws)
  hit <- if (name %in% cols) name
         else grep(sprintf("^%s\\[", name), cols, value = TRUE)
  if (length(hit) == 0L)
    stop(sprintf(".lb_par_matrix: no draws column for parameter %s", name))
  if (!is.null(expect) && length(hit) != expect)
    stop(sprintf(".lb_par_matrix: expected %d %s columns, got %d",
                 expect, name, length(hit)))
  matrix(as.numeric(draws[, hit]), nrow = nrow(draws), ncol = length(hit))
}

## Draws as a plain numeric matrix with variable names, whatever the
## caller passed (`posterior::draws_matrix`, `draws_array`, matrix).
.lb_plain_draws <- function(draws) {
  if (is.matrix(draws) && !inherits(draws, "draws")) return(draws)
  unclass(posterior::as_draws_matrix(draws))
}

## The code below reconstructs only one grouping factor (`M_1`
## correlated effects on mu). It would drop a second grouping factor from
## mu without a warning and bias every brute-force column, so refuse it.
## The one permitted exception is the distributional-sigma block, which brms puts
## in grouping slot 2 as `J_2` / `Z_2_sigma_1` / `r_2_sigma_1`
## (pupil_sigma_group).
.lb_check_single_grouping <- function(sd, has_sigma_re) {
  for (g in 2:9) {
    nm <- sprintf("M_%d", g)
    if (is.null(sd[[nm]]) || as.integer(sd[[nm]]) <= 0L) next
    if (g == 2L && has_sigma_re) next
    stop(sprintf(paste0("brms log-lik: standata has %s = %d (a second grouping ",
                        "factor). Add its r_%d_<m>[J_%d[i]] * Z_%d_<m>[i] term ",
                        "to .lb_brms_mu() before using this cell."),
                 nm, as.integer(sd[[nm]]), g, g, g))
  }
  invisible(TRUE)
}

## Does this cell integrate a distributional-sigma random effect? It is
## the `has_sigma_re` argument of `.lb_check_single_grouping()`: a
## gaussian family whose standata declares the sigma random effect
## (`adapter_opts$sigma_re`, by default `Z_2_sigma_1`).
##
## `[[` and not `$`: `$` on a list matches a longer name with the same
## start, and `adapter_opts` comes from the user entry, so
## `opts$sigma_re` would answer with `sigma_re_par`.
#' @noRd
.lb_dup_has_sigma_re <- function(standata, family_name, opts = list()) {
  identical(family_name, "gaussian") &&
    !is.null(standata[[opts[["sigma_re"]] %||% "Z_2_sigma_1"]])
}

## Per-observation residual SD, S x n. Homoscedastic models expose a
## scalar `sigma`; a distributional model (`sigma ~ (1 | subj)`) has none
## and the scale is
##   sigma_i = exp(Intercept_sigma + r_2_sigma_1[J_2[i]] * Z_2_sigma_1[i]).
## The held-out group's `r_2_sigma_1` is present in the weights = 0 refit
## (sampled from the prior at weight 0), so this integrates the held-out
## scale effect in the same way as the mu-block `r_1_*` terms. A declared
## but absent RE is an error: without the term, the scale is incorrect
## and nothing shows it.
.lb_gaussian_sigma <- function(draws, sd, obs, opts = list()) {
  S <- nrow(draws)
  n <- length(obs)
  if ("sigma" %in% colnames(draws))
    return(matrix(as.numeric(draws[, "sigma"]), S, n))
  int_nm <- opts[["sigma_intercept"]] %||% "Intercept_sigma"
  if (!(int_nm %in% colnames(draws)))
    stop(sprintf("brms log-lik: gaussian family has neither `sigma` nor %s in the draws",
                 int_nm))
  lsig <- matrix(as.numeric(draws[, int_nm]), S, n)
  ## `[[` and not `$`: `opts$sigma_re` answers with `sigma_re_par` when
  ## the entry declares that name and not `sigma_re`, and the scale then
  ## loses its random-effect term.
  z_nm <- opts[["sigma_re"]] %||% "Z_2_sigma_1"
  j_nm <- opts[["sigma_group_index"]] %||% "J_2"
  r_nm <- opts[["sigma_re_par"]] %||% "r_2_sigma_1"
  if (!is.null(sd[[z_nm]]) && !is.null(sd[[j_nm]])) {
    r2 <- .lb_par_matrix(draws, r_nm)
    j2 <- as.integer(sd[[j_nm]])[obs]
    z2 <- as.numeric(sd[[z_nm]])[obs]
    lsig <- lsig + r2[, j2, drop = FALSE] * matrix(z2, S, n, byrow = TRUE)
  }
  exp(lsig)
}

## Linear predictor, S x n, for the observations `obs`. Centering
## convention of the generated Stan: `cumulative` centers all `K` columns
## (no scalar intercept; the cutpoints are `Intercept[1..nthres]`), every
## other family centers `K - 1` and skips column 1, the intercept
## indicator. The column means come from the full `X`, as in the Stan
## `transformed data` block. For this reason the fold refit must keep all
## N rows.
.lb_brms_mu <- function(draws, sd, obs, family_name, opts = list()) {
  S <- nrow(draws)
  n <- length(obs)
  Kc <- as.integer(sd$Kc %||% 0L)
  is_cum <- identical(family_name, "cumulative")
  mu <- matrix(0, S, n)
  if (Kc >= 1L) {
    X <- sd$X
    col_ix <- if (is_cum) seq_len(Kc) else 2:(Kc + 1L)
    meansX <- colMeans(X[, col_ix, drop = FALSE])
    Xc <- sweep(X[obs, col_ix, drop = FALSE], 2L, meansX)
    mu <- mu + .lb_par_matrix(draws, "b", expect = Kc) %*% t(Xc)
  }
  if (!is_cum)
    mu <- mu + matrix(as.numeric(draws[, "Intercept"]), S, n)
  if (!is.null(sd$offsets))
    mu <- mu + matrix(as.numeric(sd$offsets)[obs], S, n, byrow = TRUE)
  M_1 <- as.integer(sd$M_1 %||% 0L)
  if (M_1 > 0L) {
    J_1 <- as.integer(sd$J_1)[obs]
    for (k in seq_len(M_1)) {
      r_k <- .lb_par_matrix(draws, sprintf("r_1_%d", k))
      Z_k <- as.numeric(sd[[sprintf("Z_1_%d", k)]])[obs]
      mu <- mu + r_k[, J_1, drop = FALSE] * matrix(Z_k, S, n, byrow = TRUE)
    }
  }
  ## `X`'s row and column names stay on the result of the matrix product,
  ## and a branch that does plain arithmetic on mu (beta_binomial) would
  ## copy them to the log-likelihood matrix. Return the same plain shape
  ## from every branch.
  dimnames(mu) <- NULL
  mu
}

.lb_y_matrix <- function(sd, obs, S) {
  matrix(as.numeric(sd$Y)[obs], S, length(obs), byrow = TRUE)
}

.lb_reshape <- function(v, S, n) matrix(as.numeric(v), S, n)

## The observation densities. One entry per family; `mu` is the S x n
## linear predictor from `.lb_brms_mu()`. Each returns S x n.
.LB_LOG_LIK_DENSITY <- list(

  poisson = function(mu, draws, sd, obs, opts) {
    .lb_reshape(stats::dpois(.lb_y_matrix(sd, obs, nrow(mu)), lambda = exp(mu),
                             log = TRUE), nrow(mu), ncol(mu))
  },

  ## brms `shape` is the
  ## `size` of stats::dnbinom, with mean exp(eta).
  negbinomial = function(mu, draws, sd, obs, opts) {
    shape <- matrix(as.numeric(draws[, "shape"]), nrow(mu), ncol(mu))
    .lb_reshape(stats::dnbinom(.lb_y_matrix(sd, obs, nrow(mu)), mu = exp(mu),
                               size = shape, log = TRUE), nrow(mu), ncol(mu))
  },

  ## The scale is per observation when the cell has a sigma RE.
  gaussian = function(mu, draws, sd, obs, opts) {
    sig <- .lb_gaussian_sigma(draws, sd, obs, opts)
    .lb_reshape(stats::dnorm(.lb_y_matrix(sd, obs, nrow(mu)), mean = mu,
                             sd = sig, log = TRUE), nrow(mu), ncol(mu))
  },

  ## brms student(mu, sigma, nu) has density (1 / sigma) * dt((y - mu) / sigma, nu).
  student = function(mu, draws, sd, obs, opts) {
    S <- nrow(mu); n <- ncol(mu)
    sig <- matrix(as.numeric(draws[, "sigma"]), S, n)
    nu <- matrix(as.numeric(draws[, "nu"]), S, n)
    .lb_reshape(stats::dt((.lb_y_matrix(sd, obs, S) - mu) / sig, df = nu,
                          log = TRUE), S, n) - log(sig)
  },

  bernoulli = function(mu, draws, sd, obs, opts) {
    .lb_reshape(stats::dbinom(.lb_y_matrix(sd, obs, nrow(mu)), size = 1L,
                              prob = stats::plogis(mu), log = TRUE),
                nrow(mu), ncol(mu))
  },

  ## `trials` is per
  ## observation; brms parametrizes by mean p and precision phi.
  beta_binomial = function(mu, draws, sd, obs, opts) {
    S <- nrow(mu); n <- ncol(mu)
    phi <- matrix(as.numeric(draws[, "phi"]), S, n)
    p <- 1 / (1 + exp(-mu))
    a <- p * phi
    b <- (1 - p) * phi
    Y <- .lb_y_matrix(sd, obs, S)
    tr <- matrix(as.numeric(sd$trials %||% rep(1, length(sd$Y)))[obs], S, n,
                 byrow = TRUE)
    lchoose(tr, Y) + lbeta(Y + a, tr - Y + b) - lbeta(a, b)
  },

  ## Ordered cumulative-logit: mu has no scalar intercept, the cutpoints are
  ## the ordered vector `Intercept[1..nthres]`.
  cumulative = function(mu, draws, sd, obs, opts) {
    cuts <- .lb_par_matrix(draws, "Intercept")
    nthres <- ncol(cuts)
    K_cats <- nthres + 1L
    Y <- as.integer(sd$Y)[obs]
    out <- matrix(NA_real_, nrow(mu), ncol(mu))
    for (j in seq_along(obs)) {
      y <- Y[j]
      m <- mu[, j]
      out[, j] <- if (y == 1L) log(stats::plogis(cuts[, 1L] - m))
                  else if (y == K_cats) log(stats::plogis(m - cuts[, nthres]))
                  else log(stats::plogis(cuts[, y] - m) -
                             stats::plogis(cuts[, y - 1L] - m))
    }
    out
  })

## voice: not a brms model. `beta` is a transformed parameter of
## `voice_horseshoe_w.stan` and the linear predictor is the uncentered
## `X * beta` with no intercept. It stays here so that the R path covers
## all 20 brms-class cells; `voice` itself uses the generated-quantities
## path (`voice_horseshoe_w.stan:47-56`).
.lb_voice_log_lik <- function(draws, sd, obs, opts = list()) {
  S <- nrow(draws)
  n <- length(obs)
  beta <- .lb_par_matrix(draws, "beta", expect = as.integer(sd$P))
  eta <- beta %*% t(sd$X[obs, , drop = FALSE])
  y <- matrix(as.numeric(sd$y)[obs], S, n, byrow = TRUE)
  .lb_reshape(stats::dbinom(y, size = 1L, prob = stats::plogis(eta),
                            log = TRUE), S, n)
}

#' Per-family log-likelihood reconstruction for a brms cell
#'
#' The one family table of the package. Given a family name it returns a
#' function
#' `(draws, standata, obs_idx = NULL, opts = list())` that evaluates
#' `log p(y_i | theta_s)` for every draw `s` and every observation `i` in
#' `obs_idx`, from the constrained draws and the standata alone.
#'
#' Supported keys: `gaussian`, `student`, `poisson`, `negbinomial`,
#' `bernoulli`, `beta_binomial`, `cumulative`, and
#' `bernoulli_logit_beta` for `voice`'s hand-coded horseshoe program.
#'
#' `opts` is the cell's `adapter_opts`. The only entries read are the
#' `sigma_*` ones of `pupil_sigma_group`: when the standata declares the
#' distributional-sigma random effect (`adapter_opts$sigma_re`, i.e.
#' `Z_2_sigma_1`, with `J_2`), the gaussian density uses the per-obs
#' scale `exp(Intercept_sigma + r_2_sigma_1[J_2[i]] * Z_2_sigma_1[i])`
#' instead of a scalar `sigma`.
#'
#' @param family_name family name, as `resolve_brms_family(data)$family`
#'   returns it.
#' @return A function of `(draws, standata, obs_idx, opts)` returning an
#'   S x `length(obs_idx)` matrix.
#' @export
#' @examples
#' is.function(brms_log_lik_fun("gaussian"))
brms_log_lik_fun <- function(family_name) {
  if (identical(family_name, "bernoulli_logit_beta"))
    return(function(draws, standata, obs_idx = NULL, opts = list()) {
      draws <- .lb_plain_draws(draws)
      obs <- obs_idx %||% seq_len(as.integer(standata$N))
      .lb_voice_log_lik(draws, standata, obs, opts)
    })
  dens <- .LB_LOG_LIK_DENSITY[[family_name]]
  if (is.null(dens))
    stop(sprintf(paste0("brms_log_lik_fun: no log-lik for family %s. Known: %s. ",
                        "Add an arm to .LB_LOG_LIK_DENSITY in R/adapter_brms.R"),
                 family_name, paste(names(.LB_LOG_LIK_DENSITY), collapse = ", ")))
  function(draws, standata, obs_idx = NULL, opts = list()) {
    draws <- .lb_plain_draws(draws)
    obs <- as.integer(obs_idx %||% seq_len(as.integer(standata$N)))
    .lb_check_single_grouping(
      standata,
      has_sigma_re = .lb_dup_has_sigma_re(standata, family_name, opts))
    mu <- .lb_brms_mu(draws, standata, obs, family_name, opts)
    dens(mu, draws, standata, obs, opts)
  }
}

#' Log-likelihood matrix of a brms cell, reconstructed in R
#'
#' Convenience wrapper over [brms_log_lik_fun()].
#'
#' @param draws constrained draws: a `posterior::draws_matrix` (chains
#'   merged) or any matrix with Stan variable names as column names.
#' @param standata the cell's Stan data list, from [brms_standata()].
#' @param family_name family name; see [brms_log_lik_fun()].
#' @param obs_idx observations to evaluate; `NULL` means all `N`.
#' @param opts the cell's `adapter_opts`.
#' @return An S x `length(obs_idx)` matrix of `log p(y_i | theta_s)`.
#' @export
brms_log_lik_matrix <- function(draws, standata, family_name, obs_idx = NULL,
                                opts = list()) {
  brms_log_lik_fun(family_name)(draws, standata, obs_idx, opts)
}

## ── log_lik extraction: generated quantities first ─────────────────────

## `log_lik[1] ... log_lik[N]` from a draws object, or NULL when the
## program has no such generated quantity. `voice_horseshoe_w.stan` has
## one; a mixture or marginal program can have one too.
.lb_gq_log_lik <- function(draws) {
  if (is.null(draws)) return(NULL)
  dm <- .lb_plain_draws(draws)
  cols <- grep("^log_lik\\[[0-9]+\\]$", colnames(dm), value = TRUE)
  if (length(cols) == 0L) return(NULL)
  idx <- as.integer(sub("^log_lik\\[([0-9]+)\\]$", "\\1", cols))
  matrix(as.numeric(dm[, cols[order(idx)]]), nrow = nrow(dm),
         ncol = length(cols))
}

## Which cell is this bundle from? `fit_full()`, `fit_fold()` and the
## mixture fit in `R/adapter.R` set `meta$cell` before they call
## `extract_log_lik()`. The attribute that [brms_standata()] leaves on the
## standata identifies a bundle without `meta$cell`.
.lb_bundle_cell <- function(bundle) {
  meta <- bundle$meta %||% list()
  bundle$spec %||% meta$spec %||% meta$cell %||% attr(bundle$standata, "lb_cell")
}

## The family, from the places in a bundle that can hold it. The cell
## data file decides; the code does not read `spec$family`, which is
## descriptive only.
.lb_bundle_family_name <- function(bundle) {
  meta <- bundle$meta %||% list()
  if (!is.null(meta$family_name)) return(meta$family_name)
  if (!is.null(meta$family))
    return(if (is.character(meta$family)) meta$family else meta$family$family)
  fam <- attr(bundle$standata, "lb_family_name")
  if (!is.null(fam)) return(fam)
  spec <- .lb_bundle_cell(bundle)
  if (is.null(spec))
    stop(paste0("brms extract_log_lik: the fit bundle has no log_lik, no ",
                "log_lik generated quantity, and no $meta$family_name, ",
                "standata lb_family_name attribute or $spec to resolve the ",
                "family from. Pass family_name to brms_log_lik_matrix() ",
                "instead."))
  spec <- resolve_model(spec)
  .lb_family_name(spec, readRDS(.lb_cell_path(spec, spec$data)))
}

#' Log-likelihood matrix of a fitted brms cell
#'
#' The `extract_log_lik()` override of [adapter_brms()]. Three paths, in
#' order: the matrix the fit site already stored in the bundle; the
#' `log_lik` generated quantity when the Stan program emits one; the R
#' reconstruction of [brms_log_lik_matrix()].
#'
#' The reconstruction is the normal path for brms cells: none of the 17
#' brms-generated `<cell>_brms_w.stan` programs emits `log_lik`, and
#' `brms::log_lik()` needs a `brmsfit`, which the fit sites do not build.
#'
#' @param bundle a fit bundle (class `lb_bundle`): needs `$draws` and
#'   `$standata`. The family comes from the standata's `lb_family_name`
#'   attribute (set by [brms_standata()]), from `$meta$family_name`, or
#'   from `$spec` / the standata's `lb_cell` attribute.
#' @return An S x N matrix.
#' @export
brms_extract_log_lik <- function(bundle) {
  if (!is.null(bundle$log_lik)) return(bundle$log_lik)
  gq <- .lb_gq_log_lik(bundle$draws)
  if (!is.null(gq)) return(gq)
  cell <- .lb_bundle_cell(bundle)
  ## `adapter_opts` matters for one cell: pupil_sigma_group's
  ## distributional-sigma names. Its defaults are the brms standata
  ## names, so a bundle without an identity still gets the right scale.
  opts <- if (is.null(cell)) list()
          else resolve_model(cell)$adapter_opts %||% list()
  brms_log_lik_matrix(bundle$draws, bundle$standata,
                      .lb_bundle_family_name(bundle), opts = opts)
}

## ── Log-likelihood at unconstrained draws (moment matching) ───────────

#' Fold log-likelihood at unconstrained parameter rows, for a brms cell
#'
#' The `log_lik_upars()` member of [adapter_brms()]. Moment matching
#' perturbs the draws in the unconstrained space and then needs
#' `log p(y_fold | theta(upars))` at the perturbed rows, which is the
#' `log_lik_i_upars` closure of `loo::loo_moment_match.default()`.
#'
#' Two steps, both reused from other code of this package:
#' `fit$constrain_variables()` per row (`.lb_constrain_draws()`,
#' `R/est_mm.R`) and the per-family reconstruction
#' [brms_log_lik_matrix()].
#'
#' The function resolves the family and the cell-specific
#' `adapter_opts` once, when it builds the closure, and not in each
#' moment-matching iteration.
#'
#' @param bundle A fit bundle with an available `$fit` (a draws-only bundle
#'   cannot constrain new draws) and its `$standata`.
#' @param obs_idx Observation indices of one fold, from [fold_obs()].
#' @return A function `(upars, sum_obs = TRUE)`. With `sum_obs = TRUE`
#'   (what `est_psis_mm()` calls) it returns the length-`S'` vector
#'   summed over the fold's observations, which is the LOGO fold term
#'   and, for LOO, the single observation. With `sum_obs = FALSE` it
#'   returns the `S' x length(obs_idx)` matrix.
#' @export
brms_log_lik_upars <- function(bundle, obs_idx) {
  if (is.null(bundle$fit))
    stop(paste0("log_lik_upars: the bundle has no fit object, so ",
                "constrain_variables() cannot map the unconstrained rows ",
                "back. A draws-only bundle can run psis, not psis_mm."))
  sd <- bundle$standata
  if (is.null(sd))
    stop("log_lik_upars: the bundle has no standata")
  fam <- .lb_bundle_family_name(bundle)
  cell <- .lb_bundle_cell(bundle)
  opts <- if (is.null(cell)) list()
          else resolve_model(cell)$adapter_opts %||% list()
  obs <- as.integer(obs_idx)
  ## Without observations the matrix below has no column, and
  ## `rowSums()` of it is a fold log-likelihood of 0.
  if (length(obs) == 0L)
    stop("log_lik_upars: obs_idx is empty")
  fit <- bundle$fit
  function(upars, sum_obs = TRUE) {
    draws <- .lb_constrain_draws(fit, upars)
    ll <- brms_log_lik_matrix(draws, sd, fam, obs_idx = obs, opts = opts)
    if (isTRUE(sum_obs)) rowSums(ll) else ll
  }
}

## ── Physical bound of the held-out likelihood ─────────────────────────

## The `y_bound()` member of [adapter_brms()]: the product over the
## fold's observations of `brute_y_max(family, y_i, sigma_min_i)`
## (`R/diagnostics.R`), for LOO and LOGO folds alike.
##
## * The family is the cell data's ([.lb_bundle_family_name()]); the
##   response is the standata `Y` (`y` for the hand-coded voice program).
## * `sigma_min_i` is the 5 % quantile of observation i's residual-SD
##   draws of this bundle (the fold refit), for gaussian and student only,
##   through [.lb_gaussian_sigma()], which also covers the distributional
##   sigma of pupil_sigma_group. A failure gives NULL, so the gaussian
##   bound falls back to `Inf`.
## * Any error gives `Inf`.
#' @noRd
.lb_brms_y_bound <- function(bundle, obs_idx) {
  tryCatch({
    sd <- bundle$standata
    cell <- .lb_bundle_cell(bundle)
    spec <- if (is.null(cell)) NULL else resolve_model(cell)
    opts <- (spec %||% list())$adapter_opts %||% list()
    ## voice is the one brms-class cell with a hand-coded program
    ## (`uses_brms = FALSE`); its data-file family resolves to the log-likelihood
    ## kernel name. Its bound is the Bernoulli bound 1, which is the rule
    ## of the registry family `bernoulli`.
    fam <- if (isFALSE(opts$uses_brms)) spec$family
           else .lb_bundle_family_name(bundle)
    y <- as.numeric(sd$Y %||% sd$y)
    obs <- as.integer(obs_idx)
    ## The cell's own bound replaces the family table. Without it, the
    ## generated-quantities path has no bound: its family can be outside
    ## the table, and the sigma draws of the R path need not exist there.
    own <- .lb_cell_y_max(spec, y, obs)
    if (!is.null(own)) return(own)
    if (.lb_bundle_gq_path(bundle)) return(Inf)
    sig_draws <- if (fam %in% c("gaussian", "student"))
      tryCatch(.lb_plain_draws(bundle$draws), error = function(e) NULL)
    else NULL
    sigma_min_at <- function(i) {
      if (is.null(sig_draws)) return(NULL)
      sv <- tryCatch(as.numeric(.lb_gaussian_sigma(sig_draws, sd, i, opts)),
                     error = function(e) NULL)
      if (is.null(sv) || !length(sv) || !all(is.finite(sv))) return(NULL)
      unname(stats::quantile(sv, probs = 0.05))
    }
    .lb_dup_fold_y_bound(fam, obs, y_at = function(i) y[i],
                         sigma_min_at = sigma_min_at)
  }, error = function(e) Inf)
}

## ── The adapter ───────────────────────────────────────────────────────

#' Adapter for the brms cells
#'
#' [adapter_base()] with seven overrides:
#'
#' * `stan_source(spec, role, data)`, `fit_sampling(spec, sampling, data)`:
#'   on the generated-quantities log-likelihood path (any brms family),
#'   the base program is a copy with `log_lik` in its generated
#'   quantities, fitted with 18 significant digits; else the base
#'   behavior.
#' * `n_obs(spec, data)`: `nrow(data$data)`.
#' * `standata(spec, data, train_idx)`: [brms_standata()]: full N,
#'   `weights = 0` on the held-out rows (the file header gives the reason).
#' * `extract_log_lik(bundle)`: [brms_extract_log_lik()].
#' * `log_lik_upars(bundle, obs_idx)`: [brms_log_lik_upars()], the
#'   log-likelihood at perturbed unconstrained draws that `est_psis_mm()` needs.
#' * `y_bound(bundle, obs_idx)`: the family-aware physical bound of the
#'   held-out likelihood for the brute-force truncGPD diagnostics
#'   (`brute_y_max()` per observation, multiplied over a group).
#'
#' Everything else is inherited: `load_data()`, `fit_full()`,
#' `fit_fold()`, `fit_mixture()`, `log_lik_fold()`, `log_density()`,
#' `unconstrain()`, `integrated_log_lik()`. In particular
#' `log_lik_fold()` needs no LOGO branch: `fold_obs()` gives it every
#' observation of the group and the inherited `rowSums()` is the joint
#' group score.
#'
#' @return A list of functions with the members of [adapter_base()].
#' @export
adapter_brms <- function() {
  ## Overrides go through `adapter_base(overrides = )`: the base closures
  ## (`fit_full()`, `fit_fold()`) resolve `standata()` and
  ## `extract_log_lik()` in their own environment, so a later assignment
  ## into the returned list would leave them on the abstract base.
  base <- adapter_base()
  adapter_base(overrides = list(
    n_obs           = function(spec, data) nrow(data$data),
    standata        = function(spec, data, train_idx = NULL)
                        brms_standata(spec, data, train_idx),
    ## The generated-quantities path compiles a copy of the base program
    ## with `log_lik` ([.lb_loglik_stan_source()]) and fits it with 18
    ## significant digits.
    stan_source     = function(spec, role = "base", data = NULL) {
                        path <- base$stan_source(spec, role)
                        if (!identical(role, "base")) return(path)
                        spec <- resolve_model(spec)
                        if (is.null(data)) data <- base$load_data(spec)
                        if (!.lb_brms_gq_path(spec, data)) return(path)
                        out <- .lb_loglik_stan_file(path)
                        attr(out, "lb_include_dir") <- dirname(path)
                        out
                      },
    fit_sampling    = function(spec, sampling, data) {
                        spec <- resolve_model(spec)
                        if (.lb_brms_gq_path(spec, data) && is.null(sampling$sig_figs))
                          sampling$sig_figs <- 18L
                        sampling
                      },
    extract_log_lik = function(bundle) brms_extract_log_lik(bundle),
    log_lik_upars   = function(bundle, obs_idx)
                        if (.lb_bundle_gq_path(bundle))
                          stan_log_lik_upars(bundle, obs_idx, sig_figs = 18L)
                        else brms_log_lik_upars(bundle, obs_idx),
    y_bound         = function(bundle, obs_idx)
                        .lb_brms_y_bound(bundle, obs_idx)))
}
