## sweep_sampler.R --- the sampler settings a user gives to a sweep.
##
## The user gives the cmdstanr `$sample()` arguments (`chains`,
## `iter_warmup`, `iter_sampling`, `adapt_delta`, `max_treedepth`,
## `sig_figs`, and others through `...`). `S = chains * iter_sampling`
## names the sweep directory and is the S of the audit, so it is passed
## as `runtime$S`. Every other setting is passed as a patch
## (`runtime$sampler_patch`). The daemon merges the patch over the
## cell's own sampler, `sampling_for(cell, S)`. That sampler holds the
## registry values, for example the `adapt_delta` of a cell. The daemon
## then sets `iter_sampling = S / chains` (`.lb_sampling_with_patch()`).
## The same function gives the sampler that the sweep manifest records,
## so the record and the fits cannot differ.

## `$sample()` arguments that loobench sets itself, or that would change
## the draw count behind S (`thin`). They are refused in `...`.
LB_SAMPLE_RESERVED <- c("data", "seed", "init", "parallel_chains", "refresh",
                        "output_dir", "output_basename", "thin",
                        "show_messages", "show_exceptions", "threads_per_chain")

## The patch of one sweep. NULL arguments are not part of it (the cell's
## value applies). `extra` is a named list of other `$sample()`
## arguments. Returns NULL when nothing is set.
#' @noRd
.lb_sampler_patch <- function(chains = NULL, iter_warmup = NULL,
                               adapt_delta = NULL, max_treedepth = NULL,
                               sig_figs = NULL, extra = list()) {
  pos_int <- function(x, nm, lo = 1L, hi = .Machine$integer.max) {
    if (is.null(x)) return(NULL)
    v <- suppressWarnings(as.integer(x))
    ok <- length(v) == 1L && !is.na(v) && v >= lo && v <= hi &&
      isTRUE(all.equal(as.numeric(v), suppressWarnings(as.numeric(x))))
    if (!ok)
      stop(sprintf("%s must be one integer in %d..%d, got %s", nm, lo, hi,
                   paste(format(x), collapse = " ")), call. = FALSE)
    v
  }
  patch <- list(chains = pos_int(chains, "chains"),
                iter_warmup = pos_int(iter_warmup, "iter_warmup", lo = 0L),
                max_treedepth = pos_int(max_treedepth, "max_treedepth"),
                sig_figs = pos_int(sig_figs, "sig_figs", hi = 18L))
  if (!is.null(adapt_delta)) {
    a <- suppressWarnings(as.numeric(adapt_delta))
    if (length(a) != 1L || is.na(a) || a <= 0 || a >= 1)
      stop(sprintf("adapt_delta must be one number in (0, 1), got %s",
                   paste(format(adapt_delta), collapse = " ")), call. = FALSE)
    patch$adapt_delta <- a
  }
  patch <- Filter(Negate(is.null), patch)
  if (length(extra)) {
    if (is.null(names(extra)) || any(!nzchar(names(extra))))
      stop("other $sample() arguments must be named", call. = FALSE)
    bad <- intersect(names(extra), LB_SAMPLE_RESERVED)
    if (length(bad))
      stop(sprintf(paste0("$sample() argument(s) %s cannot be set: loobench sets ",
                          "them itself (thin would change the draw count behind S)"),
                   paste(bad, collapse = ", ")), call. = FALSE)
    patch$extra <- extra
  }
  if (length(patch)) patch else NULL
}

## The sampler of one cell at S with a patch: the cell's own sampler,
## the patch on top, then `iter_sampling = S / chains`.
#' @noRd
.lb_sampling_with_patch <- function(cell, S, patch = NULL) {
  sp <- sampling_for(cell, S)
  if (!length(patch)) return(sp)
  for (k in setdiff(names(patch), "extra")) sp[[k]] <- patch[[k]]
  if (length(patch$extra)) sp$extra <- patch$extra
  S <- as.integer(S)
  ch <- as.integer(sp$chains)
  if (S %% ch != 0L)
    stop(sprintf("S = %d draws is not a multiple of chains = %d", S, ch), call. = FALSE)
  sp$iter_sampling <- S %/% ch
  sp
}

## The sampler of one cell of a launch, as its fits use it: the script's
## `--sig-figs` list (`lb_sampling_override()`), else the cell's sampler
## with the launch's patch. The manifest records it, and the resume
## check compares it.
#' @noRd
lb_cell_sampler <- function(args, cl) {
  lb_sampling_override(cl$id, cl$S, args$sig_figs %||% NA_integer_) %||%
    .lb_sampling_with_patch(cl$id, cl$S, args$sampler_patch)
}

## One line for the banner: the settings of the patch, "-" without one.
#' @noRd
lb_sampler_label <- function(patch) {
  if (!length(patch)) return("-")
  main <- patch[setdiff(names(patch), "extra")]
  parts <- sprintf("%s=%s", names(main), vapply(main, function(v) format(v), character(1)))
  if (length(patch$extra))
    parts <- c(parts, sprintf("%s=%s", names(patch$extra),
                              vapply(patch$extra, function(v) paste(format(v), collapse = ","),
                                     character(1))))
  paste(parts, collapse = " ")
}

## The sampler recorded in the manifest of an existing sweep directory
## that already holds output, compared with the sampler of this launch.
## NULL when the launch may resume there; else a message.
##
## A manifest without a sampler record counts as the cell's default
## sampler, with the precision of its `sig_figs` field, else the
## precision of the registry entry of the cell. An absent precision on
## either side is the CmdStan default ([LB_CMDSTAN_SIG_FIGS]).
#' @noRd
lb_sampler_conflict <- function(dir, cell, S, sampler) {
  if (!dir.exists(dir)) return(NULL)
  out <- list.files(dir, pattern = "_rep[0-9]+(\\.rds|_folds)$")
  if (!length(out)) return(NULL)
  mf <- file.path(dir, "_sweep_manifest.json")
  old <- if (file.exists(mf))
           tryCatch(jsonlite::read_json(mf, simplifyVector = TRUE),
                    error = function(e) NULL)
  rec <- old$sampler
  if (is.null(rec)) {
    rec <- sampling_for(cell, S)
    ## A manifest without a sampler record does not state the precision
    ## of its output. Two sources speak for it: the `sig_figs` field of
    ## such a manifest (the `--sig-figs` flag of that launch) and the
    ## precision that the registry entry of the cell declares
    ## (`student_r2d2`). The `cholesky_factor_corr` default of
    ## `sampling_for()` does not, so a launch that raises the precision
    ## of such a cell stops.
    rec$sig_figs <- .lb_cell_registry_sig_figs(cell)
    if (!is.null(old$sig_figs)) rec$sig_figs <- old$sig_figs
  }
  ## A record without `sig_figs` belongs to output of the CmdStan
  ## default, so both sides read an absent value as that default. A
  ## launch may then continue such a directory with
  ## `sig_figs = LB_CMDSTAN_SIG_FIGS`.
  with_default <- function(x) {
    x$sig_figs <- suppressWarnings(as.integer(x$sig_figs %||%
                                                LB_CMDSTAN_SIG_FIGS))
    x
  }
  rec <- with_default(rec)
  sampler <- with_default(sampler)
  keys <- c("chains", "iter_warmup", "iter_sampling", "adapt_delta",
            "max_treedepth", "sig_figs")
  fmt <- function(v) if (is.null(v) || !length(v)) "-" else paste(format(unlist(v)), collapse = ",")
  ex_old <- rec$extra %||% list()
  ex_new <- sampler$extra %||% list()
  val <- function(x, ex, k) if (k %in% keys) x[[k]] else ex[[k]]
  all_k <- c(keys, union(names(ex_old), names(ex_new)))
  diff <- Filter(function(k) !identical(fmt(val(rec, ex_old, k)), fmt(val(sampler, ex_new, k))),
                 all_k)
  if (!length(diff)) return(NULL)
  was <- vapply(diff, function(k) fmt(val(rec, ex_old, k)), character(1))
  now <- vapply(diff, function(k) fmt(val(sampler, ex_new, k)), character(1))
  ## The second way out names the settings of the directory. A setting
  ## that the record does not hold has no value to name, so it stays
  ## out of that list. The precision of a cell with a
  ## `cholesky_factor_corr` parameter stays out of it too: new reps at
  ## the lower precision would fail, so the way out is another tag.
  chol <- .lb_cell_has_cholesky_corr(resolve_model(cell))
  have <- was != "-" & !(chol & diff == "sig_figs")
  fix <- if (any(have))
           sprintf(", or the settings of the directory (%s)",
                   paste(sprintf("%s = %s", diff[have], was[have]),
                         collapse = ", "))
         else ""
  note <- if (chol && "sig_figs" %in% diff)
            sprintf(paste0(" The cell has a cholesky_factor_corr parameter: ",
                           "CmdStan 2.40 and newer stop in ",
                           "cholesky_corr_free when the CSV has %s digits, ",
                           "and CmdStan 2.39 has no such check."),
                    was[diff == "sig_figs"])
          else ""
  sprintf(paste0("%s: %s already holds output made with other sampler settings ",
                 "(%s). A resume would mix two samplers in one directory; use ",
                 "another tag%s.%s"),
          cell, dir,
          paste(sprintf("%s %s -> %s", diff, was, now), collapse = "; "), fix,
          note)
}
