## io.R --- the only writer near a results tree, plus the one path
## convention for every class.
##
## A write that opens a symlink follows the link, so a `saveRDS()` into a
## tree of symlinks overwrites the link targets. `saveRDS()` does not
## check what it overwrites. `safe_saveRDS()` checks, and it writes
## through a temporary file, so an interrupted write cannot leave a
## truncated `.rds`.

## ── Guarded writes ────────────────────────────────────────────────────

#' Write an `.rds`, refusing to follow a symlink or touch a protected tree
#'
#' The write has three guards, in this order:
#'
#' 1. the destination is resolved through its parent (so a symlinked
#'    *directory* is caught too) and refused if it is inside a
#'    protected tree or if it exists with `overwrite = FALSE`. A
#'    refused write changes nothing at the destination;
#' 2. a pre-existing symlink at `path` is removed, and the write is
#'    refused if the destination is still a symlink afterwards;
#' 3. the object is written to a temporary file in the destination
#'    directory and renamed into place, so readers never see a partial
#'    file and a failed write leaves the previous version intact. A
#'    write that fails removes the temporary file.
#'
#' @param object object to write.
#' @param path destination path. Its directory is created if needed.
#' @param overwrite if `FALSE`, refuse to replace an existing file.
#' @param protect directory prefixes that must never be written through;
#'   compared by path component, so `refs_bfre` is not matched by
#'   `refs`. Default: [lb_protected_roots()], set by
#'   `LOOBENCH_PROTECTED_ROOTS`.
#' @param allow_protected set `TRUE` only in code that maintains a
#'   protected tree (fetch / restore / assembly). The argument makes the
#'   intent explicit at the call site.
#' @return The resolved path written, invisibly.
#' @export
#' @examples
#' p <- file.path(tempdir(), "x.rds")
#' safe_saveRDS(list(a = 1), p)
#' readRDS(p)$a
safe_saveRDS <- function(object, path, overwrite = TRUE,
                         protect = lb_protected_roots(),
                         allow_protected = FALSE) {
  ## 1. Find the real destination of the write. Resolve the parent (the
  ##    file may not exist yet) and re-attach the basename.
  parent <- dirname(path)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  real_parent <- tryCatch(normalizePath(parent, mustWork = TRUE),
                          error = function(e) parent)
  final <- file.path(real_parent, basename(path))
  if (!isTRUE(allow_protected)) {
    hit <- Filter(function(p) .lb_path_inside(final, p), protect)
    if (length(hit) > 0)
      stop(sprintf(paste0("safe_saveRDS: refusing to write inside a protected tree\n",
                          "  requested  : %s\n  resolves to: %s\n  protected  : %s\n",
                          "  If this write is legitimate, pass allow_protected = TRUE ",
                          "at the call site."),
                   path, final, hit[[1L]]))
  }
  if (!isTRUE(overwrite) && file.exists(final))
    stop(sprintf("safe_saveRDS: %s exists and overwrite = FALSE", final))
  ## 2. Remove a pre-existing symlink so that the write creates a real
  ##    file, and verify the removal. It runs after the two refusals
  ##    above: a refused write must leave the symlink in place.
  link <- suppressWarnings(Sys.readlink(path))
  if (!is.na(link) && nzchar(link)) {
    unlink(path)
    link2 <- suppressWarnings(Sys.readlink(path))
    if (!is.na(link2) && nzchar(link2))
      stop(sprintf("safe_saveRDS: destination is still a symlink after unlink: %s", path))
  }
  ## 3. Write to a temporary file in the same directory, then rename.
  ##    On one filesystem the rename is atomic, so a killed daemon cannot
  ##    leave a truncated .rds for the assembler to read. A write that
  ##    fails part way removes the temporary file, so a failed write
  ##    leaves no file behind.
  tmp <- tempfile(pattern = paste0(basename(final), "."), tmpdir = real_parent)
  written <- FALSE
  on.exit(if (!written) unlink(tmp), add = TRUE)
  saveRDS(object, tmp)
  if (!file.rename(tmp, final))
    stop(sprintf("safe_saveRDS: could not rename %s -> %s", tmp, final))
  written <- TRUE
  invisible(final)
}

#' Directory prefixes `safe_saveRDS()` refuses to write through
#'
#' The directories of `lb_config()$protected_roots`
#' (`LOOBENCH_PROTECTED_ROOTS`): read-only input trees that a write must
#' never reach. New outputs go under `lb_config()$refs_root`.
#'
#' @return Character vector of directory paths; empty when none is set.
#' @export
lb_protected_roots <- function() {
  lb_config()$protected_roots
}

## Path-component containment: `refs` must not match `refs_bfre`.
## A plain startsWith() on the string matches it.
.lb_path_inside <- function(path, prefix) {
  if (!nzchar(prefix)) return(FALSE)
  rp <- tryCatch(normalizePath(prefix, mustWork = FALSE), error = function(e) prefix)
  nzchar(rp) && (identical(path, rp) || startsWith(path, paste0(rp, "/")))
}

## ── Output paths (one convention for every class) ─────────────────────

#' Sweep directory for a (cell, S) sweep
#'
#' `<root>/<cell>/S<S>[_<tag>]`, the same for every class. The cell id
#' is used verbatim.
#'
#' @param spec model registry entry (needs `$id`).
#' @param S total post-warmup draws.
#' @param tag optional method/vintage suffix, e.g. `"ij"`.
#' @param root results root; defaults to `lb_config()$refs_root`.
#' @return A directory path.
#' @export
#' @examples
#' resume_dir_for(list(id = "sleep"), 4000, root = "refs_loobench")
resume_dir_for <- function(spec, S, tag = "", root = lb_config()$refs_root) {
  file.path(root, spec$id,
            sprintf("S%d%s", as.integer(S),
                    if (nzchar(tag)) paste0("_", tag) else ""))
}

#' Path of one fold checkpoint
#'
#' `<dir>/<cell>_rep<NNN>_folds/fold<NNNN>.rds`.
#'
#' @param dir sweep directory, typically from [resume_dir_for()].
#' @param spec model registry entry (needs `$id`).
#' @param rep_id rep index.
#' @param fold fold index.
#' @return A file path.
#' @export
#' @examples
#' fold_ckpt_path("refs_loobench/sleep/S4000", list(id = "sleep"), 1, 12)
fold_ckpt_path <- function(dir, spec, rep_id, fold) {
  file.path(dir, sprintf("%s_rep%03d_folds", spec$id, as.integer(rep_id)),
            sprintf("fold%04d.rds", as.integer(fold)))
}

#' Path of one assembled per-rep file
#'
#' `<dir>/<cell>_rep<NNN>.rds`.
#'
#' @inheritParams fold_ckpt_path
#' @return A file path.
#' @export
#' @examples
#' per_rep_path("refs_loobench/sleep/S4000", list(id = "sleep"), 7)
per_rep_path <- function(dir, spec, rep_id) {
  file.path(dir, sprintf("%s_rep%03d.rds", spec$id, as.integer(rep_id)))
}

#' Path of one rep's IJ-MCSE sidecar
#'
#' `<dir>/<cell>_rep<NNN>_ij.rds`, next to the per-rep file and the
#' `_folds/` directory. The pruning of the fold checkpoints (which saves
#' inodes on the cluster file system) does not touch it.
#' `run_task()` writes it when a method needs every fold of the rep
#' (`config$ij_mcse = TRUE`, `R/worker.R`). `exec/run_sweep.R` counts
#' the files to report `ij_sidecars = n/reps`.
#'
#' One definition of the name: the writer, the counter and the tests all
#' call this function.
#'
#' @inheritParams fold_ckpt_path
#' @return A file path.
#' @export
#' @examples
#' ij_sidecar_path("refs_loobench/sleep/S4000", list(id = "sleep"), 7)
ij_sidecar_path <- function(dir, spec, rep_id) {
  file.path(dir, sprintf("%s_rep%03d_ij.rds", spec$id, as.integer(rep_id)))
}

#' Path of one rep's per-draw IJ sidecar
#'
#' `<dir>/<cell>_rep<NNN>_ijdraws.rds`, next to the IJ sidecar
#' ([ij_sidecar_path()]). `run_task()` writes it when `cvbridge` runs
#' with `config$ij_mcse = TRUE` and `config$ij_draws = TRUE`
#' (`R/worker.R`). It holds, per component (`cvbridge`,
#' `cvbridge_mmall`) and per fold, the log-ratio inputs of the bridge:
#' `l1` at the refit draws (chain-major) and `l2` at the full-fit draws,
#' the refit chain count `n_chains_loo` and, for the MM component, the
#' mean shift `delta`. `l2` can hold `-Inf` (an MM draw on a parameter
#' boundary). The bridge on `l1` and `l2` with the default configuration
#' gives the IJ influence vectors again. With these, a diagnostic of the
#' influence terms (an ESS, a Pareto k, batch means at a fixed shift)
#' needs no new fit.
#'
#' For the variance that comes from the estimate of `delta`, the MM
#' component also has the block-shift records `batch`, a list named
#' `K4` and `K8` (the block counts of `LB_IJ_DRAWS_BATCHES`). Each
#' record holds `K`, the inputs `l1` and `l2` with one shift per
#' contiguous block of draws, the shifts `delta` (one row per block)
#' and the block sizes `blocks_loo` and `blocks_full`. A bridge on one
#' block with these inputs repeats the MM procedure, the shift included,
#' on that block; the same block of the inputs with the full-sample
#' shift is its pair. The rules of the comparison (centering, the
#' scaling with the block size, the pooling, dropped blocks) are in the
#' source comment of `.lb_mm_batch_inputs()` (`R/est_bridge.R`). In
#' these records `l1` can hold `+Inf` and `l2` can hold `-Inf`.
#'
#' A component enters only when every fold of the rep has its record;
#' `incomplete` names a component that is left out, and a component
#' whose block-shift records are missing on some folds (`<id> batch
#' k/n folds`; check `names(batch)` per fold). A fold without
#' influence terms (the bridge failed, or the influence was not
#' available) and a resume from checkpoints of a sweep without
#' `ij_draws` both leave a component out. A rep that is already
#' assembled gets no file. Check `names(methods)` before use.
#'
#' Size: about `64 S` bytes per fold (eight vectors of about `S`
#' doubles: two per component and two per block-shift record) plus
#' `96 P` bytes for the shifts (`P` parameters), for example 34 MB per
#' rep for 133 folds at `S = 4000`. The fold checkpoints hold the same
#' records until the prune, or permanently with `--keep-ckpts`.
#'
#' One definition of the name: the writer, the counter and the tests all
#' call this function.
#'
#' @inheritParams fold_ckpt_path
#' @return A file path.
#' @export
#' @examples
#' ij_draws_sidecar_path("refs_loobench/sleep/S4000", list(id = "sleep"), 7)
ij_draws_sidecar_path <- function(dir, spec, rep_id) {
  file.path(dir, sprintf("%s_rep%03d_ijdraws.rds", spec$id,
                         as.integer(rep_id)))
}

#' Path of one rep's mixture fit-diagnostic sidecar
#'
#' `<dir>/<cell>_rep<NNN>_fitdiag.rds`, next to the per-rep file, the IJ
#' sidecar and the `_folds/` directory. The pruning of the fold
#' checkpoints does not touch it.
#' `run_task()` writes it when the task ran at least one mixture fit
#' (`R/worker.R`). It holds the convergence diagnostics of the mixture
#' fits and the ESS of the common weight `u` of each MixIS method of
#' the task. These are rep-level quantities of a fit that the per-rep
#' frame does not keep, so they cannot be columns.
#'
#' One definition of the name: the writer, the readers and the tests all
#' call this function.
#'
#' @inheritParams fold_ckpt_path
#' @return A file path.
#' @export
#' @examples
#' fitdiag_sidecar_path("refs_loobench/sleep/S4000", list(id = "sleep"), 7)
fitdiag_sidecar_path <- function(dir, spec, rep_id) {
  file.path(dir, sprintf("%s_rep%03d_fitdiag.rds", spec$id,
                         as.integer(rep_id)))
}

#' Path of one rep's draws sidecar
#'
#' `<dir>/<cell>_rep<NNN>_draws.rds`, next to the per-rep file and the
#' other sidecars. A sweep with `keep_draws = TRUE` (`--keep-draws`)
#' writes it when it assembles the rep ([assemble_per_rep()]), before the
#' pruning of the fold checkpoints. It holds, per fold, the held-out
#' log-likelihood at the full-fit draws and, where `brute` ran, the
#' held-out log-likelihood at the fold-refit draws with its two bounds.
#' Where integrated methods ran, it also holds the integrated held-out
#' log-likelihood at the full-fit draws (per mode) and at the refit
#' draws of each integrated brute-force method (with the bounds).
#' With these, a diagnostic of the per-draw values (for example another
#' finite-sample cap of [truncgpd_mcse()]) needs no new fit.
#'
#' One definition of the name: the writer and the tests call this
#' function.
#'
#' @inheritParams fold_ckpt_path
#' @return A file path.
#' @export
#' @examples
#' draws_sidecar_path("refs_loobench/sleep/S4000", list(id = "sleep"), 7)
draws_sidecar_path <- function(dir, spec, rep_id) {
  file.path(dir, sprintf("%s_rep%03d_draws.rds", spec$id,
                         as.integer(rep_id)))
}

## ── Stan sources ──────────────────────────────────────────────────────

#' Copy a Stan file together with its `#include`s
#'
#' `cmdstanr` resolves `#include` relative to the compiled file, so
#' a `.stan` copied into a scratch directory without its
#' `.stanfunctions` siblings gives the unclear "An error occured during
#' compilation!". In a sweep, every task then fails, but the sweep
#' directory can still show a file per rep.
#'
#' The copy follows includes transitively. A missing include stops here
#' with an error that names both files, before the compiler runs.
#'
#' @param src path of the top-level `.stan` file.
#' @param dest_dir destination directory; created if needed.
#' @return The path of the copied top-level file.
#' @export
copy_stan_with_includes <- function(src, dest_dir) {
  if (!file.exists(src))
    stop(sprintf("copy_stan_with_includes: %s does not exist", src))
  dir.create(dest_dir, showWarnings = FALSE, recursive = TRUE)
  dest <- file.path(dest_dir, basename(src))
  .lb_sw_copy_file(src, dest)
  src_dir <- dirname(src)
  seen <- character(0)
  queue <- src
  while (length(queue)) {
    f <- queue[1]; queue <- queue[-1]
    if (f %in% seen || !file.exists(f)) next
    seen <- c(seen, f)
    inc <- grep("^\\s*#include", readLines(f, warn = FALSE), value = TRUE)
    if (!length(inc)) next
    inc <- trimws(sub("//.*$", "", gsub("[<>\"']", "",
                                        sub("^\\s*#include\\s*", "", inc))))
    inc <- inc[nzchar(inc)]
    for (i in inc) {
      from <- file.path(src_dir, i)
      if (!file.exists(from))
        stop(sprintf("%s #includes %s, absent from %s", basename(f), i, src_dir))
      .lb_sw_copy_file(from, file.path(dest_dir, i))
      queue <- c(queue, from)
    }
  }
  dest
}

## Copy one file and stop when the copy fails. The destination directory
## is created first: an `#include sub/x.stanfunctions` needs
## `<dest_dir>/sub`, and `file.copy()` reports a missing directory with a
## warning and `FALSE`, which the compiler then reports as a syntax
## error in the include.
#' @noRd
.lb_sw_copy_file <- function(from, to) {
  d <- dirname(to)
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  ok <- isTRUE(suppressWarnings(file.copy(from, to, overwrite = TRUE)))
  if (!ok)
    stop(sprintf("copy_stan_with_includes: could not copy %s to %s", from, to))
  invisible(to)
}
