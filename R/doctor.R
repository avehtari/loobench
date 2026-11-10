## doctor.R --- check the installation before the first sweep.
##
## `lb_doctor()` reads the environment and reports one row per item:
## R, the R packages, the development checkouts, CmdStan, the SLURM
## commands, the results root and the site. It fits nothing and
## compiles nothing; it writes one empty test file into the results
## root (and removes it) only when the root exists.

## The R packages that every run needs (`Imports` of DESCRIPTION, plus
## `devtools`, which the daemons use to load the checkouts), with a
## lower version bound where loobench needs one.
.LB_DOCTOR_PACKAGES <- list(
  brms = NULL, cmdstanr = NULL, devtools = NULL, jsonlite = NULL, loo = NULL,
  matrixStats = NULL, mirai = NULL, posterior = "1.7.1")

## One row of the report.
#' @noRd
.lb_doc_row <- function(item, status, value, fix = "")
  data.frame(item = item, status = status, value = value, fix = fix,
             stringsAsFactors = FALSE)

## The version of an installed package, or NA.
#' @noRd
.lb_doc_pkg_version <- function(pkg)
  tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_)

## The CmdStan version of a CmdStan directory, from its makefile; NA
## when it cannot be read.
#' @noRd
.lb_doc_cmdstan_version <- function(path) {
  mk <- file.path(path, "makefile")
  if (!file.exists(mk)) return(NA_character_)
  ln <- grep("^CMDSTAN_VERSION\\s*:?=", readLines(mk, warn = FALSE), value = TRUE)
  if (!length(ln)) return(NA_character_)
  trimws(sub("^CMDSTAN_VERSION\\s*:?=\\s*", "", ln[[1L]]))
}

## The CmdStan path to check: the argument, else `lb_config()$cmdstan`
## (the `CMDSTAN` of the environment), else the path that cmdstanr has
## set (NA when none).
#' @noRd
.lb_doc_cmdstan_path <- function(cmdstan) {
  if (!is.null(cmdstan)) return(path.expand(cmdstan))
  env <- lb_config()$cmdstan
  if (nzchar(env)) return(env)
  tryCatch(suppressMessages(cmdstanr::cmdstan_path()), error = function(e) NA_character_)
}

## A development dependency: the checkout of `dir` when it has a
## DESCRIPTION, else the installed package.
#' @noRd
.lb_doc_dev_dep <- function(item, pkg, dir, needed_by, fix) {
  if (file.exists(file.path(dir, "DESCRIPTION")))
    return(.lb_doc_row(item, "ok", sprintf("checkout %s (%s)", dir, .lb_source_sha(dir))))
  v <- .lb_doc_pkg_version(pkg)
  if (!is.na(v))
    return(.lb_doc_row(item, "ok", sprintf("installed %s %s (no checkout at %s)", pkg, v, dir)))
  .lb_doc_row(item, "warn", sprintf("neither a checkout at %s nor an installed %s", dir, pkg),
              sprintf("%s; without it %s do not run", fix, needed_by))
}

#' Check the installation
#'
#' Reports, one row per item, whether loobench can run here: R, the R
#' packages, the development checkouts of `posterior` and `iwmm`,
#' CmdStan (path and version), the SLURM commands `sbatch`
#' and `squeue`, the results root (it exists or can be made, it is
#' writable, it is not a protected root), and the site. A `fail` row
#' stops every sweep; a `warn` row stops some methods or the cluster
#' mode. Nothing is fitted or compiled.
#'
#' @param root Results root of the sweeps (`root =` of [run_sweep()]).
#' @param cmdstan CmdStan directory to check; `NULL` checks `CMDSTAN`,
#'   else the path that cmdstanr has set.
#' @return An object of class `lb_doctor`: `checks` (a data.frame with
#'   `item`, `status` (`ok`, `warn`, `fail`), `value` and `fix`) and `ok`
#'   (`TRUE` when no row fails). It prints as a report.
#' @export
#' @examples
#' \dontrun{
#' lb_doctor(root = "myproject/refs")
#' }
lb_doctor <- function(root = lb_config()$refs_root, cmdstan = NULL) {
  cfg <- lb_config()
  rows <- list()
  add <- function(r) rows[[length(rows) + 1L]] <<- r

  add(.lb_doc_row("R", "ok", R.version.string))

  for (pkg in names(.LB_DOCTOR_PACKAGES)) {
    v <- .lb_doc_pkg_version(pkg)
    need <- .LB_DOCTOR_PACKAGES[[pkg]]
    if (is.na(v))
      add(.lb_doc_row(sprintf("package %s", pkg), "fail", "not installed",
                      sprintf("install.packages(\"%s\")", pkg)))
    else if (!is.null(need) && utils::compareVersion(v, need) < 0)
      add(.lb_doc_row(sprintf("package %s", pkg), "fail", v,
                      sprintf("needs %s %s or later", pkg, need)))
    else add(.lb_doc_row(sprintf("package %s", pkg), "ok", v))
  }

  add(.lb_doc_dev_dep("posterior source", "posterior", cfg$posterior_dir,
                      "the development features", "set POSTERIOR_DIR or install posterior"))
  add(.lb_doc_dev_dep("iwmm", "iwmm", cfg$iwmm_dir, "brute_mm",
                      "set IWMM_DIR, or install topipa/iwmm"))

  cs <- .lb_doc_cmdstan_path(cmdstan)
  if (is.na(cs) || !nzchar(cs) || !dir.exists(cs))
    add(.lb_doc_row("CmdStan", "fail",
                    if (is.na(cs) || !nzchar(cs)) "no CmdStan path set"
                    else sprintf("%s does not exist", cs),
                    "cmdstanr::install_cmdstan(), or set CMDSTAN to the CmdStan directory"))
  else {
    v <- .lb_doc_cmdstan_version(cs)
    add(if (is.na(v))
          .lb_doc_row("CmdStan", "fail", sprintf("%s has no CmdStan makefile", cs),
                      "point CMDSTAN at the top directory of a CmdStan installation")
        else .lb_doc_row("CmdStan", "ok", sprintf("%s (%s)", v, cs)))
  }

  slurm <- nzchar(Sys.which(c("sbatch", "squeue")))
  add(if (all(slurm))
        .lb_doc_row("SLURM", "ok", "sbatch and squeue found (site = \"cluster\" possible)")
      else .lb_doc_row("SLURM", "warn",
                       sprintf("not found: %s", paste(c("sbatch", "squeue")[!slurm],
                                                      collapse = ", ")),
                       "only site = \"local\" runs here"))

  root_abs <- normalizePath(root, mustWork = FALSE)
  prot <- vapply(cfg$protected_roots, function(p)
    startsWith(paste0(root_abs, "/"), paste0(normalizePath(p, mustWork = FALSE), "/")),
    logical(1))
  if (any(prot))
    add(.lb_doc_row("results root", "fail", sprintf("%s is inside a protected root", root),
                    "choose another root, or change LOOBENCH_PROTECTED_ROOTS"))
  else if (dir.exists(root)) {
    probe <- tempfile(".lb_doctor_", tmpdir = root)
    okw <- isTRUE(tryCatch(file.create(probe), error = function(e) FALSE,
                           warning = function(w) FALSE))
    if (okw) unlink(probe)
    add(if (okw) .lb_doc_row("results root", "ok", sprintf("%s (writable)", root_abs))
        else .lb_doc_row("results root", "fail", sprintf("%s is not writable", root_abs),
                         "choose a writable directory for root"))
  } else {
    parent <- dirname(root_abs)
    add(if (dir.exists(parent) && file.access(parent, 2L) == 0L)
          .lb_doc_row("results root", "ok", sprintf("%s (made at the first sweep)", root_abs))
        else .lb_doc_row("results root", "fail",
                         sprintf("%s does not exist and %s is not writable", root_abs, parent),
                         "create the directory, or choose another root"))
  }

  if (nzchar(cfg$site_file)) {
    s <- tryCatch(read_site(cfg$site_file), error = function(e) e)
    add(if (inherits(s, "error"))
          .lb_doc_row("site", "fail", sprintf("LOOBENCH_SITE_FILE: %s", conditionMessage(s)),
                      "correct the site file, or unset LOOBENCH_SITE_FILE")
        else if (nzchar(cfg$site_env))
          .lb_doc_row("site", "fail", "LOOBENCH_SITE and LOOBENCH_SITE_FILE are both set",
                      "unset one of them")
        else .lb_doc_row("site", "ok", sprintf("%s (LOOBENCH_SITE_FILE %s)", s$name,
                                               attr(s, "file"))))
  } else
    add(.lb_doc_row("site", "ok", sprintf("%s (LOOBENCH_SITE; site = changes it per call)",
                                          cfg$site)))
  checks <- do.call(rbind, rows)
  structure(list(checks = checks, ok = !any(checks$status == "fail")),
            class = "lb_doctor")
}

#' @export
print.lb_doctor <- function(x, ...) {
  cat(sprintf("lb_doctor: %s\n", if (isTRUE(x$ok)) "OK" else "FAIL"))
  for (i in seq_len(nrow(x$checks))) {
    r <- x$checks[i, ]
    cat(sprintf("  %-4s %-18s %s\n", toupper(r$status), r$item, r$value))
    if (nzchar(r$fix)) cat(sprintf("       fix: %s\n", r$fix))
  }
  invisible(x)
}
