## test-audit.R --- `R/audit.R`: load, compose, aggregate, score,
## verdict, table, drift (`AUDIT.md` §1 to §5).
##
## Everything here runs on synthetic per-rep frames. No fit, no CmdStan,
## no fixture. The toy sweep tree and its builders are in
## `helper-audit.R`, because `test-audit-report.R` scores the same tree:
## `audit_toy_root()`, `audit_toy_frame()`, `audit_write_rep()`,
## `audit_sidecar()`, `audit_ref_rep()`, `audit_method_rep()` and the
## `AUDIT_*` constants. Read that file first.

# ── 0. tag-aware arm discovery ────────────────────────────────────────

test_that(".lb_sweep_dirs finds every tag arm of one cell at one S", {
  root <- audit_toy_root_tagged()
  spec <- resolve_model("roaches_p")
  d <- .lb_sweep_dirs(root, spec, 400L)
  expect_setequal(basename(d), c("S400_fast", "S400_slow"))
  expect_equal(basename(.lb_sweep_dirs(root, spec, 1600L)), "S1600_ref")
  expect_length(.lb_sweep_dirs(root, spec, 99L), 0L)
  ## The untagged directory also works and comes first.
  root2 <- audit_toy_root()
  expect_equal(basename(.lb_sweep_dirs(root2, resolve_model("sleep"), 400L)),
               "S400")
})

test_that("audit_table scores a tagged tree and finds each method's arm", {
  root <- audit_toy_root_tagged()
  tbl <- audit_table(root, cells = c("sleep", "roaches_p"),
                     S = 400L, ref_S = 1600L)
  expect_true(is.data.frame(tbl))
  expect_true(nrow(tbl) > 0L)
  expect_setequal(unique(tbl$cell), c("sleep", "roaches_p"))
  ## `psis` is in the `fast` arm and `mixis` in the `slow` arm of
  ## `roaches_p`; both must be scored.
  r <- tbl[tbl$cell == "roaches_p", ]
  expect_true(all(c("psis", "mixis") %in% r$method))
  ## The reference arm is the `ref` tag at S = 1600, so no fallback.
  expect_true(all(r$ref_S == 1600L))
  expect_true(all(grepl("@S1600$", r$ref)))
  ## The numbers must equal the untagged tree's numbers: same content,
  ## different directory layout.
  flat <- audit_table(audit_toy_root(), cells = c("sleep", "roaches_p"),
                      S = 400L, ref_S = 1600L)
  key <- function(x) paste(x$cell, x$method)
  common <- intersect(key(flat), key(r))
  expect_true(length(common) >= 2L)
  a <- flat[match(common, key(flat)), c("tot_bias", "tot_sd", "tot_mcse")]
  b <- r[match(common, key(r)), c("tot_bias", "tot_sd", "tot_mcse")]
  expect_equal(a, b, tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("the arm preference is the cost order, with ij LAST", {
  ## `AUDIT.md` §1.4: the `ij` sweep exists for its sidecar MCSE, not
  ## for a second elpd, so it must never have priority over an ordinary
  ## arm.
  spec <- resolve_model("sleep")
  mk <- function(tag) audit_method_rep("sleep", 1L)
  arms <- list(ij = mk("ij"), fast = mk("fast"), slow = mk("slow"),
               weird = mk("weird"))
  got <- .lb_arms_for_method(arms, "psis", spec)
  expect_equal(names(got), c("slow", "fast", "weird", "ij"))
  expect_equal(utils::tail(names(got), 1L), "ij")
  ## A method that no arm carries gives an empty list, not an error.
  expect_length(.lb_arms_for_method(arms, "mlbridge_marg", spec), 0L)
})

test_that("an ordinary arm scores the row and the ij sidecar gives its MCSE", {
  root <- audit_toy_root_tagged()
  spec <- resolve_model("sleep")
  ## The `ij` arm carries the same reps plus a `cvbridge` sidecar. The
  ## row must be scored in `fast` (ij is last) and `cvbridge`'s MCSE must
  ## come from that sidecar, not from the per-fold RSS.
  d_ij <- NULL
  invisible(lapply(1:3, function(r) {
    d_ij <<- audit_write_rep(root, "sleep", 400L, audit_method_rep("sleep", r),
                             "ij")
    safe_saveRDS(audit_sidecar("sleep", r, 400L, 0.123),
                 ij_sidecar_path(d_ij, spec, r))
  }))
  tbl <- audit_table(root, cells = "sleep", methods = "psis", S = 400L,
                     ref_S = 1600L)
  ## `ij` is last, so an ordinary arm scores the row.
  expect_equal(unique(tbl$arm), "fast")
  ps <- tbl[tbl$method == "psis", ]
  expect_true(ps$mcse_source %in% c("ij", "rss"))

  ## `cvbridge` is this cell's reference family, so `audit_table()` never
  ## scores it (the self-audit rule). The cross-arm data flow is therefore
  ## tested in the function that implements it. The IJ sweep's sidecars,
  ## passed to `aggregate_per_rep()` for a frame from another arm, are the
  ## MCSE of every rep and the source says `sidecar`.
  side <- lapply(1:3, function(r) readRDS(ij_sidecar_path(d_ij, spec, r)))
  names(side) <- as.character(1:3)
  fast <- compose_hybrids(load_sweep(resume_dir_for(spec, 400L, tag = "fast",
                                                    root = root)), spec)
  agg <- aggregate_per_rep(fast, "cvbridge", ij = side)
  expect_equal(nrow(agg), 3L)
  expect_true(all(agg$mcse_source == "sidecar"))
  expect_equal(unique(agg$mcse_total), 0.123, tolerance = 1e-12)
  ## Without the sidecars the same frame falls back to the per-fold RSS.
  agg0 <- aggregate_per_rep(fast, "cvbridge", ij = list())
  expect_true(all(agg0$mcse_source == "rss"))

  ## The untagged tree records the empty tag and the same bias.
  flat <- audit_table(audit_toy_root(), cells = "sleep", methods = "psis",
                      S = 400L, ref_S = 1600L)
  expect_equal(flat$arm, "")
  expect_equal(flat$tot_bias, ps$tot_bias, tolerance = 1e-12)
})

test_that("an arm with only IJ sidecars is skipped without a message", {
  root <- audit_toy_root_tagged()
  spec <- resolve_model("sleep")
  d <- resume_dir_for(spec, 400L, tag = "ij", root = root)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  safe_saveRDS(audit_sidecar("sleep", 1L, 400L, 0.5),
               ij_sidecar_path(d, spec, 1L))
  out <- utils::capture.output(
    tbl <- audit_table(root, cells = "sleep", methods = "psis", S = 400L,
                       ref_S = 1600L))
  expect_equal(nrow(tbl), 1L)
  expect_equal(tbl$arm, "fast")
  expect_false(any(grepl("unreadable", out)))
})

test_that("an arm is found when its rep numbers are not three digits", {
  ## `load_sweep()` reads `<cell>_rep<N>.rds` with any number of digits,
  ## so the arm test accepts the same names.
  root <- new_tempdir()
  spec <- resolve_model("sleep")
  dir <- resume_dir_for(spec, 400L, root = root)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  invisible(lapply(1000:1002, function(r) {
    df <- audit_method_rep("sleep", 1L)
    df$rep_id <- r
    safe_saveRDS(df, per_rep_path(dir, spec, r))
  }))
  expect_true(.lb_au_arm_has_reps(dir, "sleep"))
  expect_false(.lb_au_arm_has_reps(dir, "roaches_p"))
  arms <- .lb_load_arms(root, spec, 400L)
  expect_named(arms, "")
  expect_identical(sort(unique(arms[[1L]]$rep_id)), 1000:1002)
  ## A directory with a sidecar only, and a directory with no file.
  side <- file.path(root, "side")
  dir.create(side, recursive = TRUE, showWarnings = FALSE)
  expect_false(.lb_au_arm_has_reps(side, "sleep"))
  safe_saveRDS(audit_sidecar("sleep", 1L, 400L, 0.5),
               ij_sidecar_path(side, spec, 1L))
  expect_false(.lb_au_arm_has_reps(side, "sleep"))
})

test_that("reference_drift reads arms whose rep numbers are not three digits", {
  root <- new_tempdir()
  invisible(lapply(1:3, function(i) {
    ref <- audit_ref_rep("sleep", i)
    met <- audit_method_rep("sleep", i)
    ref$rep_id <- 999L + i
    met$rep_id <- 999L + i
    audit_write_rep(root, "sleep", 1600L, ref)
    audit_write_rep(root, "sleep", 400L, met)
  }))
  d <- reference_drift(root, cells = "sleep", S_low = 400L, S_high = 1600L)
  expect_equal(nrow(d), 1L)
  expect_identical(d$n_S4000, 3L)
  expect_identical(d$n_S16000, 3L)
  expect_equal(d$ratio, 2)
})

test_that("a degenerate MixIS rep is flagged and leaves the bias, not -1e82", {
  ## A degenerate mixture rep (a `mcycle_gp-accel_gp` shape): both
  ## k NA on every fold, elpd 0 on all folds but one, -1.9e84 on that
  ## one. It must not enter the cell-total bias, and its folds must count
  ## as flagged.
  reps <- lapply(1:3, function(r) audit_method_rep("sleep", r))
  bad <- reps[[3L]]
  bad$elpd_mixis <- 0
  bad$elpd_mixis[nrow(bad)] <- -1.9e84
  bad$k_mixis <- NA_real_
  bad$k_mixis_common <- NA_real_
  df <- do.call(rbind, c(reps[1:2], list(bad)))
  agg <- aggregate_per_rep(df, "mixis", ij = list())
  expect_true(is.na(agg$total[agg$rep_id == 3L]))
  expect_true(all(is.finite(agg$total[agg$rep_id != 3L])))
  expect_equal(agg$pct_flagged[agg$rep_id == 3L], 100)
  fr <- .lb_flag_rate(df, "mixis", hostile = FALSE)
  expect_equal(fr$pct, 100 / 3, tolerance = 1e-12)
  expect_true(grepl("both NA", fr$rule))
  ## A frame without the k columns is not masked (absent is not NA).
  plain <- df[df$rep_id != 3L, setdiff(names(df), c("k_mixis", "k_mixis_common"))]
  expect_true(all(is.finite(aggregate_per_rep(plain, "mixis", ij = list())$total)))
})

test_that("reference_drift skips an arm that does not carry the reference", {
  ## A drift that takes the first S=4000 arm alphabetically (`bal`)
  ## finds no `cvbridge`; then every cell fails and the table is empty.
  ## Here `bal` has no bridge columns and `ij` has them: the
  ## drift must skip `bal` and use `ij`.
  root <- new_tempdir()
  spec <- resolve_model("sleep")
  bridge <- unlist(lapply(c("cvbridge", "cvbridge_mmall"), method_columns))
  invisible(lapply(1:3, function(r) {
    audit_write_rep(root, "sleep", 1600L, audit_ref_rep("sleep", r), "ref")
    m <- audit_method_rep("sleep", r)
    audit_write_rep(root, "sleep", 400L, m[, setdiff(names(m), bridge)], "bal")
    audit_write_rep(root, "sleep", 400L, m, "ij")
  }))
  d <- reference_drift(root, cells = "sleep", S_low = 400L, S_high = 1600L)
  expect_equal(nrow(d), 1L)
  expect_equal(basename(d$dir_S4000), "S400_ij")
  expect_true(is.finite(d$sd_S4000))
})

test_that("reference_drift reads the ref tag of both S arms", {
  root <- audit_toy_root_tagged()
  d <- reference_drift(root, cells = "sleep", S_low = 400L, S_high = 1600L)
  expect_equal(nrow(d), 1L)
  ## The columns keep the canonical names of the deliverable arms
  ## (`sd_S4000` / `sd_S16000`), whatever `S_low` and `S_high` are.
  expect_true(is.finite(d$sd_S4000))
  expect_true(is.finite(d$sd_S16000))
  ## The `ref` tag has priority when it exists. `sleep` has no `S400_ref` arm in
  ## this fixture, so the low arm falls back to the only arm it has and
  ## the fallback is visible in the recorded directory.
  expect_equal(basename(d$dir_S4000), "S400_fast")
  expect_equal(basename(d$dir_S16000), "S1600_ref")
})

# ── 1. load_sweep ──────────────────────────────────────────────────────

test_that("load_sweep reads every per-rep file and attaches the sidecars", {
  root <- audit_toy_root()
  dir <- resume_dir_for(resolve_model("sleep"), 400L, root = root)
  df <- load_sweep(dir)

  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 12L)                       # 3 reps x 4 folds
  expect_identical(names(df), AUDIT_TOY_COLS)
  expect_identical(df$rep_id, rep(1:3, each = 4L))
  expect_identical(df$fold, rep(1:4, times = 3L))
  expect_identical(attr(df, "cell"), "sleep")
  expect_identical(attr(df, "S"), 400L)
  expect_identical(attr(df, "n_files"), 3L)
  ## The round trip: rep 2's stored values come back unchanged.
  expect_equal(df$elpd_psis[df$rep_id == 2L],
               AUDIT_BASE + AUDIT_PSIS_ERR[[2L]] / 4)

  ## The sidecar is an attribute keyed by rep id, not a recycled column
  ## (a recycled column inflates the rep MCSE by sqrt(n_folds)).
  ij <- attr(df, "ij")
  expect_named(ij, "1")
  expect_equal(ij[["1"]]$terms$cvbridge$ij_total_mcse, 0.77)
  expect_false("ij_total_mcse" %in% names(df))
})

test_that("load_sweep refuses a duplicated rep", {
  root <- audit_toy_root()
  spec <- resolve_model("sleep")
  dir <- resume_dir_for(spec, 400L, root = root)
  ## A fourth file whose rows claim rep 2: rep 2 would enter every mean
  ## and every cross-rep SD twice.
  safe_saveRDS(audit_method_rep("sleep", 2L), per_rep_path(dir, spec, 4L))
  expect_error(load_sweep(dir), "duplicated rep id")
  expect_error(load_sweep(dir), "2")
})

test_that("load_sweep names the read error of a per-rep file and of a sidecar", {
  root <- audit_toy_root()
  spec <- resolve_model("sleep")
  dir <- resume_dir_for(spec, 400L, root = root)
  ## A per-rep file that is not an RDS file: the error keeps the reason.
  writeLines("not an rds file", per_rep_path(dir, spec, 9L))
  expect_error(load_sweep(dir), "cannot be read")
  file.remove(per_rep_path(dir, spec, 9L))
  ## A sidecar that is not an RDS file: one log line with the file name
  ## and the reason, and the frame still loads.
  writeLines("not an rds file", ij_sidecar_path(dir, spec, 2L))
  out <- utils::capture.output(df <- load_sweep(dir))
  expect_true(nrow(df) > 0L)
  expect_true(any(grepl(basename(ij_sidecar_path(dir, spec, 2L)), out,
                        fixed = TRUE)))
  expect_length(attr(df, "ij"), 1L)
})

test_that("load_sweep marks per-rep files with the log-normal fold MCSE form", {
  root <- audit_toy_root()
  spec <- resolve_model("sleep")
  dir <- resume_dir_for(spec, 400L, root = root)
  ## The toy frames have every variant column: no marker line.
  out <- utils::capture.output(df <- load_sweep(dir))
  expect_false(any(grepl("log-normal fold MCSE form", out, fixed = TRUE)))
  expect_length(attr(df, "mcse_lognormal_cols"), 0L)
  ## Files without the variant columns: one line for the directory,
  ## which names the columns.
  drop <- c("mcse_psis_loopkg", "mcse_cvbridge_lognormal",
            "mcse_cvbridge_mmall_lognormal")
  for (r in 1:3) {
    d <- readRDS(per_rep_path(dir, spec, r))
    safe_saveRDS(d[, setdiff(names(d), drop), drop = FALSE],
                 per_rep_path(dir, spec, r))
  }
  out <- utils::capture.output(df <- load_sweep(dir))
  hit <- grep("log-normal fold MCSE form", out, fixed = TRUE, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, "mcse_psis", fixed = TRUE)
  expect_match(hit, "mcse_cvbridge_mmall", fixed = TRUE)
  expect_setequal(attr(df, "mcse_lognormal_cols"),
                  c("mcse_psis", "mcse_cvbridge", "mcse_cvbridge_mmall"))
  ## A frame without the base column (mixis only) gives no line.
  expect_length(.lb_mcse_form_marker(c("elpd_mixis", "mcse_mixis"), dir), 0L)
})

test_that("reference_drift names the reason of an arm it cannot use", {
  root <- new_tempdir()
  spec <- resolve_model("sleep")
  ## The arm carries per-rep files and no reference column, so
  ## `reference_per_fold()` fails and the skip states the reason.
  bridge <- unlist(lapply(c("cvbridge", "cvbridge_mmall"), method_columns))
  invisible(lapply(1:3, function(r) {
    m <- audit_method_rep("sleep", r)
    audit_write_rep(root, "sleep", 400L, m[, setdiff(names(m), bridge)])
  }))
  out <- utils::capture.output(
    d <- reference_drift(root, cells = "sleep", S_low = 400L, S_high = 1600L))
  expect_null(d)
  expect_true(any(grepl("S400", out, fixed = TRUE)))
  expect_true(any(grepl("elpd_cvbridge", out, fixed = TRUE)))
})

test_that("load_sweep refuses an empty directory and a column mismatch", {
  root <- audit_toy_root()
  spec <- resolve_model("sleep")
  expect_error(load_sweep(file.path(root, "nowhere")), "not a directory")

  dir <- resume_dir_for(spec, 400L, root = root)
  d <- audit_toy_frame("sleep", 5L, 400L, elpd_psis = -11, mcse_psis = 0.1,
                       k_psis = 0.2)
  d$elpd_psis <- NULL
  safe_saveRDS(d, per_rep_path(dir, spec, 5L))
  expect_error(load_sweep(dir), "different column set")
})

# ── 2. compose_hybrids ─────────────────────────────────────────────────

test_that("compose_hybrids applies the exact cvbridge_mm gate", {
  ## One fold per suspect condition, one clean fold.
  df <- data.frame(
    fold = 1:4,
    elpd_cvbridge = c(NA_real_, -2, -3, -4),
    mcse_cvbridge = c(0.1, 0.35, 0.1, 0.1),
    gap_cvbridge = c(1, 1, 60, 1),
    elpd_cvbridge_mmall = c(-91, -92, -93, -94),
    stringsAsFactors = FALSE)

  out <- compose_hybrids(df)
  expect_true(all(c("elpd_cvbridge_mm", "mm_cvbridge_mm_applied") %in% names(out)))
  ## fold 1 non-finite, fold 2 mcse >= 0.3, fold 3 gap > 50 -> rescue.
  ## fold 4 clean -> the plain bridge is kept.
  expect_equal(out$elpd_cvbridge_mm, c(-91, -92, -93, -4))
  expect_identical(out$mm_cvbridge_mm_applied, c(TRUE, TRUE, TRUE, FALSE))
})

test_that("compose_hybrids prefers the worker flag and treats NA as suspect", {
  df <- data.frame(
    elpd_cvbridge = c(NA_real_, -2, -3, -4),
    mcse_cvbridge = c(0.1, 0.35, 0.1, 0.1),
    gap_cvbridge = c(1, 1, 60, 1),
    elpd_cvbridge_mmall = c(-91, -92, -93, -94),
    mm_cvbridge_mmall_applied = c(FALSE, FALSE, FALSE, FALSE),
    stringsAsFactors = FALSE)
  ## The stored flag has priority over the re-derivation, except that a
  ## non-finite plain value always takes the rescue.
  expect_equal(compose_hybrids(df)$elpd_cvbridge_mm, c(-91, -2, -3, -4))

  df$mm_cvbridge_mmall_applied <- c(FALSE, NA, FALSE, FALSE)
  expect_equal(compose_hybrids(df)$elpd_cvbridge_mm, c(-91, -92, -3, -4))
})

test_that("compose_hybrids leaves psis_mm and brute_mm to their estimators", {
  df <- data.frame(
    elpd_psis = c(-1, -2), elpd_psis_mm = c(-11, -12), k_psis = c(0.2, 0.9),
    elpd_brute = c(-3, -4), elpd_brute_mmraw = c(-13, -14),
    k_brute = c(0.9, 0.2),
    bias_jensen_truncgpd_brute = c(0.1, 2),
    stringsAsFactors = FALSE)
  out <- compose_hybrids(df)
  ## `psis_mm` and `brute_mm` are estimators; no composite column appears.
  expect_false("elpd_hyb_psis_mm" %in% names(out))
  expect_false("elpd_brute_mm" %in% names(out))
  ## A frame without the stored flag: the moment-matching trigger
  ## alone. k_brute > 1 is FALSE
  ## on both folds, |bias| > 1 on fold 2 only.
  expect_identical(.lb_brute_mm_applied(df)$applied, c(FALSE, TRUE))
})

test_that("compose_hybrids skips a composite whose parts are absent", {
  df <- data.frame(elpd_psis = c(-1, -2), k_psis = c(0.2, 0.9))
  out <- compose_hybrids(df)
  expect_false("elpd_hyb_psis_mm" %in% names(out))
  expect_false("elpd_cvbridge_mm" %in% names(out))
})

test_that("compose_hybrids keeps the sidecar attribute", {
  root <- audit_toy_root()
  df <- load_sweep(resume_dir_for(resolve_model("sleep"), 400L, root = root))
  out <- compose_hybrids(df, "sleep")
  expect_named(attr(out, "ij"), "1")
  expect_true("elpd_cvbridge_mm" %in% names(out))
})

# ── 3. aggregate_per_rep ───────────────────────────────────────────────

test_that("aggregate_per_rep takes the per-rep scalar MCSE once", {
  root <- audit_toy_root()
  df <- load_sweep(resume_dir_for(resolve_model("sleep"), 400L, root = root))
  agg <- aggregate_per_rep(df, "psis")

  expect_equal(agg$rep_id, 1:3)
  expect_equal(agg$total, -50 + AUDIT_PSIS_ERR)
  expect_identical(agg$n_folds, rep(4L, 3L))
  ## `mcse_psis_ij` is a per-rep cell total: taken once, not summed in
  ## quadrature (that would give 0.45 * sqrt(4) = 0.9).
  expect_equal(agg$mcse_total, rep(0.45, 3L))
  expect_identical(agg$mcse_source, rep("ij", 3L))
  expect_equal(agg$pct_flagged, rep(0, 3L))
})

test_that("aggregate_per_rep falls back to the per-fold RSS", {
  root <- audit_toy_root()
  df <- load_sweep(resume_dir_for(resolve_model("sleep"), 400L, root = root))
  ## The column is present but all-NA in every rep: the documented
  ## fallback to `rss` (`AUDIT.md` §2.4).
  df$mcse_psis_ij <- NA_real_
  agg <- aggregate_per_rep(df, "psis")
  expect_equal(agg$mcse_total, rep(sqrt(4 * 0.1^2), 3L))
  expect_identical(agg$mcse_source, rep("rss", 3L))

  ## `cvbridge` has no cell-total column, and rep 2 has no
  ## sidecar, so it is the RSS of the four per-fold values.
  agg_b <- aggregate_per_rep(df, "cvbridge", ij = NULL)
  expect_equal(agg_b$mcse_total, rep(sqrt(4 * 0.2^2), 3L))
  expect_identical(agg_b$mcse_source, rep("rss", 3L))
})

test_that("aggregate_per_rep reports a cell-total column with two values", {
  ## The column holds one scalar per rep, repeated on every fold row.
  ## Differing values are not a cell total, and the audit takes the
  ## first finite one; one log line names the cell and the method.
  d <- data.frame(cell = "sleep", rep_id = 1L, fold = 1:4,
                  elpd_mixis = -1, mcse_mixis = 0.1, k_mixis = 0.1,
                  k_mixis_common = 0.1,
                  mcse_mixis_total = c(1.5, 1.5, 2.5, 1.5),
                  stringsAsFactors = FALSE)
  out <- utils::capture.output(agg <- aggregate_per_rep(d, "mixis"))
  expect_equal(agg$mcse_total, 1.5)
  expect_identical(agg$mcse_source, "total")
  said <- grep("more than one value inside a rep", out, value = TRUE)
  expect_length(said, 1L)
  expect_match(said, "sleep / mixis", fixed = TRUE)
  expect_match(said, "first rep 1", fixed = TRUE)
  ## One value per rep, and a difference below the tolerance: no line.
  for (v in list(rep(1.5, 4L), 1.5 * c(1, 1, 1 + 1e-15, 1))) {
    d2 <- d
    d2$mcse_mixis_total <- v
    expect_length(grep("more than one value",
                       utils::capture.output(aggregate_per_rep(d2, "mixis"))),
                  0L)
  }
})

test_that("an NA fold MCSE is counted, and an MCSE patch file fills it", {
  root <- audit_toy_root()
  dir <- resume_dir_for(resolve_model("sleep"), 400L, root = root)
  ## Rep 2, fold 3: a finite elpd with an NA MCSE, as an underflow gave.
  f2 <- per_rep_path(dir, resolve_model("sleep"), 2L)
  d2 <- readRDS(f2)
  d2$mcse_psis[d2$fold == 3L] <- NA_real_
  saveRDS(d2, f2)
  df <- load_sweep(dir)
  expect_identical(attr(df, "mcse_patched"), 0L)
  agg <- aggregate_per_rep(df[, setdiff(names(df), "mcse_psis_ij")], "psis")
  expect_identical(agg$n_mcse_dropped, c(0L, 1L, 0L))
  ## The patch file replaces only the NA value.
  saveRDS(data.frame(rep_id = c(2L, 1L), fold = c(3L, 1L),
                     column = "mcse_psis", value = c(0.25, 9),
                     stringsAsFactors = FALSE),
          file.path(dir, "_mcse_patch.rds"))
  dp <- load_sweep(dir)
  expect_identical(attr(dp, "mcse_patched"), 1L)
  expect_equal(dp$mcse_psis[dp$rep_id == 2L & dp$fold == 3L], 0.25)
  ## A finite stored value stays (rep 1, fold 1).
  expect_equal(dp$mcse_psis[dp$rep_id == 1L & dp$fold == 1L],
               df$mcse_psis[df$rep_id == 1L & df$fold == 1L])
  aggp <- aggregate_per_rep(dp[, setdiff(names(dp), "mcse_psis_ij")], "psis")
  expect_identical(aggp$n_mcse_dropped, c(0L, 0L, 0L))
  ## A patch of a column that is not an mcse_ column is refused.
  saveRDS(data.frame(rep_id = 2L, fold = 3L, column = "elpd_psis", value = 0,
                     stringsAsFactors = FALSE),
          file.path(dir, "_mcse_patch.rds"))
  expect_error(load_sweep(dir), "not mcse_ columns")
})

test_that("a post-MM patch can set the psis_mm Jensen columns to NA, no other column", {
  dir <- withr::local_tempdir()
  df <- data.frame(rep_id = 1L, fold = 1:2,
                   mcse_psis_mm = c(0.5, 0.6),
                   bias_jensen_truncgpd_psis = c(0.01, 0.02),
                   bias_jensen_truncgpd_psis_mm = c(0.12, 0.2),
                   bias_jensen_truncgpd_psis_mm_wlik = c(0.13, 0.21),
                   bias_jensen_truncgpd_psis_mm_int_qu = c(0.3, 0.4),
                   bias_jensen_truncgpd_psis_mm_int_qu_wlik = c(0.31, 0.41))
  pf <- file.path(dir, "_postmm_patch.rds")
  patch <- data.frame(rep_id = 1L, fold = c(1L, 2L),
                      column = c("bias_jensen_truncgpd_psis_mm",
                                 "bias_jensen_truncgpd_psis_mm_int_qu"),
                      old = c(0.12, 0.4), value = NA_real_,
                      stringsAsFactors = FALSE)
  saveRDS(patch, pf)
  expect_output(dp <- .lb_apply_postmm_patch(df, dir), "2 finite post-MM Jensen")
  expect_identical(attr(dp, "postmm_patched"), 2L)
  expect_true(is.na(dp$bias_jensen_truncgpd_psis_mm[1L]))
  expect_true(is.na(dp$bias_jensen_truncgpd_psis_mm_int_qu[2L]))
  expect_identical(dp$bias_jensen_truncgpd_psis_mm[2L], 0.2)
  ## Every other column, and Inf or NaN in the Jensen column, still stop
  ## the load.
  for (cl in c("mcse_psis_mm", "bias_jensen_truncgpd_psis",
               "bias_jensen_truncgpd_psis_mm_wlik",
               "bias_jensen_truncgpd_psis_mm_int_qu_wlik")) {
    bad <- patch[1L, ]
    bad$column <- cl
    bad$old <- df[[cl]][1L]
    saveRDS(bad, pf)
    expect_error(.lb_apply_postmm_patch(df, dir), "not finite", info = cl)
  }
  for (v in c(Inf, NaN)) {
    bad <- patch[1L, ]
    bad$value <- v
    saveRDS(bad, pf)
    expect_error(.lb_apply_postmm_patch(df, dir), "not finite", info = format(v))
  }
})

test_that("a post-MM patch file replaces stored values that match `old`", {
  root <- audit_toy_root()
  dir <- resume_dir_for(resolve_model("sleep"), 400L, root = root)
  df <- load_sweep(dir)
  expect_identical(attr(df, "postmm_patched"), 0L)
  old <- function(r, k) df$mcse_psis[df$rep_id == r & df$fold == k]
  patch <- data.frame(rep_id = c(1L, 2L), fold = c(1L, 3L),
                      column = "mcse_psis", old = c(old(1L, 1L), old(2L, 3L)),
                      value = c(0.11, 0.22), stringsAsFactors = FALSE)
  pf <- file.path(dir, "_postmm_patch.rds")
  saveRDS(patch, pf)
  dp <- load_sweep(dir)
  expect_identical(attr(dp, "postmm_patched"), 2L)
  expect_equal(dp$mcse_psis[dp$rep_id == 1L & dp$fold == 1L], 0.11)
  expect_equal(dp$mcse_psis[dp$rep_id == 2L & dp$fold == 3L], 0.22)
  ## Every other value stays.
  keep <- !(paste(dp$rep_id, dp$fold) %in% c("1 1", "2 3"))
  expect_identical(dp$mcse_psis[keep], df$mcse_psis[keep])
  expect_identical(dp$elpd_psis, df$elpd_psis)
  ## The MCSE patch file runs after it: a value that the post-MM patch
  ## set is finite, so the MCSE patch does not change it.
  saveRDS(data.frame(rep_id = 1L, fold = 1L, column = "mcse_psis", value = 9,
                     stringsAsFactors = FALSE),
          file.path(dir, "_mcse_patch.rds"))
  dq <- load_sweep(dir)
  expect_equal(dq$mcse_psis[dq$rep_id == 1L & dq$fold == 1L], 0.11)
  unlink(file.path(dir, "_mcse_patch.rds"))
  ## One per-rep file at a time: only the rows of its rep apply.
  r1 <- readRDS(per_rep_path(dir, resolve_model("sleep"), 1L))
  expect_error(.lb_apply_postmm_patch(r1, dir), "not in the sweep")
  p1 <- .lb_apply_postmm_patch(r1, dir, reps_in_frame = TRUE)
  expect_identical(attr(p1, "postmm_patched"), 1L)
  expect_equal(p1$mcse_psis[p1$fold == 1L], 0.11)
  ## A stored value other than `old` stops the load.
  bad <- patch
  bad$old[1L] <- bad$old[1L] + 1e-6
  saveRDS(bad, pf)
  expect_error(load_sweep(dir), "expects the stored value")
  ## A (rep, fold) that is not in the sweep stops the load.
  bad <- patch
  bad$fold[1L] <- 999L
  saveRDS(bad, pf)
  expect_error(load_sweep(dir), "not in the sweep")
  ## Only post-MM MCSE, bias and relESS columns can be patched.
  bad <- patch
  bad$column <- "elpd_psis"
  saveRDS(bad, pf)
  expect_error(load_sweep(dir), "not post-MM MCSE")
  bad$column <- "mcse_no_such_method"
  saveRDS(bad, pf)
  expect_error(load_sweep(dir), "not post-MM MCSE")
  saveRDS(patch[, c("rep_id", "fold", "column", "value")], pf)
  expect_error(load_sweep(dir), "must be a data.frame")
  ## A duplicated (rep, fold, column) row stops the load.
  saveRDS(rbind(patch, patch[1L, ]), pf)
  expect_error(load_sweep(dir), "duplicated")
  ## A finite stored value cannot become a value that is not finite.
  bad <- patch
  bad$value[1L] <- NA_real_
  saveRDS(bad, pf)
  expect_error(load_sweep(dir), "not finite")
  ## An NA stored value matches an NA `old`.
  f2 <- per_rep_path(dir, resolve_model("sleep"), 2L)
  d2 <- readRDS(f2)
  d2$mcse_psis[d2$fold == 3L] <- NA_real_
  saveRDS(d2, f2)
  na_patch <- patch[2L, ]
  na_patch$old <- NA_real_
  saveRDS(na_patch, pf)
  dn <- load_sweep(dir)
  expect_identical(attr(dn, "postmm_patched"), 1L)
  expect_equal(dn$mcse_psis[dn$rep_id == 2L & dn$fold == 3L], 0.22)
  ## In the audit, a patch that does not fit its arm stops the table.
  bad <- na_patch
  bad$old <- 1
  saveRDS(bad, pf)
  expect_error(suppressWarnings(utils::capture.output(
    audit_table(root, cells = "sleep", S = 400L))), "expects the stored value")
  unlink(pf)
})

test_that("the predicted-bias sum counts the folds it leaves out", {
  df <- data.frame(rep_id = rep(1:3, each = 4L), fold = rep(1:4, 3L),
                   elpd_psis = -1, mcse_psis = 0.1, k_psis = 0.2,
                   bias_jensen_truncgpd_psis = c(0.01, 0.02, NA, NA,
                                                 0.01, 0.02, 0.03, 0.04,
                                                 NA, NA, NA, NA),
                   stringsAsFactors = FALSE)
  agg <- aggregate_per_rep(df, "psis")
  ## Rep 1: the sum is over two of four folds. Rep 2: every fold is in
  ## the sum. Rep 3: no fold has a finite predictor, so the rep has no
  ## predicted bias and no count.
  expect_equal(agg$bias_pred, c(0.03, 0.1, NA_real_))
  expect_identical(agg$n_bias_pred_dropped, c(2L, 0L, NA_integer_))
  ## A frame without the predictor column has no count either.
  no_pred <- df[, setdiff(names(df), "bias_jensen_truncgpd_psis")]
  expect_identical(aggregate_per_rep(no_pred, "psis")$n_bias_pred_dropped,
                   rep(NA_integer_, 3L))
})

test_that("aggregate_per_rep reads the bridge cell total from the sidecar", {
  root <- audit_toy_root()
  raw <- load_sweep(resume_dir_for(resolve_model("sleep"), 400L, root = root))
  agg <- aggregate_per_rep(raw, "cvbridge")
  ## Rep 1 has a sidecar; reps 2 and 3 fall back to the RSS.
  expect_identical(agg$mcse_source, c("sidecar", "rss", "rss"))
  expect_equal(agg$mcse_total, c(0.77, sqrt(4 * 0.2^2), sqrt(4 * 0.2^2)))
})

test_that("a psis_mm sidecar record gives the psis_mm cell total", {
  df <- data.frame(rep_id = rep(1:2, each = 3L), fold = rep(1:3, 2L),
                   elpd_psis_mm = -1, mcse_psis_mm = 0.1, k_psis_mm = 0.2,
                   k_w_psis_mm = NA_real_, mm_psis_mm_applied = FALSE,
                   stringsAsFactors = FALSE)
  side <- function(r, methods, mcse) {
    terms <- lapply(methods, function(id)
      list(method = id, n_folds = 3L, n_fold_ij = 3L, n_draws = 100L,
           ij_total_mcse = mcse, complete = TRUE, note = "split by halves"))
    names(terms) <- methods
    list(cell = "sleep", rep_id = r, S = 100L, n_folds = 3L, folds = 1:3,
         n_chains_full = 4L, terms = terms)
  }
  own <- list(`1` = side(1L, "psis_mm", 0.5), `2` = side(2L, "psis_mm", 0.6))
  agg <- aggregate_per_rep(df, "psis_mm", ij = own)
  expect_identical(agg$mcse_source, c("sidecar", "sidecar"))
  expect_equal(agg$mcse_total, c(0.5, 0.6))
  ## The sidecar of the `ij` arm for rep 1 holds only a bridge record.
  ## A lookup by rep id on `c()` of the two lists finds that sidecar
  ## only; the merge keeps both records, so the record of the scoring arm
  ## is used.
  ij_arm <- list(`1` = side(1L, "cvbridge", 0.9))
  lost <- aggregate_per_rep(df, "psis_mm", ij = c(ij_arm, own))
  expect_identical(lost$mcse_source, c("rss", "sidecar"))
  merged <- .lb_merge_ij(ij_arm, own)
  expect_setequal(names(merged[["1"]]$terms), c("cvbridge", "psis_mm"))
  agg2 <- aggregate_per_rep(df, "psis_mm", ij = merged)
  expect_identical(agg2$mcse_source, c("sidecar", "sidecar"))
  expect_equal(agg2$mcse_total, c(0.5, 0.6))
  ## A method in both lists takes the record of the first list.
  both <- .lb_merge_ij(list(`1` = side(1L, "psis_mm", 0.7)), own)
  expect_equal(both[["1"]]$terms$psis_mm$ij_total_mcse, 0.7)
  expect_equal(both[["2"]]$terms$psis_mm$ij_total_mcse, 0.6)
  ## The scoring step merges the sidecars of the `ij` arm with those of
  ## the scoring arm.
  arm <- df
  for (cn in setdiff(method_columns("psis_mm"), names(arm))) arm[[cn]] <- NA
  attr(arm, "ij") <- own
  sc <- .lb_score_in_arms(resolve_model("sleep"), list(essmm = arm),
                          "psis_mm", LB_ARM_PRIORITY, ij_arm,
                          function(agg) agg)
  expect_identical(sc$arm, "essmm")
  expect_identical(sc$agg$mcse_source, c("sidecar", "sidecar"))
  expect_equal(sc$agg$mcse_total, c(0.5, 0.6))
  ## An incomplete record (NA total) gives the RSS.
  na_side <- own
  na_side[["2"]]$terms$psis_mm$ij_total_mcse <- NA_real_
  agg3 <- aggregate_per_rep(df, "psis_mm", ij = na_side)
  expect_identical(agg3$mcse_source, c("sidecar", "rss"))
  expect_equal(agg3$mcse_total[[2L]], sqrt(3 * 0.1^2))
})

test_that("a psis_mm_int_<m> sidecar record gives the cell total of that id", {
  side <- function(id, mcse)
    list(cell = "pupil_group", rep_id = 1L, S = 100L, n_folds = 2L,
         folds = 1:2, n_chains_full = 4L,
         terms = stats::setNames(list(list(
           method = id, n_folds = 2L, n_fold_ij = 2L, n_draws = 100L,
           ij_total_mcse = mcse, complete = TRUE, note = "r_eff corrected")),
           id))
  for (id in c("psis_mm_int_an", "psis_mm_int_qu", "psis_mm_int_la",
               "psis_mm_int_la_isc")) {
    df <- data.frame(rep_id = 1L, fold = 1:2, x = -1, y = 0.1, z = 0.2,
                     w = FALSE)
    names(df)[3:6] <- sprintf(c("elpd_%s", "mcse_%s", "k_%s",
                                "mm_%s_applied"), id)
    agg <- aggregate_per_rep(df, id, ij = list(`1` = side(id, 0.45)))
    expect_identical(agg$mcse_source, "sidecar", info = id)
    expect_equal(agg$mcse_total, 0.45, info = id)
    ## A record of another id does not apply; the RSS is the fallback.
    other <- if (identical(id, "psis_mm_int_an")) "psis_mm_int_qu"
             else "psis_mm_int_an"
    agg0 <- aggregate_per_rep(df, id, ij = list(`1` = side(other, 0.45)))
    expect_identical(agg0$mcse_source, "rss", info = id)
    expect_equal(agg0$mcse_total, sqrt(2 * 0.1^2), info = id)
  }
})

## The `cvbridge_mm` sidecar total and the guard on its stored
## component choice. `audit_method_rep()` sets
## `mm_cvbridge_mmall_applied = FALSE` on every fold with a finite
## plain elpd, so the audit selects the plain component everywhere.
cvbridge_mm_agg <- function(rescued, methods = c("cvbridge", "cvbridge_mm"),
                            mcse = 0.77) {
  root <- audit_toy_root()
  spec <- resolve_model("sleep")
  dir <- resume_dir_for(spec, 400L, root = root)
  safe_saveRDS(audit_sidecar("sleep", 1L, 400L, mcse, methods, rescued),
               ij_sidecar_path(dir, spec, 1L))
  df <- compose_hybrids(load_sweep(dir), "sleep")
  expect_identical(.lb_composite_applied(df[df$rep_id == 1L, ],
                                         "cvbridge_mm")$applied,
                   rep(FALSE, length(AUDIT_FOLDS)))
  aggregate_per_rep(df, "cvbridge_mm")
}

test_that("a cvbridge_mm sidecar with the same component choice is used", {
  agg <- cvbridge_mm_agg(rescued = FALSE)
  expect_identical(agg$mcse_source, c("sidecar", "rss", "rss"))
  expect_equal(agg$mcse_total[[1L]], 0.77)
})

test_that("a sidecar without a cvbridge_mm record gives the fallback", {
  agg <- cvbridge_mm_agg(rescued = NULL, methods = "cvbridge")
  expect_identical(agg$mcse_source, rep("rss", 3L))
  expect_equal(agg$mcse_total[[1L]], sqrt(4 * 0.2^2))
})

test_that("a cvbridge_mm record without a stored choice gives the fallback", {
  ## A record of a writer that stored no component choice: the total
  ## cannot be checked against this audit, so the rep takes the
  ## fallback and one line names the cell and the method.
  out <- utils::capture.output(
    agg <- cvbridge_mm_agg(rescued = NULL,
                           methods = c("cvbridge", "cvbridge_mm")))
  expect_identical(agg$mcse_source, rep("rss", 3L))
  expect_equal(agg$mcse_total[[1L]], sqrt(4 * 0.2^2))
  expect_true(any(grepl(paste0("audit WARNING: sleep / cvbridge_mm: the IJ ",
                               "sidecar stores no component choice \\(1 rep"),
                        out)))
})

test_that("a cvbridge_mm record with an NA total gives the fallback", {
  agg <- cvbridge_mm_agg(rescued = FALSE, mcse = NA_real_)
  expect_identical(agg$mcse_source, rep("rss", 3L))
  expect_equal(agg$mcse_total[[1L]], sqrt(4 * 0.2^2))
})

test_that("a cvbridge_mm record with another component choice gives the fallback", {
  ## The IJ arm took the rescue on fold 1; this arm takes the plain
  ## component on every fold, so the stored total is another estimator.
  out <- utils::capture.output(
    agg <- cvbridge_mm_agg(rescued = c(TRUE, FALSE, FALSE, FALSE)))
  expect_identical(agg$mcse_source, rep("rss", 3L))
  expect_equal(agg$mcse_total[[1L]], sqrt(4 * 0.2^2))
  ## One summary line per call, not one per rep.
  hit <- grepl(paste0("audit WARNING: sleep / cvbridge_mm: the IJ sidecar ",
                      "selects another component than this audit ",
                      "\\(1 rep\\(s\\), 1 fold\\(s\\)\\)"), out)
  expect_identical(sum(hit), 1L)
  ## A record whose choice differs on every fold reports four folds.
  out2 <- utils::capture.output(
    agg2 <- cvbridge_mm_agg(rescued = TRUE))
  expect_identical(agg2$mcse_source, rep("rss", 3L))
  expect_true(any(grepl("\\(1 rep\\(s\\), 4 fold\\(s\\)\\)", out2)))
})

test_that("aggregate_per_rep stops on a rep with the wrong fold count", {
  root <- audit_toy_root()
  spec <- resolve_model("sleep")
  dir <- resume_dir_for(spec, 400L, root = root)
  safe_saveRDS(audit_toy_frame("sleep", 4L, 400L, folds = 1:3,
                               elpd_psis = -11, mcse_psis = 0.1, k_psis = 0.2),
               per_rep_path(dir, spec, 4L))
  df <- load_sweep(dir)
  expect_error(aggregate_per_rep(df, "psis"), "rep 4 has 3 fold row")
})

test_that("aggregate_per_rep NAs the total of a rep with a non-finite fold", {
  root <- audit_toy_root()
  df <- load_sweep(resume_dir_for(resolve_model("sleep"), 400L, root = root))
  df$elpd_psis[df$rep_id == 2L & df$fold == 3L] <- NA_real_
  agg <- aggregate_per_rep(df, "psis")
  expect_true(is.na(agg$total[agg$rep_id == 2L]))
  expect_identical(agg$n_folds, c(4L, 3L, 4L))
})

test_that("aggregate_per_rep names the composite column it needs", {
  df <- data.frame(rep_id = 1L, fold = 1:2, elpd_psis = c(-1, -2))
  expect_error(aggregate_per_rep(df, "cvbridge_mm"), "compose_hybrids")
})

# ── 4. reference_per_fold and score_vs_reference ───────────────────────

test_that("the reference is the per-fold mean over reps, not the same rep", {
  root <- audit_toy_root()
  ref_df <- load_sweep(resume_dir_for(resolve_model("sleep"), 1600L,
                                      root = root))
  ref <- reference_per_fold(ref_df, "sleep")

  expect_identical(ref$method, "cvbridge_mm")
  expect_identical(ref$column, "elpd_cvbridge_mm")
  ## The per-rep offsets cancel in the per-fold mean.
  expect_equal(ref$per_fold$elpd_ref_bar, AUDIT_BASE)
  expect_equal(ref$ref_total, -50)
  expect_equal(ref$per_rep$total, -50 + 4 * AUDIT_REF_OFFSET)
  ## Compose, then sum, then take the sd.
  expect_equal(ref$ref_sd, stats::sd(-50 + 4 * AUDIT_REF_OFFSET))
  expect_identical(ref$ref_n_reps, 3L)
  expect_true(ref$complete)

  met <- load_sweep(resume_dir_for(resolve_model("sleep"), 400L, root = root))
  sc <- score_vs_reference(aggregate_per_rep(met, "psis"), ref)
  ## err_r = total_r - sum_f elpd_ref_bar[f] = AUDIT_PSIS_ERR.
  expect_identical(sc$n_reps, 3L)
  expect_equal(sc$bias, mean(AUDIT_PSIS_ERR))
  expect_equal(sc$sd, stats::sd(AUDIT_PSIS_ERR))
  expect_equal(sc$se, stats::sd(AUDIT_PSIS_ERR) / sqrt(3))
  expect_equal(sc$rmse, sqrt(mean(AUDIT_PSIS_ERR^2)))
  expect_equal(sc$mcse, 0.45)
  expect_equal(sc$mcse_sd_ratio, 0.45 / stats::sd(AUDIT_PSIS_ERR))
  expect_false(sc$mcse_high)
  expect_equal(sc$ref_sd, ref$ref_sd)

  ## Same-rep pairing would give a different sd: the reference has its
  ## own MC noise, and the seeds are independent, so pairing only adds
  ## it (`AUDIT.md` §2.1).
  paired <- (-50 + AUDIT_PSIS_ERR) - ref$per_rep$total
  expect_false(isTRUE(all.equal(stats::sd(paired), sc$sd)))
})

test_that("a plain-bridge reference cell reads its estimator, not the hybrid", {
  root <- audit_toy_root()
  ref_df <- load_sweep(resume_dir_for(resolve_model("roaches_p"), 1600L,
                                      root = root))
  ref <- reference_per_fold(ref_df, "roaches_p")
  ## The exception is data (`reference = ref_entry("cvbridge")`), so no
  ## cell name is branched on and no rescue is applied.
  expect_identical(ref$method, "cvbridge")
  expect_identical(ref$column, "elpd_cvbridge")
  expect_equal(ref$ref_total, -50)
})

test_that("score_vs_reference returns NULL below two usable reps", {
  agg <- data.frame(rep_id = 1:2, total = c(-10, NA_real_), mcse_total = 0.1,
                    mcse_source = "rss", n_folds = 2L, pct_flagged = 0,
                    bias_pred = NA_real_, stringsAsFactors = FALSE)
  expect_null(score_vs_reference(agg, list(ref_total = -10, ref_sd = 0.1)))
})

# ── 5. verdict and diag_OK ─────────────────────────────────────────────

test_that("the verdict rules have all four tiers plus the high-sd modifier", {
  s <- data.frame(bias = c(0.5, 0.5, 1.5, 3, NA_real_),
                  sd = c(0.2, 2.0, 0.2, 0.2, 0.2),
                  mcse = 0.1, pct_flagged = 0, stringsAsFactors = FALSE)
  expect_identical(verdict(s)$verdict,
                   c("OK", "high-sd", "borderline", "BAD", NA_character_))
})

test_that("diag_OK reaches every code of the rubric", {
  ## Rows, in order: correct silence; silent failure; noisy with no
  ## flag; justified variance warning; over-cautious (own mcse high, sd
  ## small); flag with a low mcse and a low bias; flag with a
  ## non-trivial bias; and an NA flag rate.
  s <- data.frame(
    bias        = c(0.5, 3.0, 0.5, 0.5, 0.5, 0.5, 1.5, 0.5),
    sd          = c(0.2, 0.2, 2.0, 2.0, 0.2, 0.2, 0.2, 0.2),
    mcse        = c(0.1, 0.1, 0.1, 0.1, 2.0, 0.1, 0.1, 0.1),
    pct_flagged = c(0,   0,   0,   10,  10,  10,  10,  NA_real_),
    stringsAsFactors = FALSE)
  expect_identical(verdict(s)$diag_OK,
                   c("YES", "NO", "high-sd-noflag", "TP", "FP", "YES", "YES",
                     "N/A"))
})

test_that("verdict names a missing input column", {
  expect_error(verdict(data.frame(bias = 1)), "missing column")
})

# ── 6. The %flag rules ─────────────────────────────────────────────────

test_that("the psis flag is k_psis > 0.7 over the finite records", {
  df <- data.frame(k_psis = c(0.2, 0.8, 0.9, NA_real_))
  f <- .lb_flag_rate(df, "psis")
  expect_equal(f$pct, 100 * 2 / 3)          # the NA record is not a denominator
  expect_identical(f$rule, "k_psis > 0.7")
  expect_false(f$hostile_override)
})

test_that("the psis_mm flag below the cell-level floor is the per-fold rate", {
  ## 20 records, 1 of them PSIS-hostile (5 %), so the cell-level
  ## override does not apply.
  df <- data.frame(k_psis = c(0.9, rep(0.2, 19L)),
                   k_psis_mm = c(0.9, rep(0.1, 19L)))
  f <- .lb_flag_rate(df, "psis_mm")
  expect_equal(f$pct, 5)
  expect_false(f$hostile_override)
  expect_identical(f$rule, "k_psis_mm > 0.7")

  ## The MM rescue succeeded on the one hostile fold, so the per-fold
  ## rate is 0 and 5 % is below the cell-level floor.
  df2 <- data.frame(k_psis = c(0.9, rep(0.2, 19L)),
                    k_psis_mm = rep(0.1, 20L))
  f2 <- .lb_flag_rate(df2, "psis_mm")
  expect_equal(f2$pct, 0)
  expect_false(f2$hostile_override)
})

test_that("a cell with >= 8 % PSIS-hostile folds overrides the psis_mm flag", {
  ## 3 of 10 records have k_psis > 0.7 -> cell_hostile_score = 30 > 8.
  df <- data.frame(k_psis = c(rep(0.9, 3L), rep(0.2, 7L)),
                   k_psis_mm = rep(0.1, 10L))
  f <- .lb_flag_rate(df, "psis_mm")
  expect_equal(f$pct, 30)                   # max(0, cell_hostile_score)
  expect_true(f$hostile_override)
  expect_match(f$rule, "cell_hostile_score")
  ## The override is cell-level, so it is off in the per-rep call.
  expect_equal(.lb_flag_rate(df, "psis_mm", hostile = FALSE)$pct, 0)
  ## Only `psis_mm` inherits it.
  expect_equal(.lb_flag_rate(df, "psis")$pct, 30)
  expect_false(.lb_flag_rate(df, "psis")$hostile_override)
})

test_that("mixis and mixis_bal flag on the max of their two k columns", {
  df <- data.frame(k_mixis = c(0.2, 0.2), k_mixis_common = c(0.2, 0.9))
  expect_equal(.lb_flag_rate(df, "mixis")$pct, 50)

  ## The balanced variant has a per-fold flag: it emits both k columns.
  db <- data.frame(k_mixis_bal = c(0.9, 0.2, 0.2, 0.2),
                   k_mixis_bal_common = c(0.1, 0.8, 0.1, 0.1))
  fb <- .lb_flag_rate(db, "mixis_bal")
  expect_equal(fb$pct, 50)
  ## "or both NA": the rule for a degenerate mixture.
  expect_identical(fb$rule,
                   "max(k_mixis_bal, k_mixis_bal_common) > 0.7, or both NA")
})

test_that("the bridge arms flag on their own trust gate", {
  df <- data.frame(elpd_cvbridge = c(NA_real_, -2, -3, -4),
                   mcse_cvbridge = c(0.1, 0.35, 0.1, 0.1),
                   gap_cvbridge = c(1, 1, 60, 1))
  expect_equal(.lb_flag_rate(df, "cvbridge")$pct, 75)
})

test_that("brute uses the dangerous-fold rule with a k_brute > 0.7 fallback", {
  df <- data.frame(k_brute = c(0.9, 0.9, 0.2, 0.2),
                   bias_jensen_truncgpd_brute = c(2, 0.1, 2, 0.1))
  f <- .lb_flag_rate(df, "brute")
  expect_equal(f$pct, 25)                   # k > 0.7 AND |bias| > 1
  expect_match(f$rule, "bias_jensen_truncgpd_brute")

  df$bias_jensen_truncgpd_brute <- NA_real_
  expect_equal(.lb_flag_rate(df, "brute")$pct, 50)
  expect_identical(.lb_flag_rate(df, "brute")$rule, "k_brute > 0.7")
})

# ── 6b. Bias predictors and flag rules (`AUDIT.md` §2.6, §3.2) ─────────

test_that("brute flags on k_truncgpd and the hybrid bias when present", {
  df <- data.frame(k_brute = c(0.9, 0.9, 0.2, 0.2),
                   bias_jensen_truncgpd_brute = c(-9, -9, -9, -9),
                   k_truncgpd_brute = c(0.2, 0.9, 0.9, 0.9),
                   bias_jensen_truncgpd_brute_hybrid = c(-2, -2, -0.5, NA))
  f <- .lb_flag_rate(df, "brute")
  ## Folds 1-3 have both inputs; only fold 2 has k_tg > 0.7 AND |b| > 1.
  expect_equal(f$pct, 100 / 3)
  expect_match(f$rule, "k_truncgpd_brute > 0.7", fixed = TRUE)
  ## The dangerous-fold count uses the columns of the flag: one record
  ## (fold 2), the records that the flag fires on.
  expect_identical(.lb_dangerous_bf_folds(df), 1L)
  expect_identical(.lb_dangerous_bf_folds(df),
                   as.integer(sum(.lb_flag_fired(df, "brute")$fired)))
  ## A frame without the truncGPD columns: the flag's second pair, raw
  ## k and the `p_max = Inf` bias (folds 1 and 2).
  old <- df[, 1:2]
  expect_identical(.lb_dangerous_bf_folds(old), 2L)
  expect_identical(.lb_dangerous_bf_folds(old),
                   as.integer(sum(.lb_flag_fired(old, "brute")$fired)))
  ## Without any bias value there is no count (NA), not zero.
  old$bias_jensen_truncgpd_brute <- NA_real_
  expect_true(is.na(.lb_dangerous_bf_folds(old)))
  expect_true(is.na(.lb_dangerous_bf_folds(data.frame(elpd_psis = 1:3))))
})

test_that("the brute-force bias predictor and MCSE come from the truncGPD columns", {
  df <- data.frame(
    rep_id = 1L, fold = 1:3,
    elpd_brute = c(-1, -2, -3), mcse_brute = c(9, 9, 9),
    bias_jensen_truncgpd_brute = c(-50, -50, -50),
    bias_jensen_truncgpd_brute_hybrid = c(-0.1, -0.2, -0.3),
    mcse_truncgpd_brute_hybrid = c(0.3, 0.4, 0.5),
    elpd_brute_mmraw = c(-1.5, -2, -3), mcse_brute_mmraw = c(9, 9, 9),
    bias_jensen_truncgpd_brute_mmraw = c(-0.05, NA, NA),
    mcse_truncgpd_brute_mmraw = c(0.2, NA, NA),
    mm_brute_mm_applied = c(TRUE, FALSE, FALSE),
    elpd_brute_mm = c(-1.5, -2, -3), mcse_brute_mm = c(9, 9, 9),
    k_brute = c(2, 0.1, 0.1))
  bf <- aggregate_per_rep(df, "brute")
  expect_equal(bf$bias_pred, -0.6)
  expect_equal(bf$mcse_total, sqrt(0.3^2 + 0.4^2 + 0.5^2))
  ## brute_mmraw: the post-MM column where MM ran, brute force elsewhere.
  mm <- aggregate_per_rep(df, "brute_mmraw")
  expect_equal(mm$bias_pred, -0.05 - 0.2 - 0.3)
  expect_equal(mm$mcse_total, sqrt(0.2^2 + 0.4^2 + 0.5^2))
  ## brute_mm: `mm_brute_mm_applied` decides, fold by fold.
  hy <- aggregate_per_rep(df, "brute_mm")
  expect_equal(hy$total, -1.5 - 2 - 3)
  expect_equal(hy$bias_pred, -0.05 - 0.2 - 0.3)
  expect_equal(hy$mcse_total, sqrt(0.2^2 + 0.4^2 + 0.5^2))
  ## A frame without the predictor column: plain MCSE.
  old <- df[, c("rep_id", "fold", "elpd_brute", "mcse_brute",
                "bias_jensen_truncgpd_brute", "k_brute")]
  o <- aggregate_per_rep(old, "brute")
  expect_true(is.na(o$bias_pred))
  expect_equal(o$mcse_total, sqrt(3 * 81))
})

test_that("psis_mm uses the PSIS-side predictor (hybside)", {
  df <- data.frame(rep_id = 1L, fold = 1:3,
                   elpd_psis = c(-1, -2, -3), mcse_psis = 0.1,
                   k_psis = c(0.2, 0.9, 0.5),
                   bias_jensen_truncgpd_psis = c(0.01, 3, 0.02),
                   elpd_psis_mm = c(-1, -2.5, -3), mcse_psis_mm = 0.1,
                   k_psis_mm = c(0.2, 0.95, 0.5), k_w_psis_mm = c(NA, 0.4, NA),
                   k_F_psis_mm = c(NA, 0.95, NA),
                   mm_psis_mm_applied = c(FALSE, TRUE, FALSE))
  ## The MM-fired fold (k_psis > 0.7) contributes 0.
  expect_equal(aggregate_per_rep(df, "psis_mm")$bias_pred, 0.03)
  expect_equal(aggregate_per_rep(df, "psis")$bias_pred, 3.03)
  ## %flag (`AUDIT.md` §3.2): k_w where MM ran (0.4), k_psis elsewhere; k_F
  ## (0.95) is not read. One of three folds is PSIS-hostile, so the
  ## per-fold rule is read with the cell-level override off.
  f <- .lb_flag_rate(df, "psis_mm", hostile = FALSE)
  expect_equal(f$pct, 0)
  expect_match(f$rule, "k_w_psis_mm", fixed = TRUE)
  df$k_w_psis_mm[2] <- 0.8
  expect_equal(.lb_flag_rate(df, "psis_mm", hostile = FALSE)$pct, 100 / 3)
  ## Without the k_w columns the rule reads `k_psis_mm` alone.
  expect_identical(.lb_flag_rate(df[, "k_psis_mm", drop = FALSE], "psis_mm")$rule,
                   "k_psis_mm > 0.7")
})

test_that("the hostility override fires at exactly 8 % (>=)", {
  ## 2 of 25 folds = 8 %.
  df <- data.frame(k_psis = c(0.9, 0.9, rep(0.2, 23)),
                   k_psis_mm = c(0.9, 0.9, rep(0.2, 23)))
  f <- .lb_flag_rate(df, "psis_mm")
  expect_true(f$hostile_override)
  expect_equal(f$pct, 8)
  expect_match(f$rule, ">= 8", fixed = TRUE)
})

test_that("mixis_int arms take their per-rep total MCSE and their predictor", {
  df <- data.frame(rep_id = 1L, fold = 1:2,
                   elpd_mixis_int_an = c(-1, -2), mcse_mixis_int_an = c(0.3, 0.4),
                   k_mixis_int_an = 0.2, k_mixis_int_an_common = 0.2,
                   mcse_mixis_int_an_total = 0.7,
                   bias_jensen_mixis_int_an = c(0.02, 0.03))
  a <- aggregate_per_rep(df, "mixis_int_an")
  expect_equal(a$mcse_total, 0.7)
  expect_identical(a$mcse_source, "total")
  expect_equal(a$bias_pred, 0.05)
  ## The two ISC ids take the same two rules on their own columns.
  for (id in c("mixis_int_la_isc", "mixis_bal_int_la_isc")) {
    di <- df
    names(di) <- sub("mixis_int_an", id, names(di))
    ai <- aggregate_per_rep(di, id)
    expect_equal(ai$mcse_total, 0.7, info = id)
    expect_identical(ai$mcse_source, "total", info = id)
    expect_equal(ai$bias_pred, 0.05, info = id)
  }
})

test_that("brute_int_la_isc takes the bias-predictor route of brute_int_<m>", {
  ## `.lb_method_bias_pred()` routes every `brute_int_*` id to its own
  ## `_hybrid` column by the name prefix, so the new id needs no map
  ## entry. This checks that the route holds and that the physical
  ## column is not a fallback.
  df <- data.frame(rep_id = 1L, fold = 1:2,
                   elpd_brute_int_la_isc = c(-1, -2),
                   mcse_brute_int_la_isc = 0.1,
                   k_brute_int_la_isc = 0.2,
                   bias_jensen_truncgpd_brute_int_la_isc = c(-9, -9),
                   bias_jensen_truncgpd_brute_int_la_isc_hybrid = c(-0.2, -0.3))
  a <- aggregate_per_rep(df, "brute_int_la_isc")
  expect_equal(a$bias_pred, -0.5)
  ## The physical column is a different predictor and is not a fallback.
  old <- df[, setdiff(names(df),
                      "bias_jensen_truncgpd_brute_int_la_isc_hybrid")]
  expect_true(is.na(aggregate_per_rep(old, "brute_int_la_isc")$bias_pred))
})

test_that("a frame without the rule columns has an NA flag rate", {
  df <- data.frame(elpd_other = c(-1, -2))
  for (id in c("cvbridge_marg", "brute_int_an", "brute_marg",
               "mixis_int_an", "mixis_bal_int_qu", "brute_int_la_isc",
               "mixis_int_la_isc", "mixis_bal_int_la_isc"))
    expect_true(is.na(.lb_flag_rate(df, id)$pct), info = id)
})

# ── 6c. Integrated ids: flag rules and predictors (`AUDIT.md` §2.6, §3.2)

test_that("brute_int_<m> uses the brute rule on its columns", {
  df <- data.frame(
    k_brute_int_an = c(0.9, 0.9, 0.2, 0.2),
    bias_jensen_truncgpd_brute_int_an = c(-9, -9, -9, -9),
    k_truncgpd_brute_int_an = c(0.2, 0.9, 0.9, 0.9),
    bias_jensen_truncgpd_brute_int_an_hybrid = c(-2, -2, -0.5, NA))
  f <- .lb_flag_rate(df, "brute_int_an")
  ## Folds 1-3 have both inputs; only fold 2 has k_tg > 0.7 AND |b| > 1.
  expect_equal(f$pct, 100 / 3)
  expect_identical(f$rule, paste0("k_truncgpd_brute_int_an > 0.7 & ",
                                  "abs(bias_jensen_truncgpd_brute_int_an_hybrid) > 1"))
  ## No fold fires when the bias is small.
  d0 <- df
  d0$bias_jensen_truncgpd_brute_int_an_hybrid <- -0.5
  expect_equal(.lb_flag_rate(d0, "brute_int_an")$pct, 0)
  ## A file without the `k_truncgpd_<id>` column: raw k, hybrid bias.
  old <- df[, c(1, 2, 4)]
  fo <- .lb_flag_rate(old, "brute_int_an")
  expect_equal(fo$pct, 100 * 2 / 3)          # folds 1, 2 fire; fold 4 NA
  expect_match(fo$rule, "^k_brute_int_an > 0.7 & abs\\(.*_hybrid\\)")
  ## Without the hybrid column: raw k with the physical bias.
  fp <- .lb_flag_rate(df[, 1:2], "brute_int_an")
  expect_equal(fp$pct, 50)
  expect_match(fp$rule, "abs(bias_jensen_truncgpd_brute_int_an) > 1",
               fixed = TRUE)
  ## Without any bias column: the raw k alone.
  expect_identical(.lb_flag_rate(df[, 1, drop = FALSE], "brute_int_an")$rule,
                   "k_brute_int_an > 0.7")
  ## The `la` and `qu` ids have the same rule.
  dq <- df
  names(dq) <- sub("_int_an", "_int_qu", names(dq))
  expect_equal(.lb_flag_rate(dq, "brute_int_qu")$pct, 100 / 3)
  ## So does the ISC id.
  di <- df
  names(di) <- sub("_int_an", "_int_la_isc", names(di))
  expect_equal(.lb_flag_rate(di, "brute_int_la_isc")$pct, 100 / 3)
  expect_match(.lb_flag_rate(di, "brute_int_la_isc")$rule,
               "^k_truncgpd_brute_int_la_isc > 0.7 & ")
})

test_that("brute_marg flags and predicts on the physical column", {
  df <- data.frame(
    rep_id = 1L, fold = 1:4,
    elpd_brute_marg = c(-1, -2, -3, -4),
    mcse_brute_marg = 0.1,
    k_brute_marg = c(0.9, 0.9, 0.2, 0.2),
    bias_jensen_truncgpd_brute_marg = c(-2, -0.5, -3, -0.1),
    bias_jensen_truncgpd_brute_marg_hybrid = NA_real_,
    k_truncgpd_brute_marg = c(0.8, 0.8, 0.8, 0.5))
  f <- .lb_flag_rate(df, "brute_marg")
  ## Fold 1: k 0.8, |b| 2; fold 3: k 0.8, |b| 3. Folds 2 and 4 do not fire.
  expect_equal(f$pct, 50)
  expect_match(f$rule, "^k_truncgpd_brute_marg > 0.7 & ")
  ## The predictor is the physical column: negative, summed per rep.
  a <- aggregate_per_rep(df, "brute_marg")
  expect_equal(a$bias_pred, -5.6)
  expect_lt(a$bias_pred, 0)
  ## A file without the column has no predictor.
  old <- df[, setdiff(names(df), "bias_jensen_truncgpd_brute_marg")]
  expect_true(is.na(aggregate_per_rep(old, "brute_marg")$bias_pred))
  ## Its flag falls back to the raw k alone.
  expect_identical(.lb_flag_rate(old, "brute_marg")$rule,
                   "k_brute_marg > 0.7")
})

test_that("the integrated MixIS ids use the mixis rule on their own k columns", {
  for (id in c("mixis_int_an", "mixis_int_la", "mixis_int_qu",
               "mixis_bal_int_an", "mixis_bal_int_la", "mixis_bal_int_qu",
               "mixis_int_la_isc", "mixis_bal_int_la_isc")) {
    df <- data.frame(a = c(0.2, 0.9, 0.2, NA), b = c(0.1, 0.1, 0.1, NA))
    names(df) <- sprintf(c("k_%s", "k_%s_common"), id)
    f <- .lb_flag_rate(df, id)
    ## Fold 2 fires on the max; fold 4 has both k NA and counts as flagged.
    expect_equal(f$pct, 50, info = id)
    expect_identical(f$rule, sprintf("max(k_%s, k_%s_common) > 0.7, or both NA",
                                     id, id), info = id)
    df[[2]] <- 0.1
    df[[1]] <- 0.2
    expect_equal(.lb_flag_rate(df, id)$pct, 0, info = id)
  }
})

test_that("cvbridge_marg uses the bridge trust rule on its own columns", {
  df <- data.frame(elpd_cvbridge_marg = c(NA_real_, -2, -3, -4),
                   mcse_cvbridge_marg = c(0.1, 0.35, 0.1, 0.1),
                   gap_cvbridge_marg = c(1, 1, 60, 1),
                   mm_cvbridge_marg_applied = FALSE)
  f <- .lb_flag_rate(df, "cvbridge_marg")
  expect_equal(f$pct, 75)
  ## The constants are those of `cvbridge`, not the `Inf` rescue
  ## thresholds.
  expect_identical(f$rule, paste0("!is.finite(elpd_cvbridge_marg) | ",
                                  "!is.finite(mcse_cvbridge_marg) | ",
                                  "mcse_cvbridge_marg >= 0.3 | gap_cvbridge_marg > 50"))
  ## A clean bridge does not fire.
  ok <- data.frame(elpd_cvbridge_marg = -1, mcse_cvbridge_marg = 0.1,
                   gap_cvbridge_marg = 1)
  expect_equal(.lb_flag_rate(ok, "cvbridge_marg")$pct, 0)
  ## A file without the `gap_cvbridge_marg` column: the two-term bridge
  ## trust rule.
  old <- df[, c("elpd_cvbridge_marg", "mcse_cvbridge_marg")]
  fo <- .lb_flag_rate(old, "cvbridge_marg")
  expect_equal(fo$pct, 50)
  expect_identical(fo$rule, paste0("!is.finite(elpd_cvbridge_marg) | ",
                                   "!is.finite(mcse_cvbridge_marg) | mcse_cvbridge_marg >= 0.3"))
  ## The mlbridge_marg rule is the two-term bridge trust rule.
  ib <- data.frame(elpd_mlbridge_marg = c(-1, NA), mcse_mlbridge_marg = 0.1)
  expect_identical(.lb_flag_rate(ib, "mlbridge_marg")$rule,
                   paste0("!is.finite(elpd_mlbridge_marg) | ",
                          "!is.finite(mcse_mlbridge_marg) | mcse_mlbridge_marg >= 0.3"))
  expect_equal(.lb_flag_rate(ib, "mlbridge_marg")$pct, 50)
})

test_that("cvbridge_int_<mode> uses the bridge trust rule on its own columns", {
  for (id in c("cvbridge_int_an", "cvbridge_int_qu", "cvbridge_int_la")) {
    df <- data.frame(c(NA_real_, -2, -3, -4), c(0.1, 0.4, 0.1, 0.1),
                     c(1, 1, 60, 1))
    names(df) <- sprintf(c("elpd_%s", "mcse_%s", "gap_%s"), id)
    f <- .lb_flag_rate(df, id)
    expect_equal(f$pct, 75, info = id)
    expect_identical(f$rule, sprintf(paste0("!is.finite(elpd_%s) | !is.finite(mcse_%s) | ",
                                            "mcse_%s >= 0.3 | gap_%s > 50"),
                                     id, id, id, id), info = id)
    df[1L, 1L] <- -1
    df[2L, 2L] <- 0.1
    df[3L, 3L] <- 1
    expect_equal(.lb_flag_rate(df, id)$pct, 0, info = id)
  }
})

test_that("psis_int_la_isc sums its own PSIS truncGPD predictor", {
  df <- data.frame(rep_id = 1L, fold = 1:2,
                   elpd_psis_int_la_isc = c(-1, -2), mcse_psis_int_la_isc = 0.1,
                   k_psis_int_la_isc = 0.3,
                   bias_jensen_truncgpd_psis_int_la_isc = c(0.02, 0.05))
  a <- aggregate_per_rep(df, "psis_int_la_isc")
  expect_equal(a$bias_pred, 0.07)
  expect_gt(a$bias_pred, 0)
  ## A file without the column: NA.
  old <- df[, setdiff(names(df), "bias_jensen_truncgpd_psis_int_la_isc")]
  expect_true(is.na(aggregate_per_rep(old, "psis_int_la_isc")$bias_pred))
  ## An all-NA column (a failed predictor) is NA too.
  df$bias_jensen_truncgpd_psis_int_la_isc <- NA_real_
  expect_true(is.na(aggregate_per_rep(df, "psis_int_la_isc")$bias_pred))
})

test_that("the integrated MM ids take the psis_mm flag and predictor rules", {
  cases <- list(c(id = "psis_mm_int_an", plain = "psis_int_an"),
                c(id = "psis_mm_int_qu", plain = "psis_int_qu"),
                c(id = "psis_mm_int_la", plain = "psis_int_la"),
                c(id = "psis_mm_int_la_isc", plain = "psis_int_la_isc"))
  for (cs in cases) {
    id <- cs[["id"]]
    df <- data.frame(rep_id = 1L, fold = 1:3,
                     a = c(-1, -2.5, -3), b = 0.1, k = c(0.2, 0.95, 0.5),
                     kw = c(NA, 0.4, NA), kf = c(NA, 0.95, NA),
                     ap = c(FALSE, TRUE, FALSE), n = c(0L, 7L, 0L),
                     bp = c(0.01, 3, 0.02))
    names(df)[3:10] <- c(sprintf(c("elpd_%s", "mcse_%s", "k_%s", "k_w_%s",
                                   "k_F_%s", "mm_%s_applied", "n_lp_inf_%s"),
                                 id),
                         sprintf("bias_jensen_truncgpd_%s", cs[["plain"]]))
    ## %flag: k_w where MM ran (0.4), k elsewhere; k_F (0.95) is not read.
    f <- .lb_flag_rate(df, id)
    expect_equal(f$pct, 0, info = id)
    expect_match(f$rule, sprintf("k_w_%s", id), fixed = TRUE, info = id)
    df[[sprintf("k_w_%s", id)]][2] <- 0.8
    expect_equal(.lb_flag_rate(df, id)$pct, 100 / 3, info = id)
    ## bias_pred: 0 where MM is applied, the plain predictor elsewhere.
    a <- aggregate_per_rep(df, id)
    expect_equal(a$bias_pred, 0.03, info = id)
    expect_equal(a$total, -6.5, info = id)
    ## Without the plain predictor column there is no predictor.
    no_pred <- df[, setdiff(names(df),
                            sprintf("bias_jensen_truncgpd_%s", cs[["plain"]]))]
    expect_true(is.na(aggregate_per_rep(no_pred, id)$bias_pred), info = id)
  }
})

# ── 7. audit_table ─────────────────────────────────────────────────────

test_that("audit_table gives one tagged row per (cell, method)", {
  root <- audit_toy_root()
  tab <- audit_table(root = root, cells = c("sleep", "roaches_p"),
                     methods = c("psis", "mixis"), S = 400L, ref_S = 1600L)

  expect_equal(nrow(tab), 4L)
  expect_identical(tab$cell, c("sleep", "sleep", "roaches_p", "roaches_p"))
  expect_identical(tab$method, rep(c("psis", "mixis"), 2L))
  ## The `ref` column is S-tagged in every section
  ## (`AUDIT.md` §1.3).
  expect_identical(tab$ref[tab$cell == "sleep"], rep("cvbridge_mm@S1600", 2L))
  expect_identical(tab$ref[tab$cell == "roaches_p"], rep("cvbridge@S1600", 2L))
  expect_identical(unique(tab$ref_S), 1600L)
  expect_identical(unique(tab$S), 400L)

  psis <- tab[tab$cell == "sleep" & tab$method == "psis", ]
  expect_equal(psis$tot_bias, mean(AUDIT_PSIS_ERR))
  expect_equal(psis$tot_sd, stats::sd(AUDIT_PSIS_ERR))
  expect_equal(psis$tot_mcse, 0.45)
  expect_identical(psis$mcse_source, "ij")
  expect_identical(psis$n_reps, 3L)
  expect_identical(psis$n_folds, 4L)
  expect_identical(psis$verdict, "borderline")
  expect_identical(psis$diag_OK, "YES")
  expect_equal(psis$sd_vs_psis, 1)
  expect_equal(psis$ref_sd, stats::sd(-50 + 4 * AUDIT_REF_OFFSET))
  expect_identical(psis$ref_n_reps, 3L)

  mixis <- tab[tab$cell == "sleep" & tab$method == "mixis", ]
  expect_equal(mixis$tot_bias, mean(AUDIT_MIXIS_ERR))
  expect_identical(mixis$verdict, "BAD")
  ## No flag fired and |bias| >= 2: the silent failure that the rubric
  ## is designed to show.
  expect_identical(mixis$diag_OK, "NO")
  expect_true(mixis$mcse_high)
  expect_identical(mixis$mcse_source, "total")

  ## The 31 columns of the audit table, in order (`AUDIT.md` §1.5). The
  ## `arm` column states which arm produced the row.
  expect_identical(names(tab),
                   c("cell", "class", "fold_kind", "S", "method", "arm", "ref",
                     "ref_S", "ref_sd", "ref_n_reps", "n_reps", "n_folds",
                     "tot_bias", "tot_bias_pred", "tot_sd", "tot_se",
                     "tot_rmse", "tot_mcse", "mcse_source",
                     "n_mcse_dropped_reps", "mcse_vs_sd",
                     "mcse_high", "rmse_pred", "pct_flagged", "flag_rule",
                     "hostile_override", "sd_vs_psis",
                     "n_dangerous_brute_folds", "verdict", "diag_OK",
                     "n_bias_pred_dropped_folds"))
  prov <- attr(tab, "provenance")
  expect_identical(prov$root, root)
  expect_identical(prov$ref_S, 1600L)
})

test_that("audit_table counts the records left out of the predicted bias", {
  root <- audit_toy_root()
  spec <- resolve_model("sleep")
  dir <- resume_dir_for(spec, 400L, root = root)
  ## `psis` gets a per-fold predictor on two folds of rep 1, on every
  ## fold of rep 2 and on no fold of rep 3. `mixis` gets one on every
  ## fold of every rep.
  pred <- list(c(0.01, 0.02, NA, NA), c(0.01, 0.02, 0.03, 0.04),
               rep(NA_real_, 4L))
  for (r in 1:3) {
    f <- per_rep_path(dir, spec, r)
    d <- readRDS(f)
    d$bias_jensen_truncgpd_psis <- pred[[r]]
    d$bias_jensen_mixis <- 0.5
    safe_saveRDS(d, f)
  }
  tab <- audit_table(root = root, cells = "sleep",
                     methods = c("psis", "mixis", "cvbridge"), S = 400L,
                     ref_S = 1600L)
  p <- tab[tab$method == "psis", ]
  m <- tab[tab$method == "mixis", ]
  b <- tab[tab$method == "cvbridge", ]
  ## The predicted bias stays the mean over the reps with a finite sum.
  expect_equal(p$tot_bias_pred, mean(c(0.03, 0.1)))
  expect_identical(p$n_bias_pred_dropped_folds, 2L)
  ## Every fold of every rep is finite: the count is 0.
  expect_equal(m$tot_bias_pred, 2)
  expect_identical(m$n_bias_pred_dropped_folds, 0L)
  ## A method with no predictor column has no predicted bias and no
  ## count.
  expect_true(is.na(b$tot_bias_pred))
  expect_identical(b$n_bias_pred_dropped_folds, NA_integer_)
  ## The column is last, so the position of every other column stays.
  expect_identical(names(tab)[[ncol(tab)]], "n_bias_pred_dropped_folds")
})

test_that("audit_table never scores a method against itself", {
  root <- audit_toy_root()
  family <- c("cvbridge_mm", "cvbridge", "cvbridge_mmall")
  ## At the method S (400 < 1600) the reference family is scored against
  ## the S = 1600 reference: its own finite-S error (`AUDIT.md` §2.7).
  tab <- audit_table(root = root, cells = "sleep", S = 400L, ref_S = 1600L)
  expect_true(all(c("psis", "mixis") %in% tab$method))
  expect_true(any(family %in% tab$method))
  expect_true(all(tab$ref[tab$method %in% family] == "cvbridge_mm@S1600"))
  ## At the reference's own S it is not: that would compare the reference
  ## with itself. The toy's S = 1600 arm holds only the
  ## reference, so the cell has no scorable method there.
  tab16 <- suppressWarnings(audit_table(root = root, cells = "sleep",
                                        S = 1600L, ref_S = 1600L))
  expect_true(is.null(tab16) || !any(family %in% tab16$method))
})

test_that("audit_table skips a cell with no reference and says so", {
  root <- audit_toy_root()
  spec <- resolve_model("verbagg_m1_group")
  dir.create(resume_dir_for(spec, 400L, root = root), recursive = TRUE,
             showWarnings = FALSE)
  expect_output(
    tab <- audit_table(root = root, cells = c("sleep", "verbagg_m1_group"),
                       methods = "psis", S = 400L, ref_S = 1600L),
    "verbagg_m1_group: skipped, the registry declares no reference")
  expect_false("verbagg_m1_group" %in% tab$cell)
  expect_equal(nrow(tab), 1L)
})

test_that("audit_table tags the reference arm it actually read", {
  root <- audit_toy_root()
  ## No S = 16000 arm here: the fallback reads the method arm and the
  ## tag records it, so a same-S fallback is never read as converged.
  expect_output(
    tab <- audit_table(root = root, cells = "sleep", methods = "psis",
                       S = 400L, ref_S = 16000L),
    "no reference arm at S = 16000")
  expect_identical(tab$ref, "cvbridge_mm@S400")
  expect_identical(tab$ref_S, 400L)
})

test_that("audit_table propagates the short-rep error and names the rep", {
  root <- audit_toy_root()
  spec <- resolve_model("sleep")
  dir <- resume_dir_for(spec, 400L, root = root)
  safe_saveRDS(audit_toy_frame("sleep", 4L, 400L, folds = 1:3,
                               elpd_psis = -11, mcse_psis = 0.1, k_psis = 0.2),
               per_rep_path(dir, spec, 4L))
  expect_error(audit_table(root = root, cells = "sleep", methods = "psis",
                           S = 400L, ref_S = 1600L),
               "rep 4 has 3 fold row")
})

# ── 8. reference_drift ─────────────────────────────────────────────────

test_that("reference_drift compares the same arm on both S arms", {
  root <- audit_toy_root()
  d <- reference_drift(root = root, cells = c("sleep", "roaches_p"),
                       S_low = 400L, S_high = 1600L)

  expect_equal(nrow(d), 2L)
  expect_identical(d$cell, c("sleep", "roaches_p"))
  expect_identical(d$ref, c("cvbridge_mm@S1600", "cvbridge@S1600"))
  expect_identical(d$n_S4000, c(3L, 3L))
  expect_identical(d$n_S16000, c(3L, 3L))
  expect_equal(d$sd_S4000, rep(stats::sd(-50 + 4 * AUDIT_MET_OFFSET), 2L))
  expect_equal(d$sd_S16000, rep(stats::sd(-50 + 4 * AUDIT_REF_OFFSET), 2L))
  ## The toy is built so that the ratio is exactly the sqrt(S) value.
  expect_equal(d$ratio, rep(2, 2L))
  expect_equal(d$delta_ref_value, rep(0, 2L))
  expect_identical(d$verdict, rep("sqrt(S) OK", 2L))
  ## The plain-reference cell reads `elpd_cvbridge` on both arms; a
  ## rescued arm's SD is not comparable with an unrescued one's.
  expect_identical(d$ref_col, c("elpd_cvbridge_mm", "elpd_cvbridge"))
})

test_that("reference_drift reports a missing S=16000 arm as such", {
  root <- audit_toy_root()
  d <- reference_drift(root = root, cells = "sleep", S_low = 400L,
                       S_high = 16000L)
  expect_true(is.na(d$ratio))
  expect_identical(d$verdict, "no S=16000 arm")
  expect_identical(d$n_S16000, 0L)
})

test_that("the drift verdict separates a missing arm from an arm of zero spread", {
  expect_identical(.lb_drift_verdict(NA_real_, NA_real_), "no S=16000 arm")
  expect_identical(.lb_drift_verdict(NA_real_, NA_real_, 0L), "no S=16000 arm")
  expect_identical(.lb_drift_verdict(NA_real_, 1, 3L), "zero spread in an arm")
  expect_identical(.lb_drift_verdict(NA_real_, 1, 3L, 1L), "no S=4000 arm")
  ## Every other verdict keeps its rule.
  expect_identical(.lb_drift_verdict(2, NA_real_, 3L), "sqrt(S) OK")
  expect_identical(.lb_drift_verdict(1, 3, 3L), "FINITE-S BIAS")
  expect_identical(.lb_drift_verdict(1, NA_real_, 3L), "sub-sqrt(S) scaling")
  expect_identical(.lb_drift_verdict(1.9, 3, 3L), "shifted mean (check)")
})

test_that("reference_drift reports an arm of zero spread as such", {
  root <- new_tempdir()
  ## The same reference total in every rep of the S = 1600 arm, so its
  ## cross-rep SD is 0 and the ratio is not finite.
  invisible(lapply(1:3, function(r) {
    ref <- audit_ref_rep("sleep", 2L)
    ref$rep_id <- as.integer(r)
    audit_write_rep(root, "sleep", 1600L, ref)
    audit_write_rep(root, "sleep", 400L, audit_method_rep("sleep", r))
  }))
  d <- reference_drift(root, cells = "sleep", S_low = 400L, S_high = 1600L)
  expect_identical(d$n_S16000, 3L)
  expect_equal(d$sd_S16000, 0)
  expect_true(is.na(d$ratio))
  expect_identical(d$verdict, "zero spread in an arm")
})

test_that("reference_drift skips a cell with no reference", {
  root <- audit_toy_root()
  expect_output(
    d <- reference_drift(root = root, cells = c("sleep", "verbagg_m1_group"),
                         S_low = 400L, S_high = 1600L),
    "verbagg_m1_group: skipped, no reference")
  expect_identical(d$cell, "sleep")
})
