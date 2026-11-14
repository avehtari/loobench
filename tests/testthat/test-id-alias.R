## The id alias layer (`R/id_alias.R`): result files written before a
## method-id rename are read under the new names, and never rewritten.

test_that("the maps are read and every old id has one new id", {
  ids <- method_id_map()
  cols <- column_id_map()
  expect_true(all(c("old_id", "new_id", "kind", "scope", "stage") %in% names(ids)))
  expect_true(all(c("old", "new", "old_id", "new_id", "scope") %in% names(cols)))
  expect_false(anyDuplicated(paste(ids$old_id, ids$scope)) > 0)
  expect_false(anyDuplicated(paste(cols$old, cols$scope)) > 0)
  ## Every new id is a method of the registry.
  expect_true(all(ids$new_id[ids$kind == "rename"] %in% method_ids()))
  ## Every new column is a column of its new method.
  ## A derived row owns the columns of its component estimator. A column
  ## renamed in two stages is checked under its last name.
  owned <- function(id) {
    e <- METHOD_REGISTRY[[id]]
    c(e$columns, if (identical(e$kind, "composite")) sprintf("mm_%s_applied", id),
      if (identical(e$kind, "derived")) unlist(lapply(e$components, method_columns)))
  }
  final <- .lb_map_names(cols$new, cols$old, cols$new)
  expect_true(all(mapply(`%in%`, final, lapply(cols$new_id, owned))))
})

test_that("the map tables never name the predecessor's constant-shift ids", {
  ## The predecessor project has methods called `brute_force_int_la_isc`,
  ## `mixis_int_bal_la_isc` and `mixis_int_la_isc`. They apply ONE
  ## constant shift per group, from the mean of the per-draw correction
  ## at the posterior draws. The loobench ISC methods correct every draw
  ## of the fold refit or of the mixture fit. A rename row would line the
  ## two up as one method.
  ids <- method_id_map()
  cols <- column_id_map()
  expect_false(any(.LB_ID_MAP_FORBIDDEN %in% c(ids$old_id, ids$new_id)))
  expect_false(any(.LB_ID_MAP_FORBIDDEN %in% c(cols$old_id, cols$new_id)))
  ## The shipped tables pass the check, and the check returns them.
  expect_identical(.lb_check_id_map(ids, "method_id_map.csv"), ids)
  expect_identical(.lb_check_id_map(cols, "column_map.csv"), cols)
  ## A row that names one of the ids stops every reader of the table.
  bad <- data.frame(old_id = "brute_force_int_la_isc",
                    new_id = "brute_int_la_isc", kind = "rename",
                    scope = "all", stage = "S1b", stringsAsFactors = FALSE)
  expect_error(.lb_check_id_map(bad, "method_id_map.csv"),
               "brute_force_int_la_isc")
  expect_error(.lb_check_id_map(bad, "method_id_map.csv"),
               "DIFFERENT estimator")
  ## `mixis_int_la_isc` is the same name in both projects, so the layer
  ## maps it to nothing and loobench's own columns keep their names.
  expect_identical(lb_new_method_ids("mixis_int_la_isc"), "mixis_int_la_isc")
  df <- data.frame(cell = "gcse_bb_group", rep_id = 1L, fold = 1:2,
                   elpd_mixis_int_la_isc = c(-1, -2),
                   k_mixis_int_la_isc_common = 0.2,
                   mcse_mixis_bal_int_la_isc_total = 0.3,
                   elpd_brute_int_la_isc = c(-1.5, -2.5))
  expect_identical(names(lb_alias_frame(df)), names(df))
})

test_that("lb_new_method_ids maps old ids and keeps the others", {
  expect_identical(lb_new_method_ids(c("psis", "between", "hyb_bbmm")),
                   c("psis", "cvbridge", "cvbridge_mm"))
  expect_identical(lb_new_method_ids(character(0)), character(0))
})

test_that("lb_alias_frame renames old columns and the ij_terms keys", {
  old <- data.frame(cell = "sleep", rep_id = 1L, fold = 1:2,
                    elpd_between = c(-1, -2), mcse_between = 0.1,
                    gap_between = 3, elpd_psis = c(-1.1, -2.1))
  attr(old, "ij_terms") <- list(between = list(method = "between", l1ss = 1))
  new <- lb_alias_frame(old)
  expect_identical(names(new), c("cell", "rep_id", "fold", "elpd_cvbridge",
                                 "mcse_cvbridge", "gap_cvbridge", "elpd_psis"))
  expect_identical(new$elpd_cvbridge, old$elpd_between)
  expect_identical(names(attr(new, "ij_terms")), "cvbridge")
  expect_identical(attr(new, "ij_terms")$cvbridge$method, "cvbridge")
  ## A frame with the new names comes back unchanged.
  expect_identical(lb_alias_frame(new), new)
})

test_that("an old intloo frame takes the integration mode of its cell", {
  old <- function(cell) data.frame(cell = cell, rep_id = 1L, fold = 1:2,
                                   elpd_intloo = c(-1, -2), k_intloo = 0.2,
                                   elpd_intloo_mm = c(-1, -2))
  expect_true(all(c("elpd_psis_int_qu", "k_psis_int_qu", "elpd_psis_mm_int_qu") %in%
                    names(lb_alias_frame(old("sleep_t")))))
  expect_true("elpd_psis_int_an" %in% names(lb_alias_frame(old("sleep"))))
  expect_identical(lb_new_method_ids(c("intloo", "intloo_mm"), "loo", "qu"),
                   c("psis_int_qu", "psis_mm_int_qu"))
  ## Without a mode the old id stays: the map cannot choose.
  expect_identical(lb_new_method_ids("intloo"), "intloo")
})

test_that("an old brute-force frame gets the checked brute_mm columns", {
  old <- data.frame(cell = "sleep", rep_id = 1L, fold = 1:3,
                    elpd_brute_force = c(-1, -2, -3), mcse_brute_force = 0.1,
                    k_brute_force = c(2, 0.5, 1.5),
                    elpd_brute_force_mm = c(-1.5, -2, -3.5),
                    mcse_brute_force_mm = 0.2,
                    k_brute_force_mm = c(0.3, 0.5, 1.2),
                    mm_brute_force_mm_applied = c(TRUE, FALSE, FALSE))
  new <- lb_alias_frame(old)
  ## The `brute_force_mm` rule: MM value where applied.
  expect_identical(new$elpd_brute_mm, c(-1.5, -2, -3))
  expect_identical(new$mcse_brute_mm, c(0.2, 0.1, 0.1))
  expect_identical(new$k_brute_mm, c(0.3, 0.5, 1.5))
  expect_identical(new$mm_brute_mm_applied, c(TRUE, FALSE, FALSE))
  ## The unchecked value stays under its own name.
  expect_identical(new$elpd_brute_mmraw, c(-1.5, -2, -3.5))
  ## A new file already has the columns and comes back unchanged.
  expect_identical(lb_alias_frame(new), new)
})

test_that("a frame with an old and a new column of one method is an error", {
  bad <- data.frame(elpd_between = -1, elpd_cvbridge = -1)
  expect_error(lb_alias_frame(bad), "old and its new name: elpd_cvbridge")
})

test_that("lb_alias_ij renames the sidecar terms", {
  side <- list(cell = "sleep", rep_id = 1L,
               terms = list(between = list(method = "between", ij_total_mcse = 0.2),
                            between_mm_mean = list(method = "between_mm_mean")))
  got <- lb_alias_ij(side)
  expect_identical(names(got$terms), c("cvbridge", "cvbridge_mmall"))
  expect_identical(got$terms$cvbridge$ij_total_mcse, 0.2)
  expect_null(lb_alias_ij(NULL))
})

test_that("an arm with an old and a new per-rep file loads as one frame", {
  dir <- withr::local_tempdir()
  mk <- function(rep, old) {
    d <- data.frame(cell = "sleep", rep_id = rep, fold = 1:2, S = 400L,
                    elpd_psis = c(-1, -2), elpd_between = c(-1.5, -2.5),
                    mcse_between = 0.1, gap_between = 2)
    if (!old) d <- lb_alias_frame(d)
    saveRDS(d, file.path(dir, sprintf("sleep_rep%03d.rds", rep)))
  }
  mk(1L, old = TRUE)
  mk(2L, old = FALSE)
  before <- tools::md5sum(file.path(dir, "sleep_rep001.rds"))
  df <- load_sweep(dir)
  expect_true(all(c("elpd_cvbridge", "mcse_cvbridge", "gap_cvbridge") %in% names(df)))
  expect_false(any(grepl("between", names(df))))
  expect_identical(nrow(df), 4L)
  ## The reader never writes.
  expect_identical(tools::md5sum(file.path(dir, "sleep_rep001.rds")), before)
  ## The resume check counts the old file as done for the new schema.
  expect_true(.lb_per_rep_ok(file.path(dir, "sleep_rep001.rds"), 2L,
                             schema_for(c("psis", "cvbridge"))))
})
