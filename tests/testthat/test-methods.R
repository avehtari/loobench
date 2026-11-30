## test-methods.R --- METHOD_REGISTRY contract (`METHODS.md` §2).

read_sweeps <- function() {
  path <- testthat::test_path("../../inst/manifest/sweeps.csv")
  testthat::skip_if_not(file.exists(path), "inst/manifest/sweeps.csv missing")
  utils::read.csv(path, stringsAsFactors = FALSE)
}

sweep_method_tokens <- function(sw)
  sort(unique(trimws(unlist(strsplit(sw$methods, ";"), use.names = FALSE))))

test_that("every sweeps.csv method token is a registry id", {
  sw <- read_sweeps()
  tokens <- sweep_method_tokens(sw)
  expect_true(length(tokens) > 0)
  expect_equal(setdiff(tokens, names(METHOD_REGISTRY)), character(0))
})

test_that("every sweeps.csv method token resolves to estimators", {
  sw <- read_sweeps()
  for (tok in sweep_method_tokens(sw)) {
    got <- resolve_methods(tok)
    expect_true(length(got) > 0, info = tok)
    expect_true(all(got %in% method_ids("estimator")), info = tok)
  }
})

test_that("composites resolve to their components", {
  ## `brute_mm` is an estimator; `brute_mmraw` is a derived audit row.
  expect_identical(resolve_methods("brute_mm"), "brute_mm")
  expect_error(resolve_methods("brute_mmraw"), "derived audit row")
  expect_identical(resolve_methods("cvbridge_mm"),
                   c("cvbridge", "cvbridge_mmall"))
})

test_that("resolve_methods dedupes and keeps first-seen order", {
  expect_identical(resolve_methods(c("psis", "cvbridge_mm", "psis")),
                   c("psis", "cvbridge", "cvbridge_mmall"))
})

test_that("resolve_methods errors on an unknown id", {
  expect_error(resolve_methods("not_a_method"), "unknown method id")
  expect_error(resolve_methods(c("psis", "not_a_method")), "not_a_method")
})

test_that("an unknown id near a known one gets a suggestion, not the full list", {
  err <- tryCatch(resolve_methods("brutte"), error = conditionMessage)
  expect_match(err, "Did you mean `brute`?", fixed = TRUE)
  expect_match(err, "method_ids()", fixed = TRUE)
  expect_false(grepl("cvbridge_mm", err, fixed = TRUE))
  err2 <- tryCatch(resolve_methods("zzzzzzzzzzzz"), error = conditionMessage)
  expect_false(grepl("Did you mean", err2, fixed = TRUE))
})

test_that("composite components exist and are estimators", {
  for (id in method_ids("composite")) {
    e <- METHOD_REGISTRY[[id]]
    expect_true(length(e$components) >= 1, info = id)
    expect_true(all(e$components %in% method_ids("estimator")), info = id)
    expect_true(is.function(e$rule), info = id)
    expect_null(e$estimate, info = id)
  }
})

test_that("composite rules select the MM method on the gate flag", {
  row <- list(elpd_cvbridge = -1, elpd_cvbridge_mmall = -2,
              mm_cvbridge_mmall_applied = NA)
  expect_equal(METHOD_REGISTRY$cvbridge_mm$rule(row), -1)
})

test_that("every column is prefixed so its role is derivable", {
  for (id in names(METHOD_REGISTRY)) {
    cols <- method_columns(id)
    expect_true(length(cols) > 0, info = id)
    ok <- vapply(cols,
                 function(nm) any(startsWith(nm, METHOD_COLUMN_PREFIXES)),
                 logical(1))
    expect_true(all(ok), info = sprintf("%s: %s", id,
                                        paste(cols[!ok], collapse = ", ")))
  }
})

test_that("estimator columns are unique across the registry", {
  cols <- unlist(lapply(method_ids("estimator"), method_columns),
                 use.names = FALSE)
  expect_equal(unique(cols[duplicated(cols)]), character(0))
})

test_that("an est_ function exists for every estimator id", {
  for (id in method_ids("estimator")) {
    expect_true(exists(sprintf("est_%s", id), mode = "function"), info = id)
    expect_true(is.function(METHOD_REGISTRY[[id]]$estimate), info = id)
  }
})

test_that("every estimator that is still a stub says so", {
  ## The stub message is asserted only for the ids that `R/est_stubs.R`
  ## defines. An implemented estimator is covered by its own
  ## `test-est-*.R`.
  is_stub <- function(fn)
    any(grepl("not ported yet", deparse(body(fn)), fixed = TRUE))
  for (id in method_ids("estimator")) {
    fn <- get(sprintf("est_%s", id), mode = "function")
    if (!is_stub(fn)) next
    expect_error(METHOD_REGISTRY[[id]]$estimate(NULL, NULL, NULL, NULL,
                                                list(), 1L, NULL, NULL),
                 "not ported yet", info = id)
  }
})

test_that("cost is slow whenever a fold refit is needed", {
  for (id in method_ids("estimator")) {
    e <- METHOD_REGISTRY[[id]]
    if ("fold_refit" %in% e$needs) expect_identical(e$cost, "slow", info = id)
  }
  expect_identical(METHOD_REGISTRY$brute$cost, "slow")
  expect_identical(METHOD_REGISTRY$psis$cost, "fast")
})

test_that("method_entry validates its arguments", {
  expect_error(method_entry("x", family = "psis", columns = "elpd_x"),
               "needs an `estimate` function")
  expect_error(method_entry("x", family = "nope", estimate = est_ref("x"),
                            columns = "elpd_x"), "family")
  expect_error(method_entry("x", family = "psis", estimate = est_ref("x"),
                            columns = "score_x"), "do not start with")
  expect_error(method_entry("x", family = "psis", kind = "composite",
                            columns = "elpd_x"), "needs `components`")
  expect_error(method_entry("x", family = "psis", kind = "composite",
                            components = "psis", columns = "elpd_x"),
               "needs a `rule`")
  expect_identical(
    method_entry("x", family = "brute", estimate = est_ref("x"),
                 columns = "elpd_x", needs = "fold_refit", cost = "fast")$cost,
    "slow")
})

test_that("each method config carries its tuning values", {
  expect_false(METHOD_REGISTRY$cvbridge$config$ij_mcse)
  ## `brute_mmraw` is triggered by the moment-matching trigger
  ## (`bias_gate`, `k_gate`; `METHODS.md` §7.2). `loo_kf` is a default of `R/est_bridge.R`.
  expect_equal(METHOD_REGISTRY$brute_mm$config,
               list(bias_gate = 1, k_gate = 1))
  expect_false(METHOD_REGISTRY$mixis$config$balanced)
  expect_true(METHOD_REGISTRY$mixis_bal$config$balanced)
  expect_equal(METHOD_REGISTRY$cvbridge_marg$config$mm_modes, "mean")
  ## The MM rescue is disabled on the `pupil_sigma_group` reference
  ## (`METHODS.md` §8.12); `mm_cvbridge_marg_applied` stays a column.
  expect_identical(METHOD_REGISTRY$cvbridge_marg$config$mcse_gate, Inf)
  expect_identical(METHOD_REGISTRY$cvbridge_marg$config$gap_wide, Inf)
  expect_true("mm_cvbridge_marg_applied" %in% method_columns("cvbridge_marg"))
  isc <- METHOD_REGISTRY$psis_int_la_isc$config
  expect_equal(isc[c("mode", "engine")], list(mode = "la", engine = "stan"))
  expect_equal(unlist(isc[c("mis", "qmc", "nu", "chains", "r",
                            "split", "splitvar", "split_r")]),
               c(mis = 64, qmc = 2, nu = 0, chains = 1, r = 2,
                 split = 1, splitvar = 2, split_r = 3))
})

test_that("fold-kind restrictions match the estimator semantics", {
  expect_identical(METHOD_REGISTRY$psis$fold_kinds, c("loo", "logo"))
  expect_identical(METHOD_REGISTRY$psis_int_an$fold_kinds, c("loo", "logo"))
  expect_identical(METHOD_REGISTRY$psis_marg$fold_kinds, "loo")
  for (id in c("psis_int_an", "psis_int_la", "psis_int_qu",
               "psis_mm_int_an", "psis_mm_int_la", "psis_mm_int_qu",
               "mixis_int_an", "mixis_int_qu", "mixis_int_la",
               "mixis_bal_int_an", "mixis_bal_int_qu", "mixis_bal_int_la",
               "cvbridge_int_an", "cvbridge_int_qu", "cvbridge_int_la"))
    expect_identical(METHOD_REGISTRY[[id]]$fold_kinds, c("loo", "logo"),
                     info = id)
  for (id in c("psis_int_la_isc", "psis_mm_int_la_isc", "mlbridge_marg",
               "cvbridge_marg", "mixis_int_la_isc", "mixis_bal_int_la_isc"))
    expect_identical(METHOD_REGISTRY[[id]]$fold_kinds, "logo", info = id)
})

test_that("slow means per-fold work; a per-rep pass keeps one task per rep", {
  ## The per-fold markers: a fold refit, a marginal fold fit, or moment
  ## matching (`config$k_threshold`). A new slow method with other
  ## per-fold work adds its marker here.
  per_fold <- function(e)
    any(c("fold_refit", "marginal_fit") %in% (e$needs %||% character(0))) ||
      !is.null((e$config %||% list())$k_threshold)
  for (id in method_ids("estimator")) {
    e <- METHOD_REGISTRY[[id]]
    if (identical(e$cost, "slow"))
      expect_true(per_fold(e), info = id)
    else
      expect_false(any(c("fold_refit", "marginal_fit") %in% e$needs), info = id)
  }
  ## The ISC methods whose pass runs once per rep give one task per rep.
  spec <- resolve_model("bangladesh_group")
  per_rep <- list("psis_int_la_isc",
                  c("mixis_int_la_isc", "mixis_bal_int_la_isc"))
  for (ids in per_rep)
    expect_identical(.lb_batch_size(spec, ids, 60L, NULL, list()), 60L,
                     info = paste(ids, collapse = ","))
  ## A fold refit or moment matching still splits the rep, also when a
  ## per-rep method is in the same set.
  bs <- function(ids) .lb_batch_size(spec, ids, 60L, NULL, list())
  expect_lt(bs("brute_int_la_isc"), 60L)
  expect_lt(bs(c("psis_int_la_isc", "brute_int_la_isc")), 60L)
  expect_lt(bs(c("psis_int_la_isc", "psis_mm_int_la_isc")), 60L)
})

test_that("headline takes the ISC variant of every Laplace method", {
  plain <- c("psis_int_la", "psis_mm_int_la", "brute_int_la", "mixis_int_la",
             "mixis_bal_int_la")
  isc <- c("psis_int_la_isc", "psis_mm_int_la_isc", "brute_int_la_isc",
           "mixis_int_la_isc", "mixis_bal_int_la_isc")
  for (cl in c("bangladesh_group", "verbagg_group", "gcse_bb_group")) {
    h <- resolve_methods("headline", resolve_model(cl))
    expect_false(any(plain %in% h), info = cl)
    expect_true(all(isc %in% h), info = cl)
    ## A named plain Laplace id still runs.
    expect_identical(resolve_methods(plain, resolve_model(cl)), plain, info = cl)
  }
  ## A shell without `isc_group` keeps the held-out-group ISC methods out
  ## of headline. `methods_supported = "all"`, so only the shell check
  ## can remove them.
  s1 <- resolve_model("verbagg_m1_group")
  s1$methods_supported <- "all"
  h1 <- resolve_methods("headline", s1)
  expect_false(any(c("psis_mm_int_la_isc", "brute_int_la_isc") %in% h1))
  expect_true("psis_int_la_isc" %in% h1)
  ## The method table gives the reason, and a plain Laplace id is
  ## available but not in headline.
  mt <- .lb_cc_methods(s1)
  expect_identical(mt$reason[mt$method == "brute_int_la_isc"],
                   "needs isc_group in the ISC shell")
  mt2 <- .lb_cc_methods(resolve_model("gcse_bb_group"))
  expect_true(mt2$available[mt2$method == "psis_int_la"])
  expect_false(mt2$headline[mt2$method == "psis_int_la"])
  expect_true(mt2$headline[mt2$method == "psis_int_la_isc"])
  ## Naming such a method on that shell is refused at plan time.
  expect_error(resolve_methods("brute_int_la_isc", s1), "isc_group")
  ## A `methods_supported` list that leaves out a plain id excludes it,
  ## also through a composite whose components it lists.
  s2 <- resolve_model("verbagg_m1_group")
  s2$methods_supported <- c("psis", "psis_int_la_isc")
  mt3 <- .lb_cc_methods(s2)
  expect_identical(mt3$reason[mt3$method == "psis_int_la"],
                   "excluded by methods_supported")
  comp <- Filter(function(id) identical(METHOD_REGISTRY[[id]]$kind, "composite"),
                 names(METHOD_REGISTRY))[1L]
  s2$methods_supported <- c(comp, "psis_int_la")
  expect_true(all(METHOD_REGISTRY[[comp]]$components %in% .lb_supported_ids(s2)))
  mt4 <- .lb_cc_methods(s2)
  expect_identical(mt4$reason[mt4$method == "psis_int_la"], "")
  ## The printed table lists the named-only ids on their own line.
  cc <- list(cell = "gcse_bb_group", ok = TRUE,
             checks = data.frame(step = integer(0), check = character(0),
                                 status = character(0), message = character(0),
                                 fix = character(0)),
             methods = mt2)
  class(cc) <- "lb_cell_check"
  expect_output(print(cc), "available when named \\([0-9]+\\): .*psis_int_la")
})

test_that("composite_columns returns only composite columns", {
  expect_identical(composite_columns(c("psis", "cvbridge_mm")),
                   "elpd_cvbridge_mm")
  expect_identical(composite_columns("psis"), character(0))
  expect_error(composite_columns("nope"), "unknown method id")
})

test_that("resolve_methods validates against a spec when given", {
  spec_loo <- list(id = "demo_loo", class = "brms", fold_kind = "loo")
  spec_logo <- list(id = "demo_logo", class = "brms", fold_kind = "logo")
  expect_identical(resolve_methods("psis", spec_loo), "psis")
  expect_error(resolve_methods("psis_marg", spec_logo), "not valid on cell")
  expect_error(resolve_methods("mlbridge_marg",
                               list(id = "d", class = "stan",
                                    fold_kind = "loo")),
               "not valid on cell")
  expect_true("psis" %in% resolve_methods("headline", spec_loo))
  expect_identical(resolve_methods("reference",
                                   c(spec_loo,
                                     list(reference = list(method = "cvbridge_mm")))),
                   c("cvbridge", "cvbridge_mmall"))
})

test_that("requires_program is declared on exactly the integrated family", {
  want <- c(psis_int_an = "int", psis_int_la = "int",
            psis_int_qu = "int", psis_int_la_isc = "isc",
            psis_marg = "marg", mlbridge_marg = "marg",
            cvbridge_marg = "marg",
            ## integrated brute force and MixIS
            brute_int_an = "int", brute_int_qu = "int",
            brute_int_la = "int", brute_marg = "marg",
            ## the integrated CV bridge
            cvbridge_int_an = "int", cvbridge_int_qu = "int",
            cvbridge_int_la = "int",
            mixis_int_an = "int", mixis_int_qu = "int",
            mixis_int_la = "int", mixis_bal_int_an = "int",
            mixis_bal_int_qu = "int", mixis_bal_int_la = "int",
            ## the integrated CV methods with the ISC correction
            brute_int_la_isc = "isc", mixis_int_la_isc = "isc",
            mixis_bal_int_la_isc = "isc",
            ## integrated PSIS + moment matching
            psis_mm_int_an = "int", psis_mm_int_qu = "int",
            psis_mm_int_la = "int", psis_mm_int_la_isc = "isc")
  got <- vapply(method_ids("estimator"),
                function(id) METHOD_REGISTRY[[id]]$requires_program %||% NA_character_,
                character(1))
  expect_equal(got[names(want)], want)
  ## No other method declares one: `psis`, `mixis` and the bridge family
  ## run on the cell's own program.
  expect_setequal(names(got)[!is.na(got)], names(want))
  expect_true(all(want %in% METHOD_PROGRAM_ROLES))
})

test_that("method_entry validates requires_program", {
  mk <- function(...) method_entry("x", family = "integrated",
                                   estimate = est_ref("x"),
                                   columns = "elpd_x", ...)
  expect_null(mk()$requires_program)
  expect_identical(mk(requires_program = "isc")$requires_program, "isc")
  expect_error(mk(requires_program = "nope"), "requires_program")
  expect_error(mk(requires_program = c("int", "isc")),
               "requires_program")
})

test_that("resolve_methods refuses a named method the cell has no program for", {
  ## `psis_int_la_isc` needs `programs$isc`; `sleep_group` declares
  ## `mixis` and `int` only. Naming it is an error, with the role and
  ## the cell's own roles in the message.
  err <- tryCatch(resolve_methods("psis_int_la_isc",
                                  resolve_model("sleep_group")),
                  error = conditionMessage)
  expect_match(err, "psis_int_la_isc")
  expect_match(err, "isc")
  expect_match(err, "mixis, int")
  ## The same for the other roles.
  expect_error(resolve_methods("psis_int_an", resolve_model("roaches_nb")),
               "int")
  expect_error(resolve_methods("psis_marg", resolve_model("sleep")), "psis_marg")
  expect_error(resolve_methods("cvbridge_marg", resolve_model("sleep_group")),
               "marg")
  ## The cells that declare the role resolve without a message.
  expect_identical(resolve_methods("psis_int_la_isc",
                                   resolve_model("gcse_bb_group")),
                   "psis_int_la_isc")
  expect_identical(resolve_methods("psis_marg", resolve_model("roaches")),
                   "psis_marg")
  expect_identical(resolve_methods("cvbridge_marg",
                                   resolve_model("pupil_sigma_group")),
                   "cvbridge_marg")
})

test_that("the headline keyword EXCLUDES a method the cell has no program for", {
  ## "headline" means "every method this cell has", so the same situation
  ## that errors for a named id is a silent exclusion here.
  hl_sleep_group <- resolve_methods("headline", resolve_model("sleep_group"))
  expect_false("psis_int_la_isc" %in% hl_sleep_group)
  ## sleep_group integrates mode `an` only: la / qu are excluded too.
  expect_true(all(c("psis", "psis_int_an", "cvbridge", "mixis") %in%
                    hl_sleep_group))
  expect_false(any(c("psis_int_la", "psis_int_qu") %in% hl_sleep_group))
  ## `gcse_bb_group` ships the ISC shell, so it is included.
  expect_true("psis_int_la_isc" %in%
                resolve_methods("headline", resolve_model("gcse_bb_group")))
  ## roaches has `programs$marg` and `programs$int` with the mode `qu`.
  hl_roaches <- resolve_methods("headline", resolve_model("roaches"))
  expect_true(all(c("psis_marg", "psis_int_qu", "brute_int_qu") %in% hl_roaches))
  expect_false("psis_int_an" %in% hl_roaches)
  ## sleep has `int` and no `marg`; voice has no programs.
  hl_sleep <- resolve_methods("headline", resolve_model("sleep"))
  expect_true("psis_int_an" %in% hl_sleep)
  expect_false("psis_marg" %in% hl_sleep)
  hl_voice <- resolve_methods("headline", resolve_model("voice"))
  expect_false(any(c("psis_int_an", "psis_marg", "mlbridge_marg") %in% hl_voice))
  expect_true("psis" %in% hl_voice)
  ## The two `marg` bridges need `programs$marg`: the two pupil cells only.
  expect_true(all(c("mlbridge_marg", "cvbridge_marg") %in%
                    resolve_methods("headline",
                                    resolve_model("pupil_sigma_group"))))
})

test_that("the headline keyword is non-empty on every cell", {
  ## `methods_supported = "all"` is the default and means "no
  ## restriction". A plain `intersect(ids, "all")` would empty the set,
  ## and `headline` would resolve no method on the 24 cells that declare it.
  for (id in registry_ids()) {
    hl <- resolve_methods("headline", resolve_model(id))
    expect_gt(length(hl), 0L)
    expect_true(all(hl %in% method_ids("estimator")), info = id)
  }
  expect_setequal(resolve_methods("headline", resolve_model("verbagg_m1_group")),
                  c("psis", "psis_int_la_isc"))
})

test_that("method_entry validates headline", {
  mk <- function(...) method_entry("x", family = "psis",
                                   estimate = est_ref("x"),
                                   columns = "elpd_x", ...)
  expect_true(mk()$headline)
  expect_false(mk(headline = FALSE)$headline)
  expect_error(mk(headline = NA), "headline")
  expect_error(mk(headline = "yes"), "headline")
  expect_error(mk(headline = c(TRUE, FALSE)), "headline")
})

test_that("the headline keyword EXCLUDES an estimator with headline = FALSE", {
  ## "headline" is "every method this cell has", so an estimator with
  ## `headline = FALSE` is left out of the keyword and runs only when a
  ## sweep names its id.
  e <- method_entry(id = "demo_extra", family = "psis",
                    estimate = est_ref("demo_extra"),
                    columns = "elpd_demo_extra", needs = "log_lik",
                    headline = FALSE)
  local_mocked_bindings(METHOD_REGISTRY = c(METHOD_REGISTRY,
                                            list(demo_extra = e)))
  spec <- resolve_model("sleep")
  expect_true("demo_extra" %in% method_ids("estimator"))
  hl <- resolve_methods("headline", spec)
  expect_false("demo_extra" %in% hl)
  expect_true("psis" %in% hl)
  expect_identical(resolve_methods("demo_extra", spec), "demo_extra")
  expect_identical(.headline_ids(spec), hl)
})

test_that("every sweeps.csv (cell, method) pair resolves against the model registry", {
  skip_if_not(exists("MODEL_REGISTRY"))
  sw <- read_sweeps()
  for (i in seq_len(nrow(sw))) {
    spec <- MODEL_REGISTRY[[sw$cell[i]]]
    expect_false(is.null(spec), info = sw$cell[i])
    ids <- trimws(unlist(strsplit(sw$methods[i], ";"), use.names = FALSE))
    expect_silent(resolve_methods(ids, spec))
  }
})
