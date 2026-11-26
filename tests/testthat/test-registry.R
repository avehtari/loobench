## test-registry.R --- MODEL_REGISTRY shape, manifest agreement, helpers.

## Cells whose data file is built offline by `tools/build_extdata.R`
## and therefore appears in `data_files.csv` under its
## source name. The registry uses the built name.
BAKED_DATA <- c(phase2a = "phase2a.rds", phase3 = "phase3.rds")

read_manifest <- function(file) {
  path <- testthat::test_path("../../inst/manifest", file)
  expect_true(file.exists(path))
  utils::read.csv(path, stringsAsFactors = FALSE)
}

test_that("the registry holds 27 uniquely named cells", {
  expect_length(MODEL_REGISTRY, 27L)
  expect_length(registry_ids(), 27L)
  expect_false(anyDuplicated(registry_ids()) > 0L)
  ## every entry's $id matches its name
  expect_equal(vapply(MODEL_REGISTRY, function(s) s$id, character(1)),
               stats::setNames(registry_ids(), registry_ids()))
})

test_that("class x fold_kind counts are 8 brms/loo, 12 brms/logo, 7 stan/loo", {
  expect_length(cells_of_class("brms", "loo"), 8L)
  expect_length(cells_of_class("brms", "logo"), 12L)
  expect_length(cells_of_class("stan", "loo"), 7L)
  expect_length(cells_of_class("stan", "logo"), 0L)
  expect_length(cells_of_class("brms"), 20L)
  expect_length(cells_of_class("stan"), 7L)
})

test_that("every logo cell declares a group column and an integration mode", {
  for (id in cells_of_class("brms", "logo")) {
    spec <- resolve_model(id)
    expect_true(is.character(spec$group_col) && nzchar(spec$group_col),
                info = id)
    expect_true(all(spec$integration %in% c("an", "la", "qu")), info = id)
    expect_gt(length(spec$integration), 0L)
  }
  for (id in cells_of_class("stan"))
    expect_null(resolve_model(id)$group_col, info = id)
})

test_that("every Stan file of every cell is in stan_files.csv", {
  stan_csv <- read_manifest("stan_files.csv")
  expect_identical(names(stan_csv), c("cell", "role", "path", "bytes", "sha256"))
  known <- unique(basename(stan_csv$path))
  for (id in registry_ids()) {
    spec <- resolve_model(id)
    files <- c(spec$stan, unlist(spec$programs, use.names = FALSE))
    expect_true(all(dirname(files) == "stan"), info = id)
    for (f in files)
      expect_true(basename(f) %in% known,
                  info = sprintf("%s: %s not in stan_files.csv", id, f))
  }
})

test_that("programs roles are the ones the manifest defines", {
  roles <- c("mixis", "int", "isc", "marg", "marg")
  for (id in registry_ids()) {
    spec <- resolve_model(id)
    if (length(spec$programs) == 0L) next
    expect_true(all(names(spec$programs) %in% roles), info = id)
    expect_false(anyDuplicated(names(spec$programs)) > 0L, info = id)
  }
  ## The six split-RQMC ISC cells, per inst/manifest/stan_files.csv.
  isc <- Filter(function(id) "isc" %in% names(resolve_model(id)$programs),
                registry_ids())
  expect_setequal(isc, c("verbagg_group", "verbagg_m1_group",
                         "verbagg_m2_group", "verbagg_m3_group",
                         "gcse_bb_group", "bangladesh_group"))
})

test_that("the programs roles a method can require are the roles cells declare", {
  ## `method_entry(requires_program = )` names a role of
  ## [model_entry()]'s `programs` list. The two vocabularies
  ## must agree: a method requiring a role no cell can declare
  ## would be unreachable, and no error would show it.
  declared <- unique(unlist(lapply(registry_ids(),
                                   function(id) names(resolve_model(id)$programs)),
                            use.names = FALSE))
  expect_setequal(METHOD_PROGRAM_ROLES,
                  c("mixis", "int", "isc", "marg", "marg"))
  expect_true(all(declared %in% METHOD_PROGRAM_ROLES))
  required <- unique(unlist(lapply(method_ids("estimator"),
                                   function(id) METHOD_REGISTRY[[id]]$requires_program),
                            use.names = FALSE))
  expect_true(all(required %in% declared))
})

test_that("each required programs role is declared by the cells that need it", {
  ## The per-cell availability rule, read from the cell side: for every
  ## (cell, method) pair, `resolve_methods()` accepts the named id if and
  ## only if the cell declares the method's role.
  for (id in registry_ids()) {
    spec <- resolve_model(id)
    for (m in method_ids("estimator")) {
      role <- METHOD_REGISTRY[[m]]$requires_program
      if (is.null(role)) next
      if (!(spec$fold_kind %in% METHOD_REGISTRY[[m]]$fold_kinds) ||
            !(spec$class %in% METHOD_REGISTRY[[m]]$classes))
        next                                   # refused earlier, on class
      ok <- role %in% names(spec$programs)
      ## an integrated method with a fixed mode also needs that mode in
      ## the cell's `integration` field
      mode <- METHOD_REGISTRY[[m]]$config$mode
      if (ok && identical(role, "int") && !is.null(mode) &&
          length(spec$integration))
        ok <- mode %in% spec$integration
      ## a held-out-group ISC method also needs `isc_group` in the shell
      if (ok && m %in% .LB_ISC_GROUP_IDS)
        ok <- "isc_group" %in% stan_data_vars(isc_stan_file(spec))
      got <- tryCatch({ resolve_methods(m, spec); TRUE },
                      error = function(e) FALSE)
      expect_identical(got, ok, info = sprintf("%s / %s (%s)", id, m, role))
    }
  }
  ## The expected exceptions of the `int` role, listed by name: four
  ## brms LOO cells ship an integrate-loo program, the others do not.
  has_intloo <- Filter(function(id) "int" %in% names(resolve_model(id)$programs),
                       cells_of_class("brms", "loo"))
  expect_setequal(has_intloo, c("sleep", "sleep_t", "nabiximols", "roaches"))
  ## `marg` is the fitted marginal model: roaches (LOO), the pupil cells
  ## (LOGO).
  expect_setequal(Filter(function(id) "marg" %in% names(resolve_model(id)$programs),
                         registry_ids()),
                  c("roaches", "pupil_group", "pupil_sigma_group"))
})

test_that("every data file of every cell is in data_files.csv", {
  data_csv <- read_manifest("data_files.csv")
  expect_identical(names(data_csv), c("cell", "role", "path", "bytes", "sha256"))
  known <- unique(basename(data_csv$path[nzchar(data_csv$path)]))
  for (id in registry_ids()) {
    spec <- resolve_model(id)
    expect_equal(dirname(spec$data), "extdata", info = id)
    if (id %in% names(BAKED_DATA)) {
      ## Built offline: the registry name is the build product, the
      ## manifest row records the source it is built from.
      expect_equal(basename(spec$data), unname(BAKED_DATA[[id]]))
      expect_true(id %in% data_csv$cell, info = id)
    } else {
      expect_true(basename(spec$data) %in% known,
                  info = sprintf("%s: %s not in data_files.csv", id, spec$data))
    }
  }
})

test_that("logo cells reuse the loo twin's data and base Stan", {
  for (id in cells_of_class("brms", "logo")) {
    spec <- resolve_model(id)
    base <- basename_for_cell(spec)
    expect_equal(base, sub("_group$", "", id))
    expect_equal(spec$data, sprintf("extdata/%s_brms.rds", base), info = id)
    expect_equal(spec$stan, sprintf("stan/%s_brms_w.stan", base), info = id)
  }
  expect_equal(basename_for_cell("roaches"), "roaches")
  expect_equal(basename_for_cell("phase3"), "phase3")
})

test_that("every cell has a reference at S = 16000 except the verbagg_m* cells", {
  no_ref <- c("verbagg_m1_group", "verbagg_m2_group", "verbagg_m3_group")
  for (id in registry_ids()) {
    spec <- resolve_model(id)
    if (id %in% no_ref) {
      expect_null(spec$reference, info = id)
      expect_match(spec$notes, "no reference")
    } else {
      expect_false(is.null(spec$reference$method), info = id)
      expect_equal(spec$reference$S, 16000L, info = id)
    }
  }
  ## The per-cell exceptions of `REFERENCES.md` §4.
  ref_of <- function(id) resolve_model(id)$reference$method
  expect_equal(ref_of("roaches"), "psis_marg")
  expect_equal(ref_of("roaches_p"), "cvbridge")
  expect_equal(ref_of("phase3"), "cvbridge")
  expect_equal(ref_of("phase2a"), "cvbridge_mmall")
  expect_equal(ref_of("pupil_group"), "mlbridge_marg")
  expect_equal(ref_of("pupil_sigma_group"), "cvbridge_marg")
  expect_equal(ref_of("sleep"), "cvbridge_mm")
  expect_equal(ref_of("verbagg_group"), "cvbridge_mm")
})

test_that("week_long marks the five known week-long cells", {
  wl <- Filter(function(id) isTRUE(resolve_model(id)$week_long), registry_ids())
  expect_setequal(wl, c("verbagg_group", "verbagg_m1_group",
                        "verbagg_m2_group", "verbagg_m3_group",
                        "lsat_data-lsat_model"))
})

test_that("methods_supported is \"all\" except on the verbagg_m* cells", {
  for (id in registry_ids()) {
    ms <- resolve_model(id)$methods_supported
    if (grepl("^verbagg_m[0-9]_group$", id))
      expect_equal(ms, c("psis", "psis_int_la", "psis_int_la_isc"),
                   info = id)
    else
      expect_equal(ms, "all", info = id)
  }
})

test_that("mixis is declared per cell as a data flag or a separate program", {
  for (id in registry_ids()) {
    spec <- resolve_model(id)
    mode <- spec$adapter_opts$mixis_mode
    expect_true(mode %in% c("data_flag", "separate_stan", "none"), info = id)
    if (identical(mode, "separate_stan"))
      expect_false(is.null(spec$programs$mixis), info = id)
    if (identical(mode, "data_flag"))
      expect_null(spec$programs$mixis, info = id)
  }
  ## Stan cells and voice carry the flag inside the base program.
  expect_equal(resolve_model("voice")$adapter_opts$mixis_mode, "data_flag")
  expect_equal(resolve_model("phase2a")$adapter_opts$mixis_mode, "data_flag")
  expect_equal(resolve_model("sleep")$adapter_opts$mixis_mode, "separate_stan")
})

test_that("resolve_model accepts ids and entries and names the valid ids", {
  spec <- resolve_model("sleep")
  expect_identical(resolve_model(spec), spec)
  expect_error(resolve_model("sleeep"), "Unknown model id: sleeep")
  expect_error(resolve_model("sleeep"), "sleep_group")
})

test_that("sampling_for splits S across chains and keeps cell overrides", {
  for (id in registry_ids()) {
    s <- sampling_for(id, S = 4000)
    expect_equal(s$iter_sampling * s$chains, 4000L, info = id)
    ## The five tuning keys are always there; a cell that declares
    ## `sig_figs` gets it appended (see the sig_figs test below).
    expect_true(all(c("chains", "iter_sampling", "iter_warmup",
                      "adapt_delta", "max_treedepth") %in% names(s)),
                info = id)
    expect_setequal(setdiff(names(s), "sig_figs"),
                    c("chains", "iter_sampling", "iter_warmup",
                      "adapt_delta", "max_treedepth"))
  }
  expect_equal(sampling_for("sleep")$iter_sampling,
               SAMPLING_DEFAULTS$iter_sampling)
  expect_equal(sampling_for("mcycle_gp-accel_gp", S = 16000)$iter_sampling, 4000L)
  expect_equal(sampling_for("mcycle_gp-accel_gp")$adapt_delta, 0.99)
  expect_equal(sampling_for("phase2a")$max_treedepth, 12L)
  expect_equal(sampling_for("sleep")$adapt_delta, 0.8)
  expect_error(sampling_for("sleep", S = 4002), "not a multiple of chains")
})

test_that("model_entry rejects malformed cells", {
  ok <- list(id = "toy", class = "brms", fold_kind = "loo",
             family = "gaussian", data = "extdata/toy.rds",
             stan = "stan/toy.stan")
  call_with <- function(...) do.call(model_entry, utils::modifyList(ok, list(...)))
  expect_silent(call_with())
  expect_error(call_with(class = "paananen"), "class must be brms or stan")
  expect_error(call_with(fold_kind = "kfold"), "fold_kind must be loo or logo")
  expect_error(call_with(fold_kind = "logo"), "needs group_col")
  expect_error(call_with(integration = "gh"), "integration must be an/la/qu")
  expect_error(call_with(programs = list("stan/x.stan")), "named by role")
  expect_error(call_with(reference = list(S = 16000L)), "needs a \\$method")
  expect_error(call_with(resources = list(mem = "16G")), "needs mem, time, cpus")
})

test_that("every cell declares a complete resources block", {
  for (id in registry_ids()) {
    sb <- resolve_model(id)$resources
    expect_setequal(names(sb), c("mem", "time", "cpus"))
    expect_match(sb$mem, "^[0-9]+G$", info = id)
    expect_match(sb$time, "^[0-9]{2}:[0-9]{2}:[0-9]{2}$", info = id)
    expect_true(is.integer(sb$cpus), info = id)
  }
})

test_that("sig_figs reaches the sampler for the cells that need it", {
  ## student_r2d2's R2D2 prior has a simplex. At the CmdStan default of 8
  ## significant figures, its components sum to 1 only within 1e-8. Then
  ## `unconstrain_variables()` throws, and every task of its reference
  ## row fails. `fit_one_target()` reads `sig_figs`
  ## from the sampling list, so `sampling_for()` must carry it.
  sp <- sampling_for("student_r2d2", S = 16000L)
  expect_identical(sp$sig_figs, 18L)
  ## A cell with a `cholesky_factor_corr` parameter gets the same value
  ## from its base program (`test-sweep-sampler.R`).
  expect_identical(sampling_for("sleep", S = 4000L)$sig_figs,
                   LB_SIG_FIGS_CHOLESKY)
  ## Every other cell keeps the five documented keys and no sig_figs.
  expect_null(sampling_for("Mh_data-Mh_model", S = 4000L)$sig_figs)
  expect_null(sampling_for("roaches", S = 4000L)$sig_figs)
  ## A cell may declare it in `sampling` as well as in `adapter_opts`,
  ## and its own value comes first.
  s2 <- resolve_model("sleep")
  s2$sampling <- list(sig_figs = 12L)
  expect_identical(sampling_for(s2)$sig_figs, 12L)
})
