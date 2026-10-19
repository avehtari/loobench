## cells.R --- the cells of the example project.
##
## Read it in R with  my <- read_cells("cells.R")  and give `my`, or one
## entry such as `my$cars_lm`, to check_cell(), plan_sweep(), run_sweep()
## and build_audit(). File paths are relative to this file. The file can
## use model_entry(), ref_entry(), SAMPLING_DEFAULTS and the RESOURCES_*
## constants.

cells <- list(
  ## LOO, class "stan": a hand-written Stan program and a Stan data list.
  model_entry(
    id = "cars_lm", class = "stan", fold_kind = "loo", family = "gaussian",
    data = "data/cars.rds", stan = "stan/cars_w.stan",
    programs = list(mixis = "stan/cars_wm.stan"),
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "separate_stan"),
    reference = ref_entry("brute"),
    notes = "datasets::cars, dist ~ speed; 50 observations = 50 folds."),
  ## LOGO, class "brms": a brms model with one grouping factor.
  model_entry(
    id = "co2_group", class = "brms", fold_kind = "logo", family = "gaussian",
    group_col = "Plant", data = "data/co2.rds", stan = "stan/co2_w.stan",
    integration = "an",
    programs = list(mixis = "stan/co2_group_wm.stan",
                    int = "stan/co2_intloo.stan"),
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "separate_stan"),
    reference = ref_entry("brute"),
    notes = "datasets::CO2, random intercept per plant; 12 plants = 12 folds."),
  ## LOGO, class "stan": the same model as co2_group, written by hand.
  ## group_col names an integer vector of the Stan data list (values 1
  ## to G); fold g holds the observations with value g.
  model_entry(
    id = "co2_stan_group", class = "stan", fold_kind = "logo", family = "gaussian",
    group_col = "plant", data = "data/co2_stan.rds", stan = "stan/co2s_w.stan",
    integration = "an",
    programs = list(mixis = "stan/co2s_group_wm.stan",
                    int = "stan/co2s_intloo.stan"),
    resources = RESOURCES_DEFAULT,
    reference = ref_entry("brute"),
    notes = "datasets::CO2 as a Stan data list; 12 plants = 12 folds."),
  ## LOGO, class "brms", a family outside loobench's R log-likelihood
  ## table (lognormal): loobench adds log_lik to the generated quantities
  ## of a copy of the base program.
  model_entry(
    id = "co2_lognormal_group", class = "brms", fold_kind = "logo",
    family = "lognormal", group_col = "Plant", data = "data/co2_lognormal.rds",
    stan = "stan/co2ln_w.stan",
    programs = list(mixis = "stan/co2ln_group_wm.stan"),
    resources = RESOURCES_DEFAULT,
    reference = ref_entry("brute"),
    notes = "datasets::CO2, lognormal uptake, random intercept per plant; 12 folds.")
)
