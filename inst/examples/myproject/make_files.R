## make_files.R --- build the data files and the brms base program of the
## example project.
##
## Run it from the project directory:  Rscript make_files.R
## It writes data/cars.rds, data/co2.rds, data/co2_stan.rds,
## data/co2_lognormal.rds, stan/co2_w.stan and stan/co2ln_w.stan. The other
## Stan programs are written by hand; the comments in each file say how
## they differ from the base program.

make_example_files <- function(dir = ".") {
  dir.create(file.path(dir, "data"), showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(dir, "stan"), showWarnings = FALSE, recursive = TRUE)

  # ── LOO cell `cars_lm`, class "stan": a Stan data list ──────────────
  # The list must contain a `weights` vector of length N. loobench sets
  # the weight of the held-out observation to 0 in each fold refit.
  cars <- datasets::cars
  saveRDS(list(N = nrow(cars), x = cars$speed, y = cars$dist,
               weights = rep(1, nrow(cars))),
          file.path(dir, "data", "cars.rds"))

  # ── LOGO cell `co2_group`, class "brms": formula, data, prior, family ─
  # The grouping column is character, so that the brms group index and
  # the loobench fold order are both alphabetical.
  co2 <- data.frame(uptake = datasets::CO2$uptake,
                    conc = datasets::CO2$conc,
                    Type = as.character(datasets::CO2$Type),
                    Treatment = as.character(datasets::CO2$Treatment),
                    Plant = as.character(datasets::CO2$Plant),
                    stringsAsFactors = FALSE)
  formula <- uptake ~ log(conc) + Type + Treatment + (1 | Plant)
  environment(formula) <- globalenv()
  saveRDS(list(formula = formula, data = co2, prior = NULL,
               family_name = "gaussian"),
          file.path(dir, "data", "co2.rds"))

  # ── LOGO cell `co2_stan_group`, class "stan": a Stan data list ──────
  # The same data as `co2_group`, for a hand-written Stan program. For
  # LOGO, the list holds the group of each observation as an integer
  # vector with the values 1 to G (here `plant`); fold g holds the
  # observations with value g. The plants are numbered in alphabetical
  # order, as the folds of `co2_group`.
  X <- cbind(log_conc = log(co2$conc) - mean(log(co2$conc)),
             mississippi = as.numeric(co2$Type == "Mississippi"),
             chilled = as.numeric(co2$Treatment == "chilled"))
  plants <- sort(unique(co2$Plant))
  saveRDS(list(N = nrow(co2), K = ncol(X), X = X, y = co2$uptake,
               G = length(plants), plant = match(co2$Plant, plants),
               weights = rep(1, nrow(co2))),
          file.path(dir, "data", "co2_stan.rds"))

  # The base program is the brms code of the same model with a weights()
  # term on the response. loobench adds the weights column itself when it
  # builds the Stan data, so the column name here does not matter.
  code <- brms::make_stancode(
    uptake | weights(w) ~ log(conc) + Type + Treatment + (1 | Plant),
    data = cbind(co2, w = 1), family = stats::gaussian())
  writeLines(code, file.path(dir, "stan", "co2_w.stan"))

  # ── LOGO cell `co2_lognormal_group`, class "brms", family lognormal ──
  # A family outside the table of loobench's R log-likelihood: loobench
  # copies the likelihood of the base program into `log_lik` in the
  # generated quantities.
  saveRDS(list(formula = formula, data = co2, prior = NULL,
               family_name = "lognormal"),
          file.path(dir, "data", "co2_lognormal.rds"))
  code <- brms::make_stancode(
    uptake | weights(w) ~ log(conc) + Type + Treatment + (1 | Plant),
    data = cbind(co2, w = 1), family = brms::lognormal())
  writeLines(code, file.path(dir, "stan", "co2ln_w.stan"))
  invisible(dir)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  make_example_files(if (length(args)) args[[1L]] else ".")
}
