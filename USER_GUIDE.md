# loobench user guide

Last updated: 2026-10-15

This guide shows how to run loobench on your own model without
editing loobench.  You put your files in a directory of your own (a
user project).  You describe the model in a cells file.  Then you
check the files, run a smoke test and a sweep, and build the audit.

The worked example `inst/examples/myproject` has one LOO cell and one
LOGO cell.  Every step of this guide works on it.  Copy it and change
it, or start from the templates below.

## Contents

1. [What loobench computes](#1-what-loobench-computes)
2. [Install](#2-install)
3. [Local run or SLURM cluster](#3-local-run-or-slurm-cluster)
4. [Choose the class](#4-choose-the-class)
5. [Prepare the files](#5-prepare-the-files)
6. [Write the cells file](#6-write-the-cells-file)
7. [Check the cell](#7-check-the-cell)
8. [Plan and smoke test](#8-plan-and-smoke-test)
9. [Run the sweep](#9-run-the-sweep)
10. [Run on a SLURM cluster](#10-run-on-a-slurm-cluster)
11. [Build the audit](#11-build-the-audit)
12. [Batch runs and the scripts](#12-batch-runs-and-the-scripts)
13. [Troubleshooting](#13-troubleshooting)

## 1. What loobench computes

- A cell is one model with one data set.
- A fold is one held-out unit: one observation (LOO) or one group
  (LOGO).
- A method estimates the elpd of each fold.  A method id has the
  parts `<estimator>[_<variant>][_<rescue>][_<integration>]`:
  - estimator: `psis` (Pareto smoothed importance sampling), `mixis`
    (mixture importance sampling), `cvbridge` (CV bridge sampling
    between the full and the fold posterior), `mlbridge` (bridge
    sampling of two log marginal likelihoods), `brute` (brute force:
    one fold refit per fold);
  - variant: `bal` (balanced mixture weights, with `mixis`);
  - rescue: `mm` (moment matching, MM, on the folds that the rule of
    the method selects) or `mmall` (MM on every fold);
  - integration: `int_an`, `int_qu`, `int_la` (the group effect is
    integrated out of the log-likelihood, section 5.5), `int_la_isc`
    (`int_la` with an importance-sampling correction) or `marg` (a
    fitted marginal model).  Without an integration part, the method
    does not integrate the group effects.

  An id has no fold kind; the cell gives the fold kind.  For example,
  `psis_mm_int_qu` is PSIS with MM on the log-likelihood that
  quadrature integrates.  The ids:
  - `psis`, `psis_mm`, `mixis`, `mixis_bal`, `cvbridge`,
    `cvbridge_mmall`, `brute`, `brute_mm`;
  - `psis_int_<m>`, `psis_mm_int_<m>`, `mixis_int_<m>`,
    `mixis_bal_int_<m>`, `brute_int_<m>`, with `<m>` = `an`, `qu` or
    `la`;
  - `psis_int_la_isc`, `psis_marg`, `brute_marg`, `mlbridge_marg`,
    `cvbridge_marg`.

  `brute_mm` keeps the MM value of a fold only when the post-MM check
  passes.  `METHODS.md` defines each method; its §2 ("Method index")
  gives the fold kinds and classes of each method.
  `method_ids("estimator")` lists the ids.
- A composite (`cvbridge_mm`) selects, per fold, between the
  values of two methods: `cvbridge`, or `cvbridge_mmall` when the
  bridge trust rule fails.  loobench does not run it.  loobench
  composes it from its components when it assembles the per-rep file,
  and the audit scores it.
- The derived audit row `brute_mmraw` is the `brute_mm` value
  without the post-MM check.  `brute_mm` writes its columns, and the
  audit scores it.  It is not a method of `run_sweep()`.
- A rep is one independent replication of the whole cell, with
  new MCMC seeds for every fit.
- A sweep runs the selected methods on every rep of a cell, at one
  draw count `S`.  It writes one per-rep file per rep.
- The reference is one method of the cell, run at `S = 16000`.
  Its mean over the reps is the target of the audit
  (`REFERENCES.md`).
- The audit compares each method with the reference: bias, SD,
  MCSE, the percentage of flagged folds and a verdict per (cell,
  method) (`AUDIT.md`).

`GLOSSARY.md` defines every term and every output column.

## 2. Install

You need R, a C++ toolchain for Stan, and these R packages:

- `brms`, `cmdstanr`, `jsonlite`, `loo`, `matrixStats`, `mirai`,
  `devtools`;
- `posterior` 1.7.1 or later (`stan-dev/posterior` on GitHub when CRAN
  has an older version);
- `cmdstanr` from GitHub (`stan-dev/cmdstanr`) or the Stan
  r-universe, and CmdStan: `cmdstanr::install_cmdstan()`;
- `iwmm` (`topipa/iwmm`), for `brute_mm`.  `README.md` names the
  commit that loobench uses.

Get loobench as a source checkout (`git clone`).  The daemons load
the package from this checkout.

You can also keep source checkouts of `posterior` and `iwmm`.
`lb_load_dev_deps()` loads each checkout that exists, and uses the
installed package for the others.  It looks in `POSTERIOR_DIR` and
`IWMM_DIR`; without these variables, in `~/src/posterior` and
`~/src/iwmm`.

Start each R session with:

```r
devtools::load_all("/path/to/loobench")
lb_load_dev_deps()
```

Each script and each R process prints the line "This is posterior
version ..." when it loads `posterior`.  This is normal.

Then check the installation:

```r
lb_doctor(root = "myproject/refs")
```

It reports one row for each item: R, the R packages, the checkouts of
`posterior` and `iwmm`, CmdStan (path and version),
`sbatch` and `squeue`, and the results root.  Fix every `FAIL` row
before the first sweep; a `WARN` row stops some methods (for example
`brute_mm` without `iwmm`) or the cluster mode.  On a cluster, run it
also on a compute node, in a job.

The checkout, your project and the results root must be on a file
system that every daemon sees at the same absolute path.

## 3. Local run or SLURM cluster

The R process that calls `run_sweep()` is the **master**.  The master
sends the tasks of the sweep to **daemons**.  A daemon is an R process
that runs one task at a time.  You can run the daemons in two ways.

- Local run: the master and the daemons are R processes on one
  machine.  Give `site = "local"` and the number of daemons in
  `workers`.  Most sections of this guide use a local run.
- SLURM cluster: SLURM is the job scheduler of many computer
  clusters.  It starts each job on a compute node when the cores and
  the memory that the job requests are free.
  - `sbatch` is the SLURM command that submits a job script.
  - The `#SBATCH` lines at the top of the job script request the
    cores, the memory and the wall time of the job.
  - Section 10 shows the two ways to run a sweep on a SLURM cluster.

In both cases, the `resources` field of a cell (section 6) gives the
needs of one daemon: the memory, the wall time and the cores.

## 4. Choose the class

| class | you provide | fold kinds | limits |
|---|---|---|---|
| `brms` | formula, data, prior, family; the brms Stan code | LOO and LOGO | any brms family; see below |
| `stan` | your Stan program and a Stan data list | LOO and LOGO | you write the log-likelihood and `log_lik` |

- Class `brms`, two ways to get the log-likelihood:
  - The 7 families `gaussian`, `student`, `poisson`, `negbinomial`,
    `bernoulli`, `beta_binomial` and `cumulative`, with at most one
    grouping factor: loobench computes the log-likelihood in R.
  - Any other brms family, or any number of grouping factors:
    loobench copies the likelihood of the base program into
    `vector[N] log_lik` in the generated quantities of a copy of the
    program.  The fits use 18 significant digits.  Moment matching
    runs the generated quantities again at the moved draws.  loobench
    uses this path for every family outside the 7.  To use it for one
    of the 7 (for example with two grouping factors), set
    `adapter_opts = list(log_lik = "gq")`.  The program must be brms
    code with the likelihood in `if (!prior_only) { ... }` and
    `target += weights[n] * <term>;` statements; `check_cell()` checks
    this.  Not possible: `normalize = FALSE`, threading
    (`reduce_sum`), multivariate models.
- LOGO, class `brms`: the grouping factor of the formula is the LOGO
  group.  Class `stan`: an integer vector of the Stan data list gives
  the group of each observation (section 5.2).
- The integrated methods need a group effect and an integrate-loo
  program (section 5.5).  This guide does not cover the methods with a
  fitted marginal model (`*_marg`); the LOGO ones run on class `brms`
  only.

## 5. Prepare the files

A user project has this layout.  Only the cells file, the data file
and the base program are required.

```
myproject/
  cells.R                  # the cells (section 6)
  data/mymodel.rds         # brms list or Stan data list (5.2)
  stan/mymodel_w.stan      # base program (5.3)
  stan/mymodel_wm.stan     # mixture program, for mixis and mixis_bal (5.4)
  stan/mymodel_intloo.stan # integrate-loo program, for the integrated methods (5.5)
  refs/                    # the results root of your sweeps
```

The files of each method:

| methods | files |
|---|---|
| `psis`, `psis_mm`, `brute`, `brute_mm`, `cvbridge`, `cvbridge_mmall` | data and base program |
| `mixis`, `mixis_bal` | + mixture program (`programs$mixis`) |
| `psis_int_<m>`, `psis_mm_int_<m>`; LOGO only: `brute_int_<m>`, `mixis_int_<m>`, `mixis_bal_int_<m>` | + integrate-loo program (`programs$int`) |
| `psis_int_la_isc`, `psis_marg`, `brute_marg`, `mlbridge_marg`, `cvbridge_marg` | further programs (`programs$isc`, `programs$marg`); this guide does not cover them |

`<m>` is an integration mode: `an` (analytic), `la` (Laplace) or `qu`
(quadrature).  The composite needs the files of its components.

### 5.1 How a fold works

A fold does not remove rows from the data.  The data of a fold refit
is the full data with weight 0 on each held-out observation.  Thus the
base program must multiply the log-likelihood of each observation by
its weight.  loobench sets the weights; you do not.

### 5.2 The data file

- Class `brms`: an `.rds` file with a list: `formula`, `data` (a data
  frame), `prior` (a `brmsprior` or `NULL`), and `family_name` (a brms
  family name, for example `"lognormal"`) or `family` (a family
  object).
- Class `stan`: an `.rds` file with the Stan data list, as a plain
  list.  It must contain `weights`, a vector of length `N` with all
  values 1.  Entries that the program does not declare are permitted.
  Remove a class, for example the `pdb_data` class of
  `posteriordb::pdb_data()`, with `unclass()`.  loobench does not use
  other attributes.

For LOGO, class `brms`: the folds are the groups in the order
`sort(unique(<group_col>))`.  This order must equal the brms group
index `J_1`.  `check_cell()` reports `fold f = J_1 group f` when they
agree, and fails when they differ.  A character column is the safe
choice.  With numbers in a character column the order is alphabetical
(`"1"`, `"10"`, `"11"`, ...); write the labels with leading zeros
(`"01"`, `"02"`, ...) to keep the numeric order.

For LOGO, class `stan`: `group_col` names an integer vector of the
Stan data list, one value per observation, with every value from 1 to
G (G groups).  Fold g holds the observations with value g.
`check_cell()` checks the vector: integer values, length `N`, and no
missing value in 1 to G.  The programs that sum the log-likelihood per
group (the mixture program and the integrate-loo program) must declare
this vector and use it for the groups.

`inst/examples/myproject/make_files.R` writes the three data files of
the example.

### 5.3 The base program

Class `brms`: write the brms Stan code of the same model with a
`weights()` term on the response.  loobench adds the weights column
itself, so the column name in the call does not matter:

```r
code <- brms::make_stancode(y | weights(w) ~ x + (1 | g),
                            data = cbind(d, w = 1), family = gaussian(),
                            prior = my_prior)
writeLines(code, "myproject/stan/mymodel_w.stan")
```

Use the formula, data, family and prior of the data file.  The prior
is in two kinds of files.  The data file has it because loobench gives
it to `brms::make_standata()` when it builds the Stan data.  The Stan
programs have it as the prior of the fit.  Keep the two equal.  Write
the data file and all programs with one script, as
`inst/examples/myproject/make_files.R` does, and run it again after
each change of the model.

Class `stan`: write the program yourself.  It must have:

- data: `vector<lower=0>[N] weights;`
- model: each observation enters the target as
  `target += weights[n] * <its log-likelihood>;`, with the full
  `_lpdf` or `_lpmf` (constants included).  Do not use `~` for the
  likelihood: `~` drops the constants, and then a zero weight does not
  remove exactly the log-likelihood of the fold.
- generated quantities: `vector[N] log_lik`, the same log-likelihood
  terms without the weights.

The prior can use `~` or `target +=`.  An improper prior, for example
a flat prior, is permitted when the posterior is proper.

`inst/examples/myproject/stan/cars_w.stan` is a complete example.

### 5.4 The mixture program (`mixis`, `mixis_bal`)

Copy the base program and make three edits:

1. data: add `int<lower=0,upper=1> mixis;`.  loobench sets it to 0 or
   1.
2. model: put the log-likelihood of each observation into a vector
   `log_lik`, and replace the weighted loop with
   `target += sum(weights .* log_lik);`.
3. model: add the mixture term `if (mixis) target += log_sum_exp(-<v>);`,
   where `<v>` is a declared `vector` with one log-likelihood per fold:
   - LOO: `<v>` is `log_lik`:
     `if (mixis) target += log_sum_exp(-log_lik);`
   - LOGO: `<v>` has one element per group, the sum of `log_lik` over
     the observations of the group.  Class `brms`: declare
     `vector[N_1] log_lik_g_cond = rep_vector(0.0, N_1);`, add
     `log_lik_g_cond[J_1[n]] += log_lik[n];` over all `n`, then
     `if (mixis) target += log_sum_exp(-log_lik_g_cond);`.  Class
     `stan`: the same, with your group vector and group count in place
     of `J_1` and `N_1`, for example `log_lik_g_cond[plant[n]]` and
     `vector[G]`.  The size of `<v>` must be a data variable.

Write the term in the form `log_sum_exp(-<v>)`: no space, no factor,
no other expression.  The name of `<v>` is free.  For
`mixis_bal`, loobench copies the program and changes this term to
`log_sum_exp(log(mixis_alpha) - <v>)`.

Class `stan`, and class `brms` on the generated-quantities path
(section 4): also keep `vector[N] log_lik` in generated quantities.
Example: `inst/examples/myproject/stan/co2ln_group_wm.stan`.
Other generated quantities, for example `log_lik_g_cond`, are
permitted; loobench does not use them.  In the cells file, declare the
program as `programs = list(mixis = ...)`.  With a `mixis` program,
`adapter_opts$mixis_mode` is `"separate_stan"` by default; you do not
need to set it.

Examples: `inst/examples/myproject/stan/cars_wm.stan` (LOO, class
`stan`), `co2_group_wm.stan` (LOGO, class `brms`) and
`co2s_group_wm.stan` (LOGO, class `stan`).

### 5.5 The integrate-loo program (integrated methods)

loobench runs only the generated quantities of this program, at the
draws of the base program.  So:

- the `data` and `parameters` blocks are those of the base program
  (you can add data variables for the quadrature, see below);
- loobench does not use its model block; the examples keep the model
  block of the base program.

In the cells file, declare the program as `programs = list(int = ...)`.
The generated quantities give the log-likelihood with the group
effect integrated out:

- `vector[N_1] log_lik_g`: for each group, the joint log-likelihood of
  its observations, `log p(y_g | theta)`.  The LOGO methods use it.
  Declare the mode in the cells file, for example
  `integration = "an"`.  Class `stan`: one element per value of the
  group vector (`vector[G] log_lik_g`), in the order 1 to G; the
  program takes the groups from the group vector.  Example:
  `inst/examples/myproject/stan/co2s_intloo.stan`.
- A program with two modes emits `log_lik_g_qu` and `log_lik_g_la`
  instead, and the cell declares `integration = c("qu", "la")`.
- `vector[N] log_lik`: for each observation, `log p(y_n | y_{g\n},
  theta)`.  Only the LOO methods `psis_int_<m>` and `psis_mm_int_<m>`
  use it; a LOGO cell needs only `log_lik_g` (or `log_lik_g_qu`,
  `log_lik_g_la`).  A LOO cell with an `int` program must declare one
  mode, for example `integration = "qu"`.  This mode gives `<m>`.

Choose the mode by the form of the integral over the group effect:

- `an` (analytic): the integral has a closed form, for example a
  gaussian likelihood with a gaussian group effect.  The header of
  `co2_intloo.stan` gives the formula for a random intercept.
- `qu` (quadrature): one scalar group effect, any family.
- `la` (Laplace): an embedded Laplace approximation; see the `la`
  part of `gcse_bb_brms_integrate_loo_gh.stan`.

For quadrature, declare `int n_gh; vector[n_gh] gh_x; vector[n_gh]
gh_w;` in the data block.  loobench fills them with a Gauss–Hermite
rule (physicists' convention).  The node count is
`adapter_opts$gh_nodes`, else 64.

Examples:

- `inst/examples/myproject/stan/co2_intloo.stan`: a random intercept,
  analytic (`an`);
- `inst/stan/nabiximols_brms_integrate_loo_gh.stan`: quadrature
  (`qu`);
- `inst/stan/gcse_bb_brms_integrate_loo_gh.stan`: quadrature and
  Laplace (`qu`, `la`).

## 6. Write the cells file

A cells file is R code that assigns a list of `model_entry()` results
to `cells`.  It can use `model_entry()`, `ref_entry()`,
`SAMPLING_DEFAULTS` and the `RESOURCES_*` constants, and the base R
functions.  The example:

```r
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
    notes = "datasets::CO2, random intercept per plant; 12 plants = 12 folds.")
)
```

The `adapter_opts` lines of the example set the default value; you can
remove them.

| field | required | value |
|---|---|---|
| `id` | yes | starts with a letter; letters, digits, `_`, `.`, `-`; not a built-in cell id (`registry_ids()`) |
| `class` | yes | `"brms"` or `"stan"` |
| `fold_kind` | yes | `"loo"` or `"logo"` |
| `family` | yes | class `brms`: free text, loobench reads the family from the data file; class `stan`: see below |
| `data`, `stan` | yes | paths of the data file and the base program |
| `group_col` | for `"logo"` | class `brms`: the grouping column; class `stan`: the integer group vector of the Stan data list |
| `integration` | with an `int` program | the modes of the integrate-loo program: subset of `"an"`, `"la"`, `"qu"`; one mode on a LOO cell |
| `programs` | no | named list of extra programs by role: `mixis`, `int` (`isc`, `marg`: not in this guide) |
| `methods_supported` | no | `"all"` (default) or a vector of method ids |
| `resources` | no | `list(mem, time, cpus)` of one daemon; default `RESOURCES_DEFAULT` |
| `sampling` | no | overrides of `SAMPLING_DEFAULTS` (`chains = 4`, `iter_warmup = 1000`, `iter_sampling = 1000`, `adapt_delta = 0.8`, `max_treedepth = 10`) |
| `adapter_opts` | no | `gh_nodes` for quadrature; `weights_var` when the weights vector of the Stan data has another name than `weights`; `mixis_mode` (default `"separate_stan"` with a `mixis` program); class `brms`: `log_lik = "gq"` or `"r"` (section 4) |
| `y_max` | no | a function of one response value `y`: the largest value of `p(y \| theta)` over all `theta`; replaces the family bound below |
| `reference` | no | `ref_entry("<method id>")` (at `S = 16000`), or `NULL` (default) |
| `week_long` | no | `TRUE` when a full reference sweep costs days; the sweep log then names the cell |
| `notes` | no | one or two sentences |

The brute-force truncated-GPD diagnostics use an upper bound `y_max`
of the predictive density of one observation, multiplied over the
observations of a LOGO group.  For class `stan`, the `family` field
selects it; for class `brms` on the R path, the family of the data
file:

- `bernoulli`, `binomial`, `beta_binomial`, `cumulative`: 1;
- `poisson`, `negbinomial`: `dpois(y, y)` for the held-out `y` (1 when
  `y = 0`), with `y` from the Stan data;
- `gaussian`, `student`: a bound from the draws of the parameter
  `sigma` (its 5 % quantile);
- any other family, and class `brms` on the generated-quantities
  path: no bound.

The field `y_max` gives the bound of the cell and replaces this list,
for example `y_max = function(y) 1` for a discrete family.  Class
`stan` reads the response from the Stan data element `y`.

The `RESOURCES_*` constants:

| constant | `mem` | `time` | `cpus` |
|---|---|---|---|
| `RESOURCES_SMALL` | 16G | 6 h | 2 |
| `RESOURCES_DEFAULT` | 16G | 12 h | 4 |
| `RESOURCES_LARGE` | 32G | 12 h | 4 |

Paths are absolute, or relative to the directory of the cells file.
With relative paths, you can copy the project directory to another
machine and read the cells file there.

Choose `resources` from the size of the model.  A daemon holds the
full fit and, for the slow methods, one fold refit at a time.  16G
holds every built-in cell at `S = 4000`; for a large model, measure
the memory of the smoke test.  `cpus` is the cores of one daemon (one
per chain).  `time` is the SLURM wall time of one daemon (mode 2 of
section 10).

The reference must be a method that is correct for the cell at
`S = 16000`.  `brute` is exact up to Monte Carlo error, but it refits
the model once per fold and rep (section 11).  `REFERENCES.md`
describes the references of the built-in cells.  With
`reference = NULL`, the audit reports the cell without a reference
(section 11): elpd, MCSE, diagnostics and the differences between
methods, but no bias.

Read the file in R:

```r
my <- read_cells("myproject/cells.R")
names(my)        # the cell ids
```

Give `my`, or one entry such as `my$cars_lm`, as the `cells` argument
of every function below.  The functions also take built-in cell ids.

## 7. Check the cell

`check_cell()` checks a cell before its first sweep.  Each check gets
the status `ok`, `warn` or `fail`, and each `fail` names the fix.  A
failed step skips the steps after it.  `check_cell()` does not raise
an R error; read `ok` in the result.

```r
r <- check_cell(my)             # compiles nothing, fits nothing
summary(r)                      # one row per cell: ok, counts, methods
```

The form of the result depends on the number of cells:

- one cell (for example `check_cell(my$cars_lm)`, or a cells file
  with one cell): `r` is the report of that cell.  Use `r$ok`,
  `r$checks` and `r$methods`.
- several cells: `r` is a list of reports, keyed by cell id.  Use
  `r$co2_group$ok` and `r$co2_group$methods`.

`methods` is the method table, a data frame with the columns
`method`, `available` and `reason`: every estimator id, whether it can
run on the cell, and the reason when it cannot.  The composite and the
derived audit row are not in it; the audit scores them when their
components run.  Read the method table when all steps passed.

- `fit = FALSE` (the default) runs in seconds.  It checks the entry,
  the files, the data and the LOGO group order, and that the programs
  declare the variables that loobench reads.  It does not check how a
  program uses them.  Only `fit = TRUE` checks the values of the
  weights, the weights in the likelihood and the constants of the
  likelihood.
- `fit = TRUE` also compiles every program and runs short fits
  (`chains = 4`, `iter_warmup = 200`, `iter_sampling = 50`).  It
  checks that:
  - a zero weight removes exactly the log-likelihood of the fold;
  - the mixture program has the target of the base program with
    `mixis = 0` and the right term with `mixis = 1`;
  - the integrate-loo program gives one finite value per fold.

  It takes a few minutes per cell; the compiles take most of this
  time.

```r
r <- check_cell(my, fit = TRUE)
```

Run `fit = TRUE` on the machine of the sweep.  On a SLURM cluster, run
it in a job, as in section 10, with `check_cell(my, fit = TRUE)` in
place of `run_sweep()`.  Fix every failure before the smoke test.
Section 13 lists the common failures.

## 8. Plan and smoke test

`plan_sweep()` shows what a sweep would run.  It writes nothing.

```r
pl <- plan_sweep(my, methods = "headline", root = "myproject/refs",
                 site = "local", workers = 4)
pl                   # the settings, then cells, folds, batch size, tasks, methods
as.data.frame(pl)
```

The columns of the plan: `folds` (the fold count), `batch` (folds per
task), `tasks` (tasks of the whole sweep), `cost` (`slow` when a
method refits the model per fold, else `fast`) and `methods`.  The
settings `walltime`, `mem`, `cpus`, `job_name` and `claim_cpu_min`
(workers times cpus times walltime minutes) apply to the SLURM sites
only.

`methods = "headline"` selects every method that can run on the cell
(the method table of `check_cell()`).  You can also give method ids,
for example `methods = c("psis", "psis_mm", "brute")`.

A dry run plans the sweep and writes the sweep manifest to a temporary
directory, but runs no task.  Its status is `"dry run"`:

```r
res <- run_sweep(my, methods = "headline", smoke = TRUE, root = "myproject/refs",
                 site = "local", workers = 2, dry_run = TRUE)
```

Run a smoke test before every full sweep.  It runs one rep at
`S = 400`, only the first batch of folds of the rep, and checks the
output columns.  It does not assemble a per-rep file.

```r
res <- run_sweep(my, methods = "headline", smoke = TRUE,
                 root = "myproject/refs", site = "local", workers = 2)
res$status           # "complete" when the smoke test passed
```

The log line `tasks to run: 1 (planned 1; smoke test: ...)` says that
the smoke test runs one task.  The line before it gives the task count
of the full rep.

The smoke test also gives a time estimate.  The log gives the time of
the smoke task (`S = 400 finished in ... min`).  A task of the full
sweep at `S = 4000` takes up to about 10 times as long, because most
of the work of a method grows with `S`.

## 9. Run the sweep

```r
res <- run_sweep(my, methods = "headline", reps = 100,
                 root = "myproject/refs", site = "local", workers = 4)
res                  # status, and reps done per cell
as.data.frame(res)   # cell, reps done, reps requested, sweep directory
```

- `run_sweep()` returns when all tasks end.  `res$status` is
  `"complete"`, `"partial"`, `"failed"` or `"dry run"`.
- The same call again resumes the sweep.  It skips the reps that are
  on disk.
- `reps` is 100 by default.  Fewer reps need
  `allow_reduced_reps = TRUE`.
- The sampler arguments are those of cmdstanr `$sample()`: `chains`,
  `iter_warmup`, `iter_sampling`, `adapt_delta`, `max_treedepth`,
  `sig_figs`, and others through `...`.  An argument that you do not
  give keeps the value of the cell.  The draw count is
  `S = chains * iter_sampling`; the default is 4000.
- `tag` adds a suffix to the sweep directory.  Give each method set and
  each sampler setting its own tag.  A resume into a directory with
  output of other sampler settings stops.

The output is in the sweep directory of each cell:

```
<root>/<cell>/S<S>[_<tag>]/_sweep_manifest.json
<root>/<cell>/S<S>[_<tag>]/<cell>_rep<NNN>.rds
```

`_sweep_manifest.json` records the arguments, the sampler settings,
the package versions and the commit of each development checkout.
`GLOSSARY.md` §3 lists the columns of a per-rep file.

The results are reproducible.  Every random step has a fixed seed: the
seed of each MCMC fit is a function of the cell id, the rep id and the
fit target (full data, fold or mixture), and the other random steps
(Pathfinder inits, bridge proposal draws) use fixed offsets of that
seed.  The same call with the same versions therefore gives the same
draws and the same values, in any order of the tasks.  Reps with
different ids are independent.  `?seed_for` gives the rule.

On a SLURM cluster, run the master as section 10 shows.

### 9.1 Workers, memory and time

A daemon runs one task at a time.  A task is one rep and one batch of
folds: one full fit, then the methods of each fold.  The slow methods
(the refit methods and the bridge) also refit the model for each fold.
Each daemon compiles the Stan programs once, in its temporary
directory, before its first fit.

- With `site = "local"`, always give `workers`.  Without it, loobench
  plans one daemon per task, up to 150.
- Give each daemon the cores and memory of the `resources` field of
  the cell: `cpus` cores (the chains of one fit run in parallel) and
  `mem` memory.  On one machine, `workers` times `mem` must fit in the
  memory of the machine, and `workers` times `cpus` should not exceed
  its cores.
- More workers than tasks give no gain.  `plan_sweep()` shows the task
  count.
- The wall time of the sweep is about the task count times the time of
  one task (section 8), divided by `workers`.

## 10. Run on a SLURM cluster

Section 3 explains SLURM, `sbatch` and `#SBATCH` lines.  The master
must keep running until the sweep ends.  Use one of two modes.

1. One allocation (any SLURM cluster).  One job runs the master
   and `W` local daemons.  Ask for `4 * W + 1` cores (4 per daemon and
   one for the master) and `W` times the `mem` of the cell.
   `sweep_job_script()` writes the job script from a site file
   (section 10.1) and the flags of `exec/run_sweep.R` (section 12).
   Run it on the login node, in the R session that has the
   development checkouts loaded:

   ```r
   s <- read_site("/path/to/myproject/site.R")
   sweep_job_script(s, c("--cells-file", "/path/to/myproject/cells.R",
                         "--models", "mymodel", "--methods", "headline",
                         "--root", "/path/to/myproject/refs"),
                    workers = 4, mem = "72G", time = "24:00:00",
                    file = "/path/to/myproject/sweep.sh")
   ```

   The script sets `--site local` and `--workers`, the cores
   (`4 * workers + 1`), the site lines and the locations of this
   session.  Its log ends with `EXIT=<status>`.  To write the job
   script by hand instead, for example `sweep.sh`:

   ```sh
   #!/bin/bash
   #SBATCH --cpus-per-task=17
   #SBATCH --mem=72G
   #SBATCH --time=24:00:00
   # Load R and CmdStan the way your cluster needs, for example:
   # module load r cmdstan
   cd /path/to/loobench
   Rscript -e '
     devtools::load_all(".", quiet = TRUE); invisible(lb_load_dev_deps())
     my <- read_cells("/path/to/myproject/cells.R")
     res <- run_sweep(my, methods = "headline", reps = 100,
                      root = "/path/to/myproject/refs",
                      site = "local", workers = 4)
     quit(status = res$exit_status)'
   ```

   Submit it with `sbatch sweep.sh`.  When the job ends before the
   sweep, submit it again: the sweep resumes.  For the checks of
   section 7, use the same job with `check_cell(my, fit = TRUE)` in
   place of `run_sweep()` and 4 cores.

2. Daemons as SLURM jobs.  The master runs on the login node in a
   `tmux` session and submits each daemon as a SLURM job.  Each daemon
   job requests the `resources` of the cell.  loobench has a built-in
   site for the cluster, `site = "cluster"` (`inst/sites/cluster.R`, also
   an example of a site file).  On another cluster, write a site file
   (section 10.1).  `README.md` describes this mode.  The compute nodes
   must be able to open a TCP connection to the login node.  If they
   cannot, use mode 1.

### 10.1 A site file

A site file tells loobench how a daemon job starts on your cluster.
It is R code that assigns a `site_entry()` result to `site`, for
example `myproject/site.R`:

```r
site <- site_entry(
  name = "mycluster",
  shell_setup = c("source /etc/profile", "module load r cmdstan"),
  account = "myproject", partition = "batch",
  extra_sbatch = c("--qos=normal"),
  rlibs = "", cmdstan = "/path/to/cmdstan",
  tmpdir = "/tmp/${USER}_${SLURM_JOB_ID}")
```

| field | meaning |
|---|---|
| `name` | Site name; the daemons see it as `LOOBENCH_SITE`. |
| `shell_setup` | Shell lines that make R and CmdStan available on a compute node. |
| `account`, `partition` | `#SBATCH --account` and `--partition`; `""` gives no line. |
| `extra_sbatch` | Further `sbatch` options, one `#SBATCH` line each. |
| `rlibs` | The R library of the daemons (`R_LIBS`); `""` gives no line. |
| `cmdstan` | The CmdStan path of the daemons; `""` leaves it to cmdstanr. |
| `tmpdir` | A per-job temporary directory; the job makes and removes it. |

Give `tmpdir` when SLURM does not give each job its own `TMPDIR`: the
fits write cache files there.  loobench adds the job size lines
(`--job-name`, `--time`, `--mem`, `--cpus-per-task`, `--output`) from
the `resources` of the cell.

Read the file and look at the preamble of one daemon job before the
first sweep:

```r
s <- read_site("myproject/site.R")
s
cat(cluster_config_for(s, "test", "01:00:00", "4G", 1L, log_dir = "")$args[[1]])
```

Then give the site to the sweep:

```r
res <- run_sweep(my, methods = "headline", reps = 100,
                 root = "/path/to/myproject/refs", site = s, workers = 50)
```

The sweep manifest records the site entry and the md5 of the site
file.

`exec/run_sweep.R` takes the site file with `--site-file
/path/to/myproject/site.R`.  The environment variable
`LOOBENCH_SITE_FILE` does the same when no `--site` or `--site-file`
is given.  Do not set it together with `LOOBENCH_SITE`: the script
then stops.

When you do not give `site` and the machine looks like a cluster login
node (`sbatch` is on the PATH, and the process is not in a SLURM
job), `run_sweep()` stops before it writes anything.  This prevents a
sweep that runs on the login node.  Give `site = "local"` to run
there on purpose.

## 11. Build the audit

First run the reference sweep.  `methods = "reference"` runs the
reference method of each cell at `S = 16000`:

```r
ref <- run_sweep(my, methods = "reference", reps = 100,
                 root = "myproject/refs", site = "local", workers = 4)
```

The reference sweep usually costs more than all other methods
together.  With `brute`, it refits the model once per fold and rep at
`S = 16000`: for a LOO cell with 434 observations and 100 reps, that
is 43,400 fits.  Estimate the cost before you start: time one fit at
`S = 16000`, multiply by the folds and the reps, and divide by
`workers`.  Make a plan first, and run a smoke test of the reference:

```r
plan_sweep(my, methods = "reference", root = "myproject/refs",
           site = "local", workers = 4)
run_sweep(my, methods = "reference", smoke = TRUE, root = "myproject/refs",
          site = "local", workers = 2)
```

The method sweep (`S = 4000`) and the reference sweep (`S = 16000`)
write to different sweep directories.  They can use one results root
without a tag, in either order.

Then build the audit:

```r
a <- build_audit(my, root = "myproject/refs", out = "myproject/audit",
                 S = 4000, ref_S = 16000)
a                        # status, rows, files written
tab <- as.data.frame(a)  # the audit table
summary(a)               # scored and skipped cells
```

- One row of the table is one (cell, method) at the method `S`.
- `tot_bias`, `tot_sd`, `tot_rmse` and `tot_mcse` are about the cell
  total of the elpd over the reps; `pct_flagged`, `verdict` and
  `diag_OK` are about the diagnostics.  `AUDIT.md` gives the rules.
- `build_audit()` writes `audit_table.rds` and `audit_report.md` to
  `out`.
- A cell that declares no reference (`reference = NULL`) and that you
  request gets the audit without a reference: `res$noref`,
  `audit_noref_table.rds` and the report section "Audit without a
  reference".  Each row has `elpd` (the mean over the reps of the cell
  total), `elpd_se`, `tot_sd`, and the MCSE and diagnostic columns.
  It also has the method's own `tot_bias_pred` and `rmse_pred`.
  `diff` and `diff_se` give the difference to a base method.  The base
  method is the method of the cell with the highest expected accuracy
  (`cvbridge_mm` first, `psis` last; `AUDIT.md`).  A large `diff`
  shows that one of the two methods is biased; it does not show which
  one.  The rows have no realized bias, RMSE, verdict or `diag_OK`.
- For a cell with a reference but without reference output at
  `ref_S`, the audit uses the method arm instead (the `ref` column
  shows this).  A cell can have a missing or unusable reference value,
  for example when the reference method has not run yet.  The audit
  reports such a cell without a reference and sets `declared_ref`; the
  status is 2.

For a fast test of the steps, use a small `S` and few reps, for example
the reference at `iter_sampling = 250` (`S = 1000`) and the methods
at `iter_sampling = 100` (`S = 400`), both with `reps = 2` and
`allow_reduced_reps = TRUE`.  Then call
`build_audit(my, ..., S = 400, ref_S = 1000)`.  Such numbers test the
steps only; they are not results.

## 12. Batch runs and the scripts

All calls above also work in batch:

- `Rscript -e '...'` or your own R script, as in section 10;
- in `tmux` or `screen` on a machine that stays on, so that the
  master continues after you log out;
- as a SLURM job (mode 1 of section 10).

The scripts in `exec/` call the same functions.  Run them from the
loobench directory:

```sh
Rscript exec/check_cell.R --cells-file /path/to/myproject/cells.R --cell cars_lm --fit
Rscript exec/run_sweep.R --cells-file /path/to/myproject/cells.R --models cars_lm \
  --methods headline --root /path/to/myproject/refs --site local --workers 4 --test
Rscript exec/build_audit.R --cells-file /path/to/myproject/cells.R --cells cars_lm \
  --root /path/to/myproject/refs --out /path/to/myproject/audit
```

- `--help` prints the flags of each script.
- `check_cell.R`: `--fit` runs the compile and short-fit steps; `--S`
  is the draw count of the short fits (default 200).
- `run_sweep.R`: `--test` is the smoke test; `--S` sets the draw count
  with the chains of the cell; `--dry-run` writes the plan and the
  sweep manifest to a temporary directory.
- Exit status of `run_sweep.R`: 0 complete, 1 failed, 2 partial (run
  the same command again to resume).
- Exit status of `check_cell.R`: 0 all checks passed, 1 a check
  failed, 2 usage error.

## 13. Troubleshooting

| message or symptom | cause and fix |
|---|---|
| `group_col ... must use every value 1 to G` | Class `stan`, LOGO: number the groups 1 to G without gaps (section 5.2). |
| `resolve_brms_family: brms does not know the family` | Use a brms family name (`?brms::brmsfamily`). |
| `log_lik from the generated quantities: ...` | The base program is not brms code of the supported form (section 4); the message gives the reason. |
| `the mixture program ... declares no log_lik in its generated quantities` | On the generated-quantities path, emit `vector[N] log_lik` in the generated quantities of the mixture program. |
| `brms J_1 is not the fold order` | Make the grouping column a character vector (section 5.2). |
| `has no mixture term of the form log_sum_exp(-<v>)` | Write the mixture term exactly as in section 5.4. |
| `programs$mixis is declared, but ...` | Remove `mixis_mode` from `adapter_opts`. |
| `programs$int is declared, but integration is empty` | Set `integration` (section 5.5). |
| `... is now ...` | Use the field or role name that the message gives (section 6). |
| `unknown method id(s)` | Correct the id; the message suggests the nearest id. `method_ids()` lists the ids. |
| `is a derived audit row, not a method` | Run `brute_mm`; it writes the columns. |
| a method is not in `"headline"` | The method table of `check_cell()` gives the reason (section 7), for example a missing program. |
| `zero weight` fails in `check_cell(fit = TRUE)` | The likelihood uses `~`, or the weights are not in the likelihood (section 5.3). |
| `machine looks like a cluster login node` | Give `site` (section 10). |
| `already holds output made with other sampler settings` | Use another `tag`, or the sampler settings of the existing output. |
| `would resume with another commit of a development checkout` | Another commit of `posterior` or `iwmm` made the existing output.  Use another `tag`. |
| `would get two column sets` | The directory holds per-rep files of another method set.  Use another `tag`. |
| reps fewer than 100 stop | Give `allow_reduced_reps = TRUE`. |
| a compile fails on a daemon | Run `check_cell(my, fit = TRUE)` on the same machine first.  The daemon output has the compiler messages (master output in mode 1 of section 10). |
| a daemon runs out of memory | Give fewer `workers`, or more memory per daemon (`resources$mem`). |
| the audit skips a cell | No method output at `S` (the log line gives the reason). A cell without a reference, or with a missing reference value, gets the section without a reference (section 11). |
