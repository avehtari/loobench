# loobench

Benchmark of cross-validation estimators for Bayesian leave-one-out
(LOO) and leave-one-group-out (LOGO) cross-validation.

This R package includes the code for the benchmarks in the paper 
 - Aki Vehtari and Florence Bockting (2026). When can we trust Bayesian
   cross-validation computation? Diagnostics and new methods.
   [arXiv preprint arXiv:2611.41286](https://doi.org/10.48550/arXiv.2611.41286).

See also [the online appendix notebook](https://users.aalto.fi/~ave/casestudies/cv_diagnostics/cv_diagnostics.html)

## What loobench is

`loobench` is an R package that compares estimators of the expected
log predictive density (elpd) for LOO and LOGO cross-validation.  The
estimators include PSIS-LOO, moment matching, mixture importance
sampling, brute-force refits, bridge sampling and integrated variants.
A cell is one model with one data set.  A rep is one independent
replication of the whole cell, with new MCMC seeds for every fit.  For
each cell, a sweep runs each estimator on many reps.  The audit
compares each estimator with the reference estimator of the cell.  It
writes one table with bias, SD, MCSE and diagnostic correctness per
(cell, S, method).

| registry          | file                   | content                                       |
|-------------------|------------------------|-----------------------------------------------|
| `MODEL_REGISTRY`  | `R/registry_models.R`  | 27 cells: 8 brms LOO, 12 brms LOGO, 7 Stan LOO |
| `METHOD_REGISTRY` | `R/registry_methods.R` | 30 ids: 28 estimators, 1 composite, 1 derived |

- The built-in method families are `psis` (1 estimator), `mm` (1),
  `mixis` (2), `bridge` (2), `brute` (2) and `integrated` (20).
- The composite `cvbridge_mm` combines the columns of `cvbridge` and
  `cvbridge_mmall` with a rule when loobench assembles the per-rep
  file.
- The derived audit row `brute_mmraw` is `brute_mm` without the
  post-MM check.  The audit scores it from the columns that `brute_mm`
  writes.  `run_sweep()` does not run it.
- A method id has the form
  `<estimator>[_<variant>][_<rescue>][_<integration>]`, for example
  `psis_mm_int_an` or `cvbridge_marg` (`GLOSSARY.md`).  The cell gives
  the fold kind.
- 24 cells declare a reference method.  The three `verbagg_m*_group`
  cells declare none, so the audit does not score them.
- List the ids in R with `registry_ids()`, `method_ids("estimator")`,
  `method_ids("composite")` and `method_ids("derived")`.
- loobench reads a result file that uses the other ids of the id map
  under the current ids (`method_id_map()`, `GLOSSARY.md` §6).

## Documentation

| document | content |
|---|---|
| `USER_GUIDE.md` | run loobench on your own model: files, cells file, check, sweep, audit |
| `METHODS.md` | every estimator: definition, MCSE, diagnostics, composite rules |
| `REFERENCES.md` | reference per cell, canonical S, reference accuracy and drift |
| `AUDIT.md` | per-rep aggregation, `%flag` rules, verdict rules, `diag_OK` |
| `GLOSSARY.md` | terms, per-fold column names, audit columns, settings |
| `DATA_SOURCES.md` | first publication or origin of the data set of each cell |
| `MODELS_METHODS_MATRIX.md` | which methods each cell supports and the audit scores |

## Install

`loobench` is an R package.  `DESCRIPTION` lists the dependencies:

- Imports: `brms`, `cmdstanr`, `jsonlite`, `loo`, `matrixStats`,
  `mirai`, `posterior`.
- Suggests: `devtools`, `iwmm`, `testthat` (>= 3.0.0), `withr`.
- Remotes: `stan-dev/cmdstanr` and `topipa/iwmm`.
- System requirement: CmdStan.  Install it with
  `cmdstanr::install_cmdstan()`.

The bridge methods use the package's own code (the Meng-Wong
iteration of `R/est_bridge.R` and the normal-proposal bridge of
`R/bridge_normal.R`); they need no `bridgesampling`.

The method `brute_mm` needs `iwmm` (`topipa/iwmm` on GitHub).  Keep a
source checkout of it at `IWMM_DIR` (see "Settings").  The sweeps use iwmm commit `e53ea0f`:
topipa/iwmm main `f005221` plus the two fixes of the split step in the
pull requests topipa/iwmm#20 and topipa/iwmm#21.  Each
`_sweep_manifest.json` records the commit of every checkout in
`dev_deps`.  On a copy of a checkout without `.git`, that commit comes
from the first line of the stamp file `.lb_source_sha` in the copy.

Work from a source checkout.  In R, start in the repository root and
load the package with `devtools::load_all(".")`.  The scripts in
`exec/` load it with `devtools::load_all(".", quiet = TRUE)` and then
call `lb_load_dev_deps()`.  That function loads the source checkouts of
`posterior` and `iwmm` from `POSTERIOR_DIR` and `IWMM_DIR`.  It skips
a variable that is not set and a directory that does not exist, and
then uses the installed package.  Run all commands from the repository
root.  R reads the file `.Renviron` of the working directory at start.
A `.Renviron` in the repository root sets the two variables for every R
process of the package (masters, job scripts and daemons).  A value in
`.Renviron` replaces the value of the shell.  To keep a value that the
shell sets, write `POSTERIOR_DIR=${POSTERIOR_DIR-/path/to/posterior}`.

## Data sources

The data files in `inst/extdata/` come from these sources.  The
model-specific files are prepared versions of the original data.
`DATA_SOURCES.md` gives the first publication of each data set.

| files | source |
|---|---|
| `sleep_brms`, `sleep_t_brms` | `lme4::sleepstudy` (Belenky et al. 2003) |
| `roaches_*`, `roachdata.csv`, `phase2a` | `rstanarm::roaches` (Gelman and Hill 2007) |
| `verbagg_*` | `lme4::VerbAgg` |
| `gcse_n_brms`, `gcse_bb_brms` | `mlmRev::Gcsemv` |
| `bangladesh_brms` | `rethinking::bangladesh` |
| `student_r2d2_brms` | UCI Student Performance (Cortez and Silva 2008), CC BY 4.0 |
| `voice_brms` | UCI LSVT Voice Rehabilitation (Tsanas et al. 2014), CC BY 4.0 |
| `pupil_brms`, `pupil_sigma_brms` | `bcogsci::df_pupil_complete` |
| `nabiximols_brms` | Lintzeris et al. (2019) clinical trial; data: Lintzeris et al. (2020), shared with permission |
| `Mh_*`, `Mtbh_*`, `Mth_*`, `lsat_*`, `mcycle_gp-accel_gp` | posteriordb |
| `exp3_fixed_data`, `phase3` | simulated (Paananen et al. 2021, experiment 3) |

## Layout

| path                    | content                                                        |
|-------------------------|----------------------------------------------------------------|
| `R/adapter*.R`          | one adapter per model class (`brms`, `stan`) and integrated fits |
| `R/sweep.R`             | `run_sweep()` and `plan_sweep()`; body in `R/sweep_*.R`        |
| `R/audit_build.R`       | `build_audit()`                                                |
| `R/check_cell.R`        | `check_cell()`                                                 |
| `R/registry_user.R`     | cells outside the package: `read_cells()`                      |
| `R/registry_user_methods.R` | methods outside the package: `read_methods()`              |
| `R/fit.R`, `R/worker.R` | model fitting and the one worker, `run_task()`                 |
| `R/est_*.R`             | the estimator modules, one per method family                   |
| `R/registry_*.R`        | `MODEL_REGISTRY` and `METHOD_REGISTRY`                         |
| `R/master.R`, `R/cluster.R` | task dispatch and the SLURM / local daemon setup           |
| `R/audit.R`, `R/audit_report.R` | the audit table and the markdown report                |
| `R/config.R`, `R/io.R`  | settings (`lb_config()`) and output paths                      |
| `R/id_alias.R`          | the read-time id map (`GLOSSARY.md` §6)                        |
| `exec/`                 | command-line scripts and the tmux launchers                    |
| `inst/stan/`            | Stan programs and `.stanfunctions` include files               |
| `inst/extdata/`         | cell data (`.rds`, `.csv`)                                     |
| `inst/manifest/`        | asset and sweep tables, the id map tables, and their README    |
| `Makefile`, `mk/*.mk`   | deploy, test, smoke-test, sweep and audit targets              |
| `tests/testthat/`       | unit tests                                                     |

`make help` lists every Makefile target with a one-line description.

## Add a cell

A cell is one `model_entry()` in `MODEL_REGISTRY`
(`R/registry_models.R`).  `?model_entry` documents every field.

1. Put the cell data in `inst/extdata/`.
   - `class = "brms"`: an `.rds` list with `$data` (a data frame),
     `$formula`, `$prior`, and `$family` or `$family_name`.  A family
     in `brms_log_lik_fun()` (`R/adapter_brms.R`) uses the R
     log-likelihood.  Any other brms family uses `log_lik` in the
     generated quantities of a copy of the base program (USER_GUIDE.md
     section 4).
   - `class = "stan"`: an `.rds` Stan data list that contains a
     `weights` vector of length `N`.
2. Put the base Stan program in `inst/stan/`.  A fold sets the weight
   of each held-out observation to 0, so the program must use a weights
   vector in the likelihood.  The Stan cells declare
   `vector<lower=0>[N] weights`, use
   `target += dot_product(weights, log_lik_vec)` and return `log_lik`
   in generated quantities.
3. Add optional Stan programs in `programs`, named by role
   (`METHOD_PROGRAM_ROLES`):
   - `mixis`: the mixture program of the MixIS methods.  With it,
     `adapter_opts$mixis_mode` defaults to `"separate_stan"`.
   - `int`: the integrate-loo program (generated quantities only) of
     the `*_int_<m>` methods.  A cell with it must declare
     `integration`; a LOO cell declares one mode.
   - `isc`: the ISC shell of the `*_la_isc` methods (`psis_int_la_isc`,
     `psis_mm_int_la_isc`, `brute_int_la_isc`, `mixis_int_la_isc`,
     `mixis_bal_int_la_isc`).
   - `marg`: a fitted marginal model (`psis_marg` on a LOO cell;
     `brute_marg`, `mlbridge_marg`, `cvbridge_marg` on a LOGO cell).

   A method that needs a role runs only on a cell that declares it.
4. Add the entry.  Example, an existing LOGO cell:

   ```r
   sleep_group = model_entry(
     id = "sleep_group", class = "brms", fold_kind = "logo",
     family = "gaussian", group_col = "Subject",
     data = "extdata/sleep_brms.rds", stan = "stan/sleep_brms_w.stan",
     integration = "an",
     programs = list(mixis = "stan/sleep_group_wm.stan",
                     int   = "stan/sleep_brms_integrate_loo.stan"),
     resources = RESOURCES_DEFAULT,
     reference = ref_entry("cvbridge_mm"),
     notes = "sleep LOGO; 18 subjects = 18 folds."
   ),
   ```

   - `fold_kind = "logo"` needs `group_col`.
   - `reference = ref_entry(<method id>)` sets the reference method at
     S = 16000.  Use `reference = NULL` when the cell has no reference.
   - `methods_supported` is `"all"` or a vector of method ids.
   - `resources` is a list with `mem`, `time` and `cpus`: the memory,
     wall time and cores of one daemon, also for a local run.  Use one
     of `RESOURCES_SMALL` (16G, 6 h, 2 cores), `RESOURCES_DEFAULT`
     (16G, 12 h, 4 cores) and `RESOURCES_LARGE` (32G, 12 h, 4 cores),
     or a list of your own.
   - A renamed field or role name stops with a message that gives the
     current name (`GLOSSARY.md` §6).
   - `sampling` overrides `SAMPLING_DEFAULTS`; `adapter_opts` holds
     the cell-specific options that the adapters read.
5. Add a row for each new file to `inst/manifest/data_files.csv` and
   `inst/manifest/stan_files.csv`.  `tests/testthat/test-registry.R`
   checks that each registry file has a row.  The same test file
   checks the cell counts per class and fold kind; update these counts.
6. Run the registry tests, then the full suite:

   ```sh
   Rscript -e 'devtools::load_all(".", quiet = TRUE)
     testthat::test_dir("tests/testthat", filter = "registry")'
   make test
   ```

7. Check the cell (next subsection).
8. Run a smoke test of the new cell (next section) before a full sweep.

### Check a cell

`check_cell()` checks a cell before its first sweep. The result prints
one line for each check, with the fix for each failure:

```r
r <- check_cell("sleep_group")              # compiles and fits nothing
r <- check_cell("sleep_group", fit = TRUE)  # also compiles and runs short fits
r$ok; r$checks; r$methods
```

- With `fit = FALSE` (the default) it checks the registry entry, the
  files, the data and the declarations of the Stan programs, and
  returns the method table (which methods can run on the cell, and
  why not).
- With `fit = TRUE` it also compiles every program and runs short fits
  (cmdstanr arguments `chains = 4`, `iter_warmup = 200`,
  `iter_sampling = 50` by default, so S = 200 draws). It checks that:
  - a zero weight removes exactly the fold's log-likelihood;
  - the mixture program with `mixis = 0` has the target of the base
    program;
  - its `mixis = 1` term is `log_sum_exp(-log_lik)` over the folds;
  - the balanced patch weights fold `j` with `alpha_j`;
  - the integrate-loo program gives one finite value per fold.

  Run it on a machine where Stan models compile in reasonable time.
- From the command line, `exec/check_cell.R` calls the same function
  (`--cell a,b`, `--cells-file F`, `--fit`, `--S N`; exit status 0 all
  passed, 1 a check failed, 2 usage error).  With `--fit`, run it as a
  SLURM job on a cluster.

A cell can also be outside the package, in a cells file: an R file
that assigns a list of `model_entry()` results to `cells`. Read it in R
with `my <- read_cells("cells.R")` and pass the entries as the cell
argument, for example `check_cell(my$mymodel)`; the scripts take
`--cells-file` (`run_sweep.R`, `build_audit.R`, `check_cell.R`). File
paths in its entries are absolute or relative to the cells file. Such
a cell needs no file in `inst/`, no registry edit, no manifest row and
no test change; only the content rules of steps 1 to 3 apply.

## Add a method

A user method is one `method_entry()` outside the registry, in a
methods file: an R file that assigns a list of `method_entry()`
results to `methods`.  It needs no edit of the package and no registry
entry.  `?read_methods` and `?method_entry` document every field and
every rule; `USER_GUIDE.md` section 14 explains the example file.

1. Write the `estimate` function.  Its arguments are the estimator
   contract `(ad, spec, full, fold, config, rep_id, sampling, memo)`.
   It returns a named list of scalars whose names are exactly the
   `columns` of the entry, in that order.  The methods file calls the
   base R functions, `method_entry()` and the estimator helpers
   (`USER_GUIDE.md` section 14.3), and any other package with
   `pkg::fun`.
2. Name every column after the method id.  `elpd_<id>` and
   `mcse_<id>` are required, and `k_<id>` is the usual diagnostic.
   Each column is `<prefix><id>` or `<prefix><id>_<suffix>`, with a
   prefix of `METHOD_COLUMN_PREFIXES`.  An id starts with a letter and
   has only letters, digits and `_`.  It must differ from every
   built-in method id, every selection keyword (`"headline"`,
   `"reference"`) and every old id of `method_id_map()`.
3. Add the entry.  Example, `inst/examples/methods/is_raw.R`, raw
   importance sampling of the fold without Pareto smoothing:

   ```r
   methods <- list(
     method_entry(
       id = "is_raw",
       estimate = est_is_raw,
       columns = c("elpd_is_raw", "mcse_is_raw", "k_is_raw"),
       needs = "log_lik",
       cost = "fast",
       description = "Raw importance sampling of the fold, no Pareto smoothing")
   )
   ```

   The same file defines `est_is_raw()`, which calls
   `fold_log_lik(ad, spec, full, fold, memo)` for the per-draw
   log-likelihood of the fold and returns the three columns.
4. Read the file, check the cell, then run the smoke test, the sweep
   and the audit:

   ```r
   my_methods <- read_methods(system.file("examples/methods/is_raw.R",
                                          package = "loobench"))
   check_cell("sleep", methods = my_methods)   # one method-table row per entry
   run_sweep("sleep", methods = my_methods, smoke = TRUE, workers = 2)
   run_sweep("sleep", methods = my_methods, tag = "is_raw", workers = 4)
   build_audit(cells = "sleep", methods = my_methods)
   ```

Rules for a user method:

- `methods` of `run_sweep()`, `plan_sweep()` and `build_audit()` takes
  a `read_methods()` result, one entry, or a list of ids and entries,
  for example `list("psis", my_methods$is_raw)`.
- `check_cell()` takes entries only, because its method table already
  lists every built-in estimator.
- Give the sweep its own `tag`, in the results root of the built-in
  arms of the cell.  The audit then scores the method together with
  the built-in methods, against the same reference of the cell.
- The scripts read the file with `--methods-file F`
  (`exec/run_sweep.R`, `exec/build_audit.R`, `exec/check_cell.R`).
  The flag registers the methods; `--methods` names the id of each
  method that the sweep runs.
- The sweep manifest records, for each user method, the definition,
  the methods file and an md5 of the definition.  A launch into a sweep
  directory stops before it writes anything in the three cases of
  `USER_GUIDE.md` section 14.6.  Use a new `tag` for a new definition.
- A user method is an estimator, or a derived audit row of one
  (`kind = "derived"`, `USER_GUIDE.md` section 14.2); a composite is
  built-in only.  The keyword `"headline"` does not select a user
  method, so `methods` must name it.  A queue row of
  `exec/run_queue.R` names built-in ids only.
- The audit row of a user method has no bias predictor, and its
  cell-total MCSE is the root sum of squares of the per-fold MCSEs,
  unless the entry names a `mcse_total` column that holds a cell-total
  MCSE per rep (`USER_GUIDE.md` section 14.5).

## Run a sweep

`run_sweep()` runs a sweep from R.  It resolves cells and methods,
dispatches the tasks to `mirai` daemons and assembles one per-rep file
for each rep.  `plan_sweep()` takes the same arguments and shows what
`run_sweep()` would run: cells, fold counts, methods, S, tasks and
SLURM sizing.  It writes nothing and fits nothing.

```r
plan_sweep("sleep", methods = "headline")
res <- run_sweep("sleep", methods = "headline", smoke = TRUE)  # smoke test
res <- run_sweep("sleep", methods = "headline", workers = 4)
res$status          # "complete", "partial" or "failed"
as.data.frame(res)  # reps done and output directory per cell
```

- `cells` takes built-in ids, `model_entry()` objects, or the list
  from `read_cells()`.
- `methods` takes method ids, `"headline"` (every estimator with
  `headline = TRUE` that is valid on the cell), `"reference"` (the
  reference method of the cell, at its reference S of 16000),
  `method_entry()` objects and the list from `read_methods()`
  (previous section).
- The sampler arguments are those of cmdstanr `$sample()`: `chains`
  (default 4), `iter_warmup` (1000), `iter_sampling` (1000),
  `adapt_delta`, `max_treedepth`, `sig_figs`, and other arguments
  through `...` (for example `metric = "dense_e"`).  An argument that
  you do not give keeps the value of the cell.  The draw count is
  `S = chains * iter_sampling`.
- The sweep manifest records the sampler settings.  A resume into a
  directory that holds output of other sampler settings stops.  Give
  each sampler setting its own `tag`.
- `reps` defaults to 100.  Fewer reps need `allow_reduced_reps = TRUE`.
- `smoke = TRUE` runs 1 rep at S = 400, only the first fold batch,
  and checks the output columns.
- `site = "local"` (the default) runs the daemons on this machine.
  `workers` sets their number; the default is the task count, up to
  150.  With a SLURM site, the master submits the daemons as SLURM
  jobs (next subsection).  Give a site entry, `site =
  read_site("site.R")` (`USER_GUIDE.md` section 10.1), or the name of
  a site file in `LOOBENCH_SITE_DIR`.
- `run_sweep()` returns when the dispatch ends.  It skips the reps that
  are on disk, so the same call resumes a sweep.
- The daemons load the package from the same source checkout as the
  R session.
- `?run_sweep` documents every argument.

Run a smoke test (`smoke = TRUE`) before every full sweep.

### From the command line

`exec/run_sweep.R` calls the same planner and the same body.

```sh
Rscript exec/run_sweep.R --models <ids|all> --methods <ids|headline|reference> \
  --S 4000 --reps 100 [--tag <suffix>] [--root refs_loobench] [--site <name>|local | --site-file F] \
  [--workers N] [--time HH:MM:SS] [--mem 8G] [--cpus 4] [--job-name J] [--test] [--dry-run] \
  [--cells-file F] [--methods-file F]
```

| `run_sweep()` argument         | `exec/run_sweep.R` flag                   |
|--------------------------------|-------------------------------------------|
| `cells`                        | `--models a,b`, `--cells-file F`          |
| `methods`                      | `--methods a,b`, `--methods-file F`       |
| `chains * iter_sampling`       | `--S` (with the chains of the cell)       |
| `smoke = TRUE`                 | `--test` (also gives `--site local`)      |
| `dry_run = TRUE`               | `--dry-run`                               |
| `allow_reduced_reps = TRUE`    | `--allow-reduced-reps`                    |
| other arguments                | same name with `--`, `-` for `_`          |

- `chains`, `iter_warmup`, `iter_sampling`, `adapt_delta`,
  `max_treedepth` and `...` have no flag.
- `--dry-run` prints the plan and writes the sweep manifest to a
  temporary directory.
- `Rscript exec/run_sweep.R --help` prints all flags.  Exit status: 0
  complete, 1 failed, 2 partial (run the same command again to resume).

```sh
Rscript exec/run_sweep.R --models sleep --methods psis --test
Rscript exec/run_sweep.R --models sleep --methods headline --site local --workers 4
```

### On a SLURM cluster

A SLURM site defines how a daemon job starts on one cluster: the
`#SBATCH` account and partition, the shell lines that make R and
CmdStan available, the R library and the CmdStan path.  Write it as a
site file, an R file that assigns a `site_entry()` result to `site`.
`inst/examples/site_slurm.R` is an example; `?site_entry` and
`USER_GUIDE.md` section 10.1 give the fields.  Give the site to a sweep
in one of these ways:

- `site = read_site("site.R")` in R, `--site-file site.R` on the
  command line;
- put the file as `<name>.R` in the directory `LOOBENCH_SITE_DIR`, then
  give `site = "<name>"` (`--site <name>`).

A sweep runs on a cluster in one of two modes.

1. Master on the login node, daemons as SLURM jobs.  Give the site of
   the cluster.  The R session is the master: it submits the daemons
   and must keep running until the sweep ends.  Run it in a detached
   tmux session on the login node, for example
   `Rscript -e 'devtools::load_all("."); run_sweep(...)'`.  The
   compute nodes must reach the login node over TCP.
2. Master and daemons in one allocation.  The job runs the master with
   local daemons (`--site local`), each with 4 cores.  Use this mode
   where the cluster limits the number of jobs per user.
   `sweep_job_script(site, sweep_args, workers, mem, time, file =)`
   writes the job script from a site: it asks for `4 * workers + 1`
   cores (one for the master) and runs `exec/run_sweep.R` with the
   sweep flags (`USER_GUIDE.md` section 10).  Submit it with
   `sbatch --parsable`.

For mode 1, `exec/run_sweep_launch.sh` starts the master in a detached
tmux session on the login node, so the master continues when the SSH
connection closes:

```sh
exec/run_sweep_launch.sh lb_sleep -- --models sleep --methods headline --S 4000 --reps 100
exec/run_sweep_launch.sh kill lb_sleep --confirm
```

The launcher stops when another master runs on an overlapping cell.
It reads these environment variables:

| variable               | use                                                       |
|------------------------|-----------------------------------------------------------|
| `LOOBENCH_SHELL_SETUP` | shell code that makes `Rscript` available, for example `source /etc/profile; module load r` |
| `LOOBENCH_SITE`, `LOOBENCH_SITE_FILE` | the site, when the arguments give none     |
| `LOOBENCH_PRECHECK`    | optional command, run as `$LOOBENCH_PRECHECK check run_sweep` before a launch |
| `LOOBENCH_SKIP_SLURM_CHECK` | `1` starts the launcher on a machine without `sbatch` |

If the file `exec/launch_env.sh` of the package tree (or the file in
`LOOBENCH_LAUNCH_ENV`) exists, the launcher sources it first.  Copy
`inst/examples/launch_env.sh` to `exec/launch_env.sh` and set the
values for your cluster.  `exec/run_queue_launch.sh` starts the sweep
queue (`exec/run_queue.R`) in the same way.

The package has no make target that copies the tree to a cluster.  To
add one, put a make file in `mk/`; the `Makefile` includes every
`mk/*.mk` file.

In mode 1 each SLURM daemon writes its stdout and stderr to
`logs/daemons/<job-name>/<jobid>.out` below the package root
(`LOOBENCH_DAEMON_LOG_DIR`).  The master log gives one line for each
failed task try, with the first 200 characters of the error.  The
daemon log has the full output, for example the compiler messages of
a failed Stan compile.  Find the job id of a task with `sacct`, or
search the directory with `grep -l`.  The logs of a large sweep use
up to about 700 MB.  On a cluster with a small home quota, set
`LOOBENCH_DAEMON_LOG_DIR` to a directory on the scratch file system;
then the logs do not count against the home quota.  They use one inode
for each daemon job.  A relative value is relative to the package
root.  The launchers pass the variable to the tmux session.
In mode 2, and with `--site local`, the daemons write to the master's
output instead, so the sbatch log holds both.

### Output

The results root is `REFS_ROOT` (default `refs_loobench`), or
`--root`.  Each (cell, S, tag) has one sweep directory:

```
<root>/<cell>/S<S>[_<tag>]/_sweep_manifest.json
<root>/<cell>/S<S>[_<tag>]/<cell>_rep<NNN>.rds
```

`_sweep_manifest.json` records the resolved arguments, the git SHA and
the method settings that change the values (`method_settings`; today
the moment-matching tail rule, `METHODS.md` §4).  A launch that would
resume a directory with another sampler setting, another method
setting or another definition of a user method stops before it writes.
The sweep deletes the checkpoint directory of each rep when it
assembles the per-rep file, unless you give `--keep-ckpts`.  With
`--keep-draws` the sweep also keeps the per-draw held-out
log-likelihood of every fold in one draws sidecar per rep
(`<cell>_rep<NNN>_draws.rds`, `R/draws.R`).  Where `brute` or an
integrated method runs, the sidecar also keeps its per-draw input.  It
needs `8 S n_folds` bytes per rep for each stored matrix: one for the
full fit, one more for `brute`, for each integration mode of
`psis_int_<mode>` and for each integrated brute-force method.

## Build the audit

`build_audit()` builds the audit from R.  It calls `audit_table()` and
`audit_report_md()`, and with `drift = TRUE` also `reference_drift()`.

```r
a <- build_audit(root = "refs_loobench", drift = TRUE)
a                   # status, row count, files written
tab <- as.data.frame(a)   # the audit table
summary(a)          # scored and skipped cells
```

- `cells = NULL` (the default) scores every built-in cell that
  declares a reference.  Give ids, `model_entry()` objects or the list
  from `read_cells()` to score other cells.  A cell without a
  reference is skipped.
- `S` is the method draw count (default 4000); `ref_S` is the
  reference draw count (default 16000).
- `dry_run = TRUE` builds the table and writes it to a temporary
  directory.
- `?build_audit` documents every argument.

`exec/build_audit.R` calls `build_audit()`.  Its flags have the
argument names with `--` and `-` for `_`:

```sh
Rscript exec/build_audit.R [--root DIR] [--out DIR] [--cells a,b] [--cells-file F] \
  [--methods a,b] [--methods-file F] [--S 4000] [--ref-S 16000] [--drift] [--md FILE] \
  [--dry-run] [--quiet]
```

It writes these files to `out` (default: the root):

| file                        | content                                             |
|-----------------------------|-----------------------------------------------------|
| `audit_table.rds`           | the audit table                                     |
| `audit_report.md`           | the table as a markdown report, LOO and LOGO        |
| `reference_drift_table.rds` | with `--drift`: reference SD at S = 4000 vs 16000   |

Exit status: 0 when every requested cell has rows, 2 when the audit
skips a cell, 1 when the table is empty.

| target                     | action                                                      |
|----------------------------|-------------------------------------------------------------|
| `make audit-table`         | build the audit on this machine from `ROOT` into `OUT`      |
| `make audit-table-show`    | print `$(OUT)/audit_report.md`                              |
| `make audit-table-help`    | print the flags of `exec/build_audit.R`                     |

The audit targets take `ROOT`, `OUT`, `S`, `CELLS_AUDIT`,
`METHODS_AUDIT`, `MD`, `DRIFT=1` and `DRY=1`.  When the results are
on a cluster, run `exec/build_audit.R` there as one SLURM job (the
build reads thousands of per-rep files) and copy the three files back.

One row of `audit_table.rds` is one (cell, method) at one method S.
It names the reference that the audit scored the row against (`ref`, as
`<method id>@S<S>`, and `ref_S`).  It gives the bias, SD, standard
error and RMSE of the cell-total elpd over the reps (`tot_bias`,
`tot_sd`, `tot_se`, `tot_rmse`), and the mean MCSE (`tot_mcse`).  It
also gives the percentage of flagged folds (`pct_flagged`), a
`verdict` (`OK`, `high-sd`, `borderline`, `BAD`) and `diag_OK`.
`diag_OK` tells whether the diagnostics flagged a bad estimate; `NO`
means no flag and `abs(bias) >= 2`.  `?audit_table` and `?verdict`
give the rules.

## Use the audit downstream

A downstream analysis or notebook reads `audit_table.rds`, and
`reference_drift_table.rds` when it needs the drift, from one audit
directory with `readRDS()`.  The table has a `provenance`
attribute with the results root, the build time and the arguments.
Copy the audit directory as a whole.

## Tests

```sh
make test
```

`make test` loads the package with `devtools::load_all()` and runs
`testthat::test_dir("tests/testthat", reporter = "summary")`.
`make audit-table-test` runs only the audit tests.

## Settings

`lb_config()` (`R/config.R`) reads these environment variables:

| variable             | default                           | use                          |
|----------------------|-----------------------------------|------------------------------|
| `REFS_ROOT`          | `refs_loobench`                   | the results root             |
| `LOOBENCH_SITE`      | `local`                           | `local` or a built-in site   |
| `LOOBENCH_SITE_FILE` | empty                             | a site file (`read_site()`) |
| `LOOBENCH_SITE_DIR`  | empty                             | a directory of site files `<name>.R` (built-in sites) |
| `POSTERIOR_DIR`      | empty (installed `posterior`)     | `posterior` source checkout  |
| `IWMM_DIR`           | empty (installed `iwmm`)          | `iwmm` source checkout       |
| `LOOBENCH_PROTECTED_ROOTS` | empty                       | `:`-separated directories that loobench never writes into |
| `LOOBENCH_DAEMON_LOG_DIR`  | `logs/daemons`              | SLURM daemon logs; `""` turns them off |

`exec/run_sweep.R` takes the site from `--site` or `--site-file`
(not both).  Without them it uses `LOOBENCH_SITE_FILE` or
`LOOBENCH_SITE` (both set is an error), else `local`.  `--test` uses
`local` unless you give a site flag.  A local sweep can have no chosen
site: no site flag and no site variable (in R, no `site =`).  On a
machine that looks like a cluster login node, such a sweep stops
before it writes anything.  A machine looks like a login node when
`sbatch` is on the PATH and the process is not inside a SLURM job.
Give `--site local` (`site = "local"`) to run there on purpose.
`exec/run_sweep_launch.sh` (the tmux launcher) passes a site to the
sweep.  It takes the first of: the `--site` or `--site-file` in its
arguments, `LOOBENCH_SITE_FILE` as an absolute `--site-file`, or
`LOOBENCH_SITE`.  If none is set, it stops.  The daemons
get the values of `lb_config()`, including `IWMM_DIR`, in their job
environment.
