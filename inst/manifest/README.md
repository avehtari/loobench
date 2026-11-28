# inst/manifest — the sweep and asset manifest

Last updated: 2026-10-14

The five CSV files are generated. Do not edit them by hand.

- `sweeps.csv`: one row per sweep (cell, method set, S).
- `stan_files.csv`: one row per Stan file that a cell uses.
- `data_files.csv`: one row per data file that a cell uses.
- `method_id_map.csv`: one row per old method id and its new id.
- `column_map.csv`: one row per old per-fold column name and its new
  name.

## `sweeps.csv` — one row per (cell, method set, S)

| column | meaning |
|---|---|
| `cell` | registry id (27 cells) |
| `class` | `brms` / `stan` (how the model is specified) |
| `fold_kind` | `loo` / `logo` |
| `methods` | `;`-separated method ids that one sweep runs |
| `tag` | short label of the method set; the `run_sweep.R --tag` value |
| `ij_mcse` | `TRUE` on the 24 IJ-MCSE rows; see below |
| `sig_figs` | CmdStan output precision of every fit of the row (`--sig-figs`); empty (`NA`) keeps the cell's value; see below |
| `S` | total post-warmup draws; 16000 for reference rows |
| `reps` | number of reps of the row (100) |
| `est_worker_h` | rough worker-hours of `reps` reps; see below |
| `role` | `reference` (the methods are scored against it) or `method` |
| `notes` | text for the human reader; no tool parses it |

Conventions:

- `methods` lists estimator ids only. The composite `cvbridge_mm` is
  not listed: it is computed from its components. The derived audit
  row `brute_mmraw` is not listed: `brute_mm` writes its columns.
- `cvbridge;cvbridge_mmall` at S = 16000 is the reference composite
  `cvbridge_mm`. `roaches_p` and `phase3` use plain `cvbridge` as the
  reference, and `phase2a` uses `cvbridge_mmall`. `roaches` uses
  `psis_marg`, `pupil_group` uses `mlbridge_marg` and
  `pupil_sigma_group` uses `cvbridge_marg`.
- `verbagg_m1_group`, `verbagg_m2_group` and `verbagg_m3_group` have no
  reference. The audit cannot score their method rows, so
  `exec/run_queue.R` skips these rows unless `--include-nondefault` is
  given.
- `exec/run_sweep.R --manifest-row K` reads row `K` (1-based). The row
  gives `--models`, `--methods`, `--S`, `--reps`, `--tag`, `--ij-mcse`
  and `--sig-figs`; a flag on the command line has priority over the
  row. A sweep with fewer reps than 100 needs
  `--reps N --allow-reduced-reps`.

### `tag` — one resume directory per method set

`resume_dir_for()` is `<root>/<cell>/S<S>[_<tag>]`. The fold checkpoints
in it are named per `(cell, rep, fold)`
(`<cell>_rep<NNN>_folds/fold<NNNN>.rds`). Two rows of one (cell, S)
without different tags would write the same checkpoint paths with
different columns, and the second sweep would resume from the files of
the first. The tag gives each method set its own sweep directory. The
triple `(cell, S, tag)` is unique in the file. `exec/run_queue.R`
passes the tag as `run_sweep.R --tag`.

A tag names a sweep directory, so a tag does not change when a method
id changes. Some tags therefore keep a short form that is not a method
id (`intloo`, `bfmm`, `cwam`).

Two checks apply when a sweep directory is reused. A per-rep file
counts as done only with `n_folds` rows and every `elpd_*` column of
the sweep's methods, so a file of another method set is computed
again. A per-rep file that lacks only a diagnostic column (a column
that the method declares but the file does not have) stays done.
`run_sweep.R` then stops before dispatch if the launch would add reps
next to it, because `load_sweep()` refuses a directory with two column
sets (`lb_mixed_schema_msg()`). Use a new tag, or move the existing
files out.

Fixed tags, set per row:

| tag | rows | rows that have it |
|---|---:|---|
| `pred` | 6 | predictor validation sweeps |
| `pmm` | 3 | `psis;psis_mm` on three PDB cells |
| `mm` | 15 | `psis;psis_mm` on the 15 LOO cells |
| `balp` | 5 | `mixis_bal` with the bias predictor on five LOGO cells |
| `intmm` | 1 | `psis_int_an;psis_mm_int_an` on `pupil_group` |
| `intloo` | 3 | `psis_int_<m>` on `sleep`, `sleep_t`, `nabiximols` |
| `cwam` | 1 | `roaches` `cvbridge;cvbridge_mmall` at S = 16000 |

Rule tags, for the other rows:

| tag | rows | rule |
|---|---:|---|
| `ref` | 26 | `role = reference` (has priority over every rule below) |
| `isc` | 6 | the methods include `psis_int_la_isc` (has priority over `fast`) |
| `bal` | 15 | `mixis_bal` alone |
| `bfmm` | 8 | `brute_mm` alone, or with `brute` |
| `bfint` | 3 | only `brute_int_*` or `brute_marg` methods |
| `mixint` | 4 | only `mixis_int_*` or `mixis_bal_int_*` methods |
| `bfmmi` | 2 | `brute_mm` with `brute_int_*` or `brute_marg` (one fold refit) |
| `ij` | 24 | `cvbridge` alone with `ij_mcse = TRUE` |
| `slow` | 24 | the method set includes `brute` or `brute_mm` |
| `fast` | 39 | only `psis*` / `mixis*` methods |
| 4-char hash | 0 | any other method set: a deterministic base-36 hash of the sorted method list |

The rules apply in the order of the table. Two precedence rules are
deliberate:

- `reference` has priority over every rule, so the reference row of a
  cell is `ref` for any method list.
- `isc` has priority over `fast`. The three `verbagg_m*` rows (the fast set plus
  `psis_int_la_isc`) are `isc`, because that method is the larger part
  of the cost of such a row (0.66 of 0.84 worker-h per rep) and the tag
  names the cost class.

The `cwam` row shares its (cell, S) with the `psis_marg` reference
row of `roaches`. Its tag is fixed, so its sweep directory does not
change when a method id changes.

### `ij_mcse` — the IJ-MCSE rows

24 rows run `cvbridge` with the covariance-aware IJ cell-total MCSE. The
method registry default is `cvbridge$config$ij_mcse = FALSE`, so a sweep
turns it on per launch:

- `exec/run_sweep.R --ij-mcse` sets `runtime$config$cvbridge$ij_mcse = TRUE`.
- `exec/run_sweep.R --manifest-row K` sets the same flag when row `K`
  has `ij_mcse = TRUE`.

Such a row runs ONE TASK PER REP. The IJ cell total sums a length-`S`
influence vector per fold before it squares the sum. A rep that is split
over several tasks gives a plausible number with no sign that it is
wrong. `R/worker.R::.lb_needs_all_folds()` is the predicate.
`R/master.R::.lb_batch_size()` builds the tasks with it (an explicit
`--batch-size` does not change it), and `run_task()` refuses a partial
fold set. Each rep writes the sidecar `<cell>_rep<NNN>_ij.rds` next to
its per-rep file; `run_sweep.R` counts the sidecars and reports
`ij_sidecars = n/reps`.

The column is the only source. The `notes` text `ij_mcse = TRUE` is for
the human reader. The column and the `ij` tag always agree.
`exec/run_queue.R` reads the column: it stops when the column is
absent, passes `--ij-mcse` on exactly these rows, plans them one task
per rep, and sizes their walltime from the per-rep wall time.

### `sig_figs` — the output precision of a row

One row has a value: `pupil_group` `intmm` (18). At the CmdStan default
of 8 significant digits, `unconstrain_draws()` fails on a Cholesky
correlation factor, which the moment matching of `psis_mm_int_an`
needs. The other rows are empty and keep the value of the cell.

A cell one of whose Stan programs declares a `cholesky_factor_corr`
parameter gets `sig_figs = 18` from the cell itself (`sampling_for()`),
so the column is not needed for that reason: `sleep`, `sleep_t`,
`sleep_group`, `sleep_t_group`, `gcse_n_group`, `pupil_group`,
`pupil_sigma_group`, `verbagg_group` and `bangladesh_group`.  Stan
checks every row of such a parameter for unit length when it reads
draws back, and 8 digits are not enough for that check.  The value
also sets the precision of the Pathfinder run whose draws become the
inits of the fit.

- `exec/run_sweep.R --manifest-row K` sets `--sig-figs` from the
  column; an explicit `--sig-figs` has priority. A manifest without the column
  gives no value.
- `exec/run_queue.R` passes `--sig-figs N` on the rows with a value, so
  the launch line shows it.
- The sweep manifest of a directory records the precision. A resume
  with another precision stops before it writes anything, so a row
  that was run with a value must keep it.

### `est_worker_h` — the queue's sizing input

A rough estimate of the worker-hours of `reps` reps of the row.
`exec/run_queue.R` uses it in two ways:

- It orders the queue by it (`--order cost-desc`), so the longest rows
  start first.
- It divides it by `reps` to get the per-rep wall time, and from that
  the per-fold wall time, the `--batch-size` and the `--time` of the row.

It is only an estimate. It ignores compile time, IO, the PSIS, bridge and
moment-matching arithmetic after the fits, and the SLURM queue wait. A
factor of two is normal.

Cost basis: measured single-fit wall times per (cell, fit kind, S). There
are three cost classes, chosen from the method ids of the row:

| class | methods | formula |
|---|---|---|
| fold refits | `cvbridge*`, `brute`, `brute_mm`, `*bridge_marg` | `n_folds × fit_loo × reps / 3600 × sS` |
| per rep | `psis_int_<m>`, `mixis_int_<m>`, `mixis_bal_int_<m>` on a LOO cell, `psis_marg` | `reps × per_rep_wall / 3600 × sS` |
| fast | all other methods | `reps × (fit_full + 2 × fit_mix) / 3600 × sS` |

- The pupil reference rows use the wall time of the marginal-model refit
  plus its bridge instead of `fit_loo`.
- A fold-refit row that also carries a mixture method adds
  `n_folds × fit_mix × reps / 3600 × sS`.
- A fast row with an integrated PSIS method adds the wall time of the
  integrated fit per rep.
- The measured per-rep wall times are: sleep 54 s, nabiximols 72 s,
  sleep_t 4332 s, roaches 30 s.
- `sS` is the draw scaling: 1 at S = 4000, 3.5 at S = 16000. It is more
  than linear because warmup does not become shorter.
- A row with `psis_int_la_isc` uses measured sweeps instead of the
  three classes. The measured worker-h per rep at S = 4000 are:
  bangladesh_group 0.13, gcse_bb_group 0.37, verbagg_group 0.66. The
  three `verbagg_m*` rows use the `verbagg_group` value. The
  gcse_bb_group sweep also ran `mixis_int_la_isc` and
  `mixis_bal_int_la_isc`, so its value is high for `psis_int_la_isc`
  alone. A row that also carries another `psis_int_<m>` method adds
  `fit_int` per rep, as in the fast class.
- `brute_int_la_isc` has no row. On gcse_bb_group it costs about 2.4
  worker-h per rep at S = 4000. The rep refits each of the 73 folds and
  corrects the held-out group of each refit. With the default batch
  rule the rep runs as 8 fold batches, and each batch repeats the
  full-data fit.

When a (cell, fit kind) pair has no measured wall time, the estimate
uses, in this order: the cell; its LOO twin (a LOGO cell has the same
data and base program) or `verbagg_group` for the three `verbagg_m*`
cells; then a fit of the same size (`fit_loo`, `fit_full`, `fit_mix`,
`fit_int`). When two measurements exist for one pair, the larger median
is used, so the estimate is high rather than low.

Totals of the file: 47,835 worker-h over the 190 rows, 16.6 days of
ideal wall time at 120 daemons. The largest rows are the
`verbagg_group` reference (17,109 worker-h), the `lsat_data-lsat_model`
reference (5,649 worker-h) and the `verbagg_group` `slow` and `ij` rows
(4,888 worker-h each).

## `method_id_map.csv` / `column_map.csv` — the id map

Result files (per-rep files, fold checkpoints, IJ sidecars) can hold
old method ids and the old column names of those ids. The two tables
map them to the new names when a file is read (`R/id_alias.R`). No
stored file is rewritten. `GLOSSARY.md` §6 lists the old and new ids.

`method_id_map.csv`:

| column | meaning |
|---|---|
| `old_id` | the old method id |
| `new_id` | the new method id |
| `kind` | `rename` |
| `scope` | where the row applies: `all`, a fold kind (`loo`, `logo`), or `mode:<m>` |
| `stage` | the step of the change that made the row |

`column_map.csv`:

| column | meaning |
|---|---|
| `old` | the old column name |
| `new` | the new column name |
| `old_id`, `new_id` | the method ids of the column |
| `scope` | as in `method_id_map.csv` |
| `stage` | as in `method_id_map.csv` |

- The tables are committed. A maintainer tool makes the rows from the
  method registry before a rename.
- A row with scope `mode:<m>` applies to a cell whose `integration` is
  `<m>`; for example, a row with scope `mode:qu` applies to `sleep_t`
  and `nabiximols`.
- The reader applies a table until no old name is left, so a name that
  changed in two steps gets its last form.
- `method_id_map()` and `column_id_map()` return the tables;
  `lb_new_method_ids()`, `lb_alias_frame()` and `lb_alias_ij()` apply
  them.

## `stan_files.csv` / `data_files.csv`

| column | meaning |
|---|---|
| `cell` | the cell that uses the file, a `;`-list of cells, or `(shared)` |
| `role` | see the list below |
| `path` | path of the file in the package source (`inst/stan/...`, `inst/extdata/...`) |
| `bytes` | size of the file in bytes |
| `sha256` | SHA-256 of the file |

Roles. The program roles are the role names of the `programs` field of
a cell (`METHOD_PROGRAM_ROLES`).

- `base`: the model of the bridge and brute-force methods.
- `base+mixis`: one program for both (`voice`).
- `mixis`: the mixture model of the `mixis` methods.
- `int`: the integrate-loo generated quantities of the `*_int_<m>`
  methods.
- `isc`: the split-RQMC ISC generated quantities (`psis_int_la_isc`).
- `marg`: a marginal model: `poisson_vi_integrate.stan` of `roaches`
  (`psis_marg`) and `<cell>_marginal_w.stan` of the two pupil cells
  (`brute_marg`, `mlbridge_marg`, `cvbridge_marg`).
- `stanfunctions`: an `#include` file.
- `data`: the data file of a cell.
- `data_baked`: a data file built from another data file or from a
  package dataset (`roaches_intpsis.rds` from `rstanarm::roaches`).
  `bytes` and `sha256` describe the file as shipped.

Every row describes a file in the package source: `path` starts with
`inst/` and the file exists.

Facts about the files:

- LOGO cells use `<base>_brms_w.stan` and `<base>_brms_integrate_loo.stan`
  of their LOO twin. Only `<cell>_wm.stan`, `<cell>_la_isc_gq_ext.stan`
  and `<cell>_marginal_w.stan` are specific to a LOGO cell.
- `sleep_t` uses `sleep_t_brms_integrate_loo_gh.stan` (tensor-product
  Gauss-Hermite quadrature with 120 nodes per dimension; it includes
  `gauss_hermite.stanfunctions`). There is no plain
  `sleep_t_brms_integrate_loo.stan`.
- The PDB cells and `phase3` have no separate mixture file: `mixis` is a
  data flag in the base model.
- The adaptive Gauss-Hermite quadrature of `pupil_sigma_group` is in
  `pupil_sigma_group_marginal_w.stan` and
  `pupil_sigma_brms_integrate_loo.stan`. Both take their nodes from the
  Stan data: 15 nodes (`adapter_opts$marg_gh_nodes` in the cell
  registry) for every arm of the cell.
- The `roaches` `psis_marg` reference uses `rstanarm::roaches` with
  `sqrt(roach1)`, not `roaches_brms.rds`.
- The brms data files are plain lists (`formula`, `data`, `prior`,
  `family` / `family_name`), not `brmsfit` objects.
- The `phase3` dataset is fixed; its checksum is in the data file.
- The six `_la_isc_gq_ext.stan` files all `#include` the same five
  stanfunctions files (`pareto_khat`, `qmc_lattice`, `t_proposal`,
  `nu_tuning`, `ccd_quadrature`).
