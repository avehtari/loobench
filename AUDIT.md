# loobench audit

Last updated: 2026-12-13

This document defines how `loobench` scores a cross-validation
estimator against the reference of a cell.  It covers the inputs and
outputs of the audit, the per-rep aggregation, the MCSE sources, the
per-method diagnostic flag rate (`%flag`), the verdict rules, the
`diag_OK` rubric, three method-comparison recipes and the markdown
report.  The code is in `R/audit.R`, `R/audit_report.R`,
`R/audit_build.R` (`build_audit()`), `exec/build_audit.R` and
`mk/audit.mk`.  If this document and the code disagree, the code is
correct: update this document.

## TL;DR

1. The error of one rep is the cell total of the method minus the sum
   over folds of the per-fold reference MEAN OVER REPS.  `bias`, `sd`,
   `se` and `rmse` summarize this error over reps.  → §2
2. The MCSE of one rep is a cell total.  It comes from the IJ sidecar
   (bridge methods; `psis_mm`, `psis_mm_int_<m>` and `cvbridge_int_<m>`
   with `ij_mcse`),
   from a per-rep `_ij` or `_total` column (PSIS and MixIS families,
   and a user method that names one in `mcse_total`), or from the
   per-fold root sum of squares.  → §2.4
3. `%flag` is the share of (rep, fold) records where the primary
   diagnostic of the method fires.  The threshold is `k > 0.7` for
   most methods.  It is `NA` when the frame has no rule column.
   `psis_mm` has a cell-level override: at least 8 % of records with
   `k_psis > 0.7` raise its `%flag` to that share.  → §3, §3.3
4. Verdict: `abs(bias) < 1` is `OK` (`high-sd` when `sd > 1`),
   `1` to `< 2` is `borderline`, `>= 2` is `BAD`.  → §4.1
5. `diag_OK` asks whether the diagnostic fired when it had to.  `NO`
   is the bad case: no flag and `abs(bias) >= 2`.  → §4.2
6. Bias versus S: for 4x draws, a ratio near 0.25 is a finite-variance
   Jensen bias, near 0.5 is an unresolved bias (noise), near 1 is a
   structural bias or a `k >= 1` tail.  → §5.3
7. Build with `build_audit()` in R, `Rscript exec/build_audit.R` or
   `make audit-table`.  The status is 0 (all cells scored), 2 (a cell
   skipped) or 1 (empty table or error).  A requested cell without a
   reference gets the audit without a reference: elpd, MCSE,
   diagnostics and the differences between methods, no bias.
   → §1.6, §2.8

## Contents

- §1 Inputs and outputs
  - §1.1 Terms
  - §1.2 Sweep directories and per-rep files
  - §1.3 The reference arm
  - §1.4 Arm choice
  - §1.5 Outputs
  - §1.6 How to build
  - §1.7 Result files with other method ids
- §2 Per-fold error and per-rep aggregation
  - §2.1 The per-fold reference
  - §2.2 The error of one rep
  - §2.3 Summaries over reps
  - §2.4 MCSE of one rep
  - §2.5 MCSE calibration: `mcse_vs_sd`
  - §2.6 Bias predictor and `rmse_pred`
  - §2.7 What the audit skips
  - §2.8 The audit without a reference
- §3 `%flag` per method
  - §3.1 Common rules
  - §3.2 Rule per method
  - §3.3 Cell-level PSIS-hostility override
  - §3.4 Dangerous brute-force folds
- §4 Verdict rules and `diag_OK`
  - §4.1 Verdict rules
  - §4.2 `diag_OK` rubric
- §5 Method-comparison recipes
  - §5.1 Per-cell totals
  - §5.2 Error decomposition by fold subset
  - §5.3 Bias versus S
  - §5.4 Reference drift
- §6 How to read the report
- §7 References

## 1. Inputs and outputs

### 1.1 Terms

| term | meaning |
|---|---|
| cell | one model with one data set; one entry of `MODEL_REGISTRY` |
| method | one estimator, composite or derived row; one entry of `METHOD_REGISTRY` |
| fold | one held-out observation (LOO) or one held-out group (LOGO) |
| rep | one independent replication of the whole cell: new MCMC seeds for every fit |
| S | number of posterior draws of the full fit |
| arm | one sweep directory `<cell>/S<S>[_<tag>]`, named by its tag |
| record | one (rep, fold) row of a per-rep file |
| reference | the method that `MODEL_REGISTRY` declares for the cell |
| composite | `cvbridge_mm`: a method that picks one of two components per fold |
| derived row | `brute_mmraw`: a row that the audit scores from the columns of `brute_mm`. A user entry of kind `derived` is the same outside the registry (§3.2) |
| elpd | expected log predictive density (Vehtari et al. 2017); in nats |

### 1.2 Sweep directories and per-rep files

The results root is `lb_config()$refs_root`.  Its default is the
environment variable `REFS_ROOT`, else `refs_loobench`.  An arm of
cell `<cell>` at draw count `S` is one of these directories:

- `<root>/<cell>/S<S>`, the untagged arm;
- `<root>/<cell>/S<S>_<tag>`, a tagged arm.

The sweep queue sets the tag.  One cell at one S can have several
arms, because different sweeps run different methods.  The audit
loads every arm of the cell at the method S.

An arm holds these files:

- `<cell>_rep<NNN>.rds`: the per-rep file.  It is a data.frame with
  one row per fold.  It holds the `elpd_<id>`, `mcse_<id>` and
  diagnostic columns of every method that the sweep ran.
- `<cell>_rep<NNN>_ij.rds`: the IJ sidecar, optional.  It holds the
  cell-total MCSE of the bridge methods, and of `psis_mm`,
  `psis_mm_int_<m>` and `cvbridge_int_<m>` from a sweep with
  `config$ij_mcse = TRUE` (§2.4).
- `<cell>_rep<NNN>_ijdraws.rds`: the per-draw IJ sidecar, optional.  A
  sweep that runs `cvbridge` with `config$ij_mcse = TRUE` and
  `config$ij_draws = TRUE` writes it.  It holds, per component
  (`cvbridge`, `cvbridge_mmall`) and per fold, the log-ratio inputs
  `l1` and `l2` of the bridge (`l2` can hold `-Inf`), the refit chain
  count and the mean shift `delta` of the MM component.  The bridge on
  `l1` and `l2` gives the IJ influence vectors again.  The MM component
  also has the block-shift records `batch$K4` and `batch$K8`: `K`, the
  same inputs with one shift per contiguous block of draws (`l1` can
  hold `+Inf`), the shifts `delta` and the block sizes `blocks_loo`
  and `blocks_full`.  A component enters only when every fold has its
  record; the element `incomplete` names a component that is left out
  (a fold without influence terms) or whose block-shift records are
  missing on some folds.  Check the component names before use.  Size:
  about `64 S` bytes per fold.  The audit does not read it.
- `<cell>_rep<NNN>_draws.rds`: the draws sidecar, optional.  A sweep
  with `--keep-draws` writes it.  It holds the per-draw held-out
  log-likelihood of every fold at the full-fit draws and, where `brute`
  ran, at the fold-refit draws with the two bounds of the truncGPD
  MCSE.  Where integrated methods ran, it also holds the integrated
  held-out log-likelihood: per mode at the full-fit draws (`int`, the
  input of `psis_int_<mode>`), and per method at the refit draws with
  the bounds (`brute_int`: `brute_int_<mode>`, `brute_int_la_isc`,
  `brute_marg`) (`R/draws.R`).  The audit does not read it.
- `<cell>_rep<NNN>_fitdiag.rds`: the fit-diagnostic sidecar, optional.
  A task that runs a mixture fit writes it.  It holds, per mixture fit
  (`mix` and `mix_bal`), the largest rhat and the smallest `ess_bulk`
  and `ess_tail` over every parameter (generated quantities excluded)
  and `lp__`, the three statistics of `lp__`, the variable count, the
  number of excluded generated quantities, the number of variables
  without a statistic (constant variables), and the sampler
  diagnostics `n_divergent`, `n_max_treedepth`, `min_ebfmi` and
  `init_kind`.  It
  also holds, per MixIS method of the task, the MCMC ESS and the Kish
  ESS of the common weight `u` (`ess_u`).  These are rep-level
  properties of a fit, so they are not columns.  `load_sweep()` does
  not read this file; read it with `readRDS()`.

`load_sweep()` reads one arm.  It stops with an error when:

- a file holds more than one `rep_id`, or no `rep_id` column;
- two files hold the same `rep_id`;
- the `rep_id` in a file differs from the number in its file name;
- the column set of a file differs from the column set of the first
  file.

The audit ignores an arm without any `<cell>_rep<NNN>.rds` file and
prints no message.  It ignores an arm that `load_sweep()` cannot read
and prints a message.

After the load, `compose_hybrids()` adds the composite columns.  For
each composite whose two component `elpd_` columns are present, it
writes `elpd_<composite>` and the logical `mm_<composite>_applied`.

| composite | plain component | rescue component | rescue taken when |
|---|---|---|---|
| `cvbridge_mm` | `cvbridge` | `cvbridge_mmall` | the bridge trust rule fails |

- The rule uses the flag `mm_cvbridge_mmall_applied` that the worker
  stored, if present.  Else the audit computes the rule from the
  diagnostic columns.
- An `NA` flag counts as "rescue", and a non-finite plain value always
  takes the rescue component.
- The bridge trust rule fails when `elpd_cvbridge` or `mcse_cvbridge`
  is not finite, or `mcse_cvbridge >= 0.3`, or `gap_cvbridge > 50`, or
  `dcheck_ratio_cvbridge` is NA or not positive (a fold without a
  `d_check` MCSE; per-rep files without the column skip this term).  A sweep
  directory whose per-rep files lack `dcheck_ratio_<id>` or
  `mcse_<id>_ijfold` cannot take more reps from code that writes them:
  `load_sweep()` stops on the different column sets.  Run such reps
  into a new arm.  A fold checkpoint without these columns fails the
  schema check on a resume and is computed again.
  `gap_cvbridge` is
  the cross-density gap of the bridge estimate, in nats.
- `cvbridge_mm` is the only composite.  `brute_mm` applies its rule
  (the moment-matching trigger and the post-MM check) inside the
  estimator and stores the
  decision as `mm_brute_mm_applied` (METHODS.md §7.2).  The derived
  row `brute_mmraw` needs no composition: its `elpd_brute_mmraw`
  column is in the per-rep file.

### 1.3 The reference arm

The reference method of a cell is data: `spec$reference$method` in
`MODEL_REGISTRY`.  The audit does not use a cell name in code.  A cell
without a reference is not scored against one; when it is requested,
it gets the audit without a reference (§2.8).

The audit reads the reference from the arms at `ref_S` (default
16000):

1. It uses the arm with tag `ref` if it exists.
2. Else it uses the first arm at `ref_S` (the untagged arm first, then
   the tags in alphabetical order).
3. If no arm exists at `ref_S`, it uses the arms at the method S and
   prints a message.

The `ref` column records the arm that the audit read, as
`<reference method>@S<S>`.  The audit scores a row with `@S4000`
against a same-S fallback instead of the S = 16000 reference.

### 1.4 Arm choice

One method can be present in more than one arm.  The audit tries the
arms in this order and keeps the first arm that gives at least two
usable reps:

1. the tags in `LB_ARM_PRIORITY`: `mm`, `pmm`, `balp`, `mixp`,
   `intmm`, `slow`, `fast`, `bal`, `bfmm`, `cwam`, `isc`, `intloo`,
   `ref`, `""` (untagged).  `mm` holds `psis` and `psis_mm` on one set
   of fits on the 15 non-integrated LOO cells.  On those cells it
   replaces the PSIS and MM columns of the `fast` and `pmm` arms.
   `balp` holds `mixis_bal` with its bias predictor.  `mixp` holds
   `mixis` and `mixis_bal` with their bias predictors.  `intmm` holds
   `psis_int_an` and `psis_mm_int_an` on one set of fits.  All three
   come before `fast`.
   The tags are directory names and do not change with the method ids;
2. any other tag, in alphabetical order;
3. the tag `ij` (`LB_ARM_LAST`), always last.

- The `arm` column records the arm that scored the row.
- When the audit passes over an arm, it prints the reason.
- `--arm-priority` puts more tags before `LB_ARM_PRIORITY` (§1.6).
- The `ij` arm exists to make the IJ sidecars.  Its sidecars are the
  first MCSE source of the bridge methods, whatever arm scores the
  elpd (§2.4).

### 1.5 Outputs

`build_audit()` and `exec/build_audit.R` write up to three files into
the output directory.

| file | content |
|---|---|
| `audit_table.rds` | one row per (cell, S, method); the columns below |
| `audit_report.md` | the markdown report (§6) |
| `reference_drift_table.rds` | one row per cell (§5.4); only with `drift = TRUE` |

The columns of `audit_table.rds`:

| column | meaning |
|---|---|
| `cell` | cell id |
| `class` | model class of the cell |
| `fold_kind` | `loo` or `logo` |
| `S` | method draw count |
| `method` | method id |
| `arm` | tag of the arm that scored the row; `""` is untagged (§1.4) |
| `ref` | `<reference method>@S<S>` of the reference arm (§1.3) |
| `ref_S` | the draw count in `ref`, as an integer |
| `ref_sd` | cross-rep SD of the per-rep reference cell total (§2.1) |
| `ref_n_reps` | reps with a complete reference cell total |
| `n_reps` | reps with a finite cell-total error |
| `n_folds` | folds per rep (mean over the usable reps, rounded) |
| `tot_bias` | mean cell-total error, in nats (§2.3) |
| `tot_bias_pred` | mean predicted cell-total bias (§2.6) |
| `tot_sd` | cross-rep SD of the cell-total error |
| `tot_se` | `tot_sd / sqrt(n_reps)` |
| `tot_rmse` | `sqrt(mean_r(err_r^2))` |
| `tot_mcse` | mean over reps of the per-rep cell-total MCSE (§2.4) |
| `mcse_source` | `sidecar`, `ij`, `total` or `rss`; joined with `+` if mixed |
| `n_mcse_dropped_reps` | reps whose `rss` MCSE left out a fold with a finite elpd and a non-finite MCSE (§2.4) |
| `mcse_vs_sd` | `tot_mcse / tot_sd` (§2.5) |
| `mcse_high` | `TRUE` when `tot_mcse > 1` nat |
| `rmse_pred` | `sqrt(tot_bias_pred^2 + tot_mcse^2)` (§2.6) |
| `pct_flagged` | `%flag`, in percent (§3) |
| `flag_rule` | the rule text that gave `pct_flagged` |
| `hostile_override` | `TRUE` when the override of §3.3 raised `pct_flagged` |
| `sd_vs_psis` | `tot_sd` divided by `tot_sd` of the `psis` row |
| `n_dangerous_brute_folds` | per-cell count of §3.4 |
| `verdict` | §4.1 |
| `diag_OK` | §4.2 |
| `n_bias_pred_dropped_folds` | (rep, fold) records that the predicted-bias sums left out (§2.6) |

- `sd_vs_psis` compares rows of the same cell and S.  It is `NA` when
  the cell has no `psis` row, or when that row has `tot_sd <= 0`.
- `n_dangerous_brute_folds` has the same value on every row of a cell
  and S.
- `mcse_source` is `NA` when the method reports no MCSE.
- The table has an attribute `provenance`, a list with `root`,
  `built_at`, `package` (version), `S`, `ref_S`, `cells`, `methods`,
  `arm_priority` and `user_cells` (the ids of the user cells that the
  call was given, empty without any).  As an attribute, it does not
  change the column schema.
- A per-rep file can lack a column that a rule needs.  The dependent
  quantity is then `NA`, or the rule uses the columns that the file
  has.  The `flag_rule` column states the rule that ran.

### 1.6 How to build

In R, from the repository root:

```r
a <- build_audit(root = "refs_loobench", drift = TRUE)
tab <- as.data.frame(a)   # the audit table
a$status                  # 0, 2 or 1 (table below)
```

The arguments of `build_audit()` have the names of the flags below,
with `_` for `-` (`ref_S`, `arm_priority`, `dry_run`).  `cells` also
takes `model_entry()` objects or the list from `read_cells()`.  The
result has class `lb_audit_result`: `status`, `table`, `drift`,
`markdown`, the paths written, `scored` and `skipped`.

The command-line script calls `build_audit()`:

```sh
Rscript exec/build_audit.R [--root DIR] [--out DIR] [--cells a,b]
    [--methods a,b] [--S 4000] [--ref-S 16000] [--drift]
    [--md FILE] [--arm-priority t,u] [--dry-run] [--quiet]
```

| flag | default | effect |
|---|---|---|
| `--root DIR` | `lb_config()$refs_root` | results root to read |
| `--out DIR` | the root | output directory |
| `--cells a,b` | every cell with a reference | cells to score |
| `--cells-file F` | none | read the user cells of `F` with `read_cells()` |
| `--methods a,b` | every method in the arms | methods to score |
| `--S N[,N]` | `4000` | method draw counts; one table for all |
| `--ref-S N` | `16000` | reference draw count |
| `--drift` | off | write the drift table and the drift section |
| `--md FILE` | `<out>/audit_report.md` | report path |
| `--arm-priority t,u` | none | tags tried before `LB_ARM_PRIORITY` |
| `--dry-run` | off | same code path; writes go to a temporary directory |
| `--quiet` | off | no per-cell progress lines |
| `--help` | | print the usage and exit 0 |

- A list of ids accepts `,`, `+`, `;` or a space as separator.  The
  `+` form is for `sbatch --export`, which splits on commas.
- With `--S 4000,16000` the table holds the rows of both S.
- With `--drift`, the drift table compares the first `--S` value with
  `--ref-S`.
- The build writes `.rds` files with `safe_saveRDS()`.  It removes a
  symlink at the destination before the write and refuses to write
  into a protected tree.  The report write also removes a symlink.
- The script prints one line per requested cell: the number of
  methods, the reference, the largest `abs(bias)` and the number of
  `NO` rows.  Then it prints the provenance.

Exit status:

| status | meaning |
|---|---|
| `0` | every requested cell gave rows |
| `2` | the table is not empty, but at least one requested cell gave no row |
| `1` | the table is empty, or the build stopped with an error |

`mk/audit.mk` defines these `make` targets:

| target | effect |
|---|---|
| `audit-table` | run `exec/build_audit.R` on the local results tree |
| `audit-table-help` | print the flags, the exit codes and the `make` variables |
| `audit-table-show` | print `$(OUT)/audit_report.md` |
| `audit-table-test` | run the unit tests whose file name contains `audit` |

| variable | default | flag |
|---|---|---|
| `ROOT` | `$(REFS_ROOT)`, else `refs_loobench` | `--root` |
| `OUT` | `$(ROOT)` | `--out` |
| `S` | `4000` (only a command-line `S=` applies) | `--S` |
| `AUDIT_REF_S` | `16000` | `--ref-S` |
| `CELLS_AUDIT` | empty (all) | `--cells` |
| `METHODS_AUDIT` | empty (all) | `--methods` |
| `MD` | empty | `--md` |
| `DRIFT` | empty | `--drift` when set |
| `DRY` | empty | `--dry-run` when set |
| `ARM_PRIORITY` | empty | `--arm-priority` |

- `make` stops on exit status 1 and on 2.  Thus `audit-table` can be
  a check in a pipeline.
- When the results tree is on a cluster, run `exec/build_audit.R` on
  the cluster as one SLURM job, because the audit reads thousands of
  small files.  Then copy only `audit_table.rds`, `audit_report.md` and
  `reference_drift_table.rds`.

### 1.7 Result files with other method ids

A per-rep file, a fold checkpoint or an IJ sidecar can hold method
ids and column names that are not in `METHOD_REGISTRY`.  The readers
map these names to the registry names when they read the file.  The
audit then sees only registry names.  The readers do not rewrite a
stored file.

- The maps are two tables: `inst/manifest/method_id_map.csv` (method
  ids) and `inst/manifest/column_map.csv` (column names).
- `method_id_map()` and `column_id_map()` return the two tables.
  `lb_new_method_ids()` maps a vector of ids.  `lb_alias_frame()` maps
  the columns of a per-fold frame, and `lb_alias_ij()` maps the method
  keys of an IJ sidecar.  `load_sweep()` calls both.
- Some rows apply to one fold kind or one integration mode.  The
  reader takes the fold kind and the mode from the cell of the file.

- `GLOSSARY.md` §6 lists the other ids and the registry ids that they
  map to.  It also lists the columns that the reader composes for a
  `brute_mm` file with other ids.
- Columns of an id without a map row stay under their own names, and
  the audit does not score them.
- A frame that holds one column under both names is an error.

## 2. Per-fold error and per-rep aggregation

Notation: cell `c`, method `m`, method draw count `S`, reps
`r = 1..R`, folds `f = 1..F`.  `elpd_m[r, f]` is the value of method
`m` on fold `f` of rep `r`.

### 2.1 The per-fold reference

`reference_per_fold()` computes the reference from the reference arm.

```
elpd_ref_bar[f] = mean over reps r' of elpd_ref[r', f]    (finite values)
ref_total       = sum over f of elpd_ref_bar[f]
```

- `ref_total` is `NA` when a fold has no finite reference value.  The
  audit prints a message, and the cell then gives no row.
- For a composite reference (`cvbridge_mm`), the audit composes each
  fold first, then sums over folds, then takes the SD over reps.
- `ref_sd` is the cross-rep SD of the per-rep reference cell totals.
  A rep enters only when all its folds are finite.
- `ref_n_reps` is the number of these reps.  `ref_sd /
  sqrt(ref_n_reps)` is the standard error of `ref_total`.

The reference is the mean over reps, not the value of the same rep.
The method and the reference run with independent MCMC seeds.  Thus
the two errors of one rep do not share Monte Carlo noise, and pairing
cancels nothing.  Pairing adds the noise of one reference rep to
`sd`, `se` and `rmse`.  It does not change `bias`, because the mean
over reps is linear.  The mean over reps removes most of the
reference noise.

The noise that stays is the standard error of `ref_total`.  It shifts
the `bias` of every method of the cell by the same amount.  Compare a
small `abs(bias)` with `ref_sd / sqrt(ref_n_reps)` before you
interpret it.

### 2.2 The error of one rep

`aggregate_per_rep()` makes one row per rep.

```
T_r   = sum over f of elpd_m[r, f]     (NA if any fold is not finite)
err_r = T_r - ref_total
```

- Every rep must have the same number of fold rows.  A short rep stops
  the audit with an error that names the rep.  A partial cell total
  looks like a valid number, so the audit does not accept it.
- A rep with a non-finite value on one fold gets `T_r = NA`.  It
  leaves the scoring; its fold rows stay in `%flag` (§3).
- `mixis` and `mixis_bal`: a fold where both Pareto-k columns are
  `NA` comes from a degenerate mixture.  The audit sets its elpd to
  `NA`, so the rep leaves the scoring.  §3.2 counts the same fold as
  flagged.

The sign convention: a negative error means that the method gives a
lower elpd than the reference.

### 2.3 Summaries over reps

`score_vs_reference()` uses the `R'` reps with a finite `err_r`.  It
needs `R' >= 2`; else the method gives no row.

| column | formula |
|---|---|
| `tot_bias` | `mean_r(err_r)` |
| `tot_sd` | `sd_r(err_r)`, with denominator `R' - 1` |
| `tot_se` | `tot_sd / sqrt(R')` |
| `tot_rmse` | `sqrt(mean_r(err_r^2))` |
| `tot_mcse` | `mean_r(mcse_r)` over the reps with a finite `mcse_r` (§2.4) |
| `mcse_vs_sd` | `tot_mcse / tot_sd`; `NA` if `tot_sd` is not positive |
| `mcse_high` | `tot_mcse > 1` |
| `tot_bias_pred` | `mean_r(bias_pred_r)` (§2.6) |
| `rmse_pred` | `sqrt(tot_bias_pred^2 + tot_mcse^2)` |

- `tot_rmse^2 = tot_bias^2 + tot_sd^2 (R' - 1) / R'`.
- `tot_sd` measures the Monte Carlo variability of the cell total of
  the method over independent MCMC runs.  The reference contributes
  almost nothing to it, because the reference is a mean over reps.

### 2.4 MCSE of one rep

`mcse_r` is the Monte Carlo standard error (MCSE) of the cell total
`T_r`.  The audit takes it from the first source that gives a finite
value in that rep.

| `mcse_source` | methods | value |
|---|---|---|
| `sidecar` | `cvbridge`, `cvbridge_mmall`, `cvbridge_mm`, `psis_mm` | `ij_total_mcse` in the IJ sidecar |
| `sidecar` | `psis_mm_int_an`, `_la`, `_qu`, `_la_isc` | `ij_total_mcse` in the IJ sidecar |
| `sidecar` | `cvbridge_int_an`, `_qu`, `_la` | `ij_total_mcse` in the IJ sidecar |
| `ij` | `psis` | per-rep column `mcse_psis_ij` |
| `ij` | `psis_int_an`, `_la`, `_qu`, `_la_isc` | per-rep column `mcse_<id>_ij` |
| `total` | `mixis`, `mixis_bal` | per-rep column `mcse_<id>_total` |
| `total` | `mixis_int_<m>`, `mixis_bal_int_<m>` | per-rep column `mcse_<id>_total` |
| `total` | a user method whose entry names `mcse_total` | the named per-rep column |
| `rss` | every method; the fallback | `sqrt(sum_f mcse_f^2)` over finite folds |

- A cell-total value is a scalar per rep.  The audit takes it once
  per rep.  A sum in quadrature over folds would multiply it by
  `sqrt(F)`.
- For the sidecar methods, the audit looks first in the sidecars of
  the `ij` arm, then in the sidecars of the scoring arm.  The order
  applies per rep and per method: when the `ij` sidecar of a rep has
  no record of the method, the record of the scoring arm is used.
- `psis_mm`, `psis_mm_int_<m>` and `cvbridge_int_<m>` have a sidecar
  record only when the sweep ran them with `config$ij_mcse = TRUE`
  (METHODS.md §10.7, §8.14).  The
  total keeps the covariance between folds, which the `rss` value
  leaves out.  A rep
  without a complete record takes `rss`.
- A `cvbridge_mm` sidecar total is used only when the per-fold
  component choice stored in the record (`rescued`, one entry per
  fold) equals the choice of this audit
  (`.lb_composite_applied()`).  The `ij` arm can be another run, or a
  run with another `mcse_gate` / `gap_wide`, so a borderline fold can
  take the other component there; the stored total is then the total
  of another estimator.
- A record with another choice, or without `rescued`, gives that rep
  the fallback.  One line per method and cell reports it:

      [loobench] audit WARNING: <cell> / cvbridge_mm: the IJ sidecar selects another component than this audit (<n> rep(s), <m> fold(s)); those reps take the fallback cell-total MCSE
      [loobench] audit WARNING: <cell> / cvbridge_mm: the IJ sidecar stores no component choice (<n> rep(s)); those reps take the fallback cell-total MCSE
- The fallback to `rss` applies when the cell-total source is absent,
  or present but `NA` in that rep.
- A user method takes a cell-total value only when its
  `method_entry()` names the column in the field `mcse_total`
  (`USER_GUIDE.md` §14.5).  Every other user method takes `rss`.
- `mcse_source` joins the sources of the reps with `+` when they
  differ, for example `ij+rss`.
- The `rss` sum uses the finite fold MCSEs only.  A fold with a finite
  elpd and a non-finite MCSE drops out, and the rep's MCSE is then too
  small.  `n_mcse_dropped_reps` counts such reps, and the report marks
  the row.
- A sweep directory can hold an MCSE patch file, `_mcse_patch.rds`
  (`?load_sweep`).  It fills fold MCSE values that are not finite or
  are 0, from refits with the same seeds.  A finite stored value
  stays.
- A sweep directory can hold a post-MM patch file, `_postmm_patch.rds`
  (`?load_sweep`; columns `rep_id`, `fold`, `column`, `old`, `value`).
  It replaces post-MM MCSE, bias and relESS values (`mcse_*`,
  `bias_jensen_truncgpd_*`, `rel_ess_truncgpd_*`) with values
  recomputed from refits with the same seeds.  A row applies only when
  the stored value equals `old`; another stored value stops the load.
  A new value that is not finite where `old` is finite also stops the
  load, except NA (not NaN) in `bias_jensen_truncgpd_psis_mm` and
  `bias_jensen_truncgpd_psis_mm_int_<m>`.  The audit does not read
  these columns.  When the post-MM summand is constant on its largest
  draws, the GPD fit of the tail gives k = Inf, and the bias is NA.
  The patch does not change the `_wlik` variant columns; on a patched
  fold they keep the stored value.
  `load_sweep()` applies it before the MCSE patch file.  A patch that
  does not fit its arm stops `audit_table()` too, so the audit does not
  score the method from another arm.  The patch acts only on the arm
  that holds it; the arm priority decides which arm the audit scores.

Reason for the cell-total sources: the `rss` source assumes that the
fold errors are independent.  Every PSIS-type estimator reweights the
same full-data draws for every fold.  The fold errors are then
positively correlated, and the RSS is too small.

- The `ij` value is an infinitesimal-jackknife (IJ) MCSE of the cell
  total (Jaeckel 1972; Efron 1982).  For draw `s`, `psi_s =
  sum_i w_is (exp(ll_is - elpd_i) - 1)`, with the normalized PSIS
  weights `w_is` (Vehtari et al. 2024).  Then `mcse = sqrt(sum_s
  psi_s^2 / r_eff)`, with `r_eff` the relative efficiency of `psi`.
- The `sidecar` value of a bridge method adds the IJ term of the
  shared full-data draws and the variance terms of the per-fold
  draws.  A fold gives an influence vector over the draws, not a
  scalar.  The worker sums the vectors over folds before it squares
  them.  Thus the value is in a sidecar file, not in a column.
- The `total` value is the joint MCSE of the cell total of mixture
  importance sampling (Silva and Zanella 2024).  It includes the
  covariance between folds through the shared mixture draws.  A user
  method that names `mcse_total` supplies its own cell-total value;
  the audit reports it and does not check how the estimator formed it.

The per-fold `mcse_f` of the `rss` source:

| method | per-fold MCSE column |
|---|---|
| `brute` | `mcse_truncgpd_brute_hybrid` |
| `brute_mm` | `mcse_truncgpd_brute_mmraw` where `mm_brute_mm_applied`, else as `brute` |
| `brute_mmraw` | `mcse_truncgpd_brute_mmraw` where finite, else as `brute` |
| `cvbridge_mm` | `mcse_<component>` of the component that the composite chose |
| other method | `mcse_<id>` |

- The `brute`, `brute_mm` and `brute_mmraw` rows need
  `mcse_truncgpd_brute_hybrid` in the frame.  A per-rep file without
  it uses `mcse_<id>`.
- The brute-force truncated-GPD columns divide the variance by
  `S relESS`, with relESS the relative by-chain ESS of the summand,
  clipped to `[1e-3, 1]` (METHODS.md §10.2).  The `_sdiv` columns
  (`mcse_truncgpd_brute_hybrid_sdiv`, ...) divide by `S`; the audit
  does not read them.  `rel_ess_truncgpd_<id>` holds relESS.  A per-rep file without the `_sdiv` columns has
  the `S`-divided value in the default columns.

### 2.5 MCSE calibration: `mcse_vs_sd`

`tot_sd` is the realized Monte Carlo SD of the cell total.
`tot_mcse` is the SD that the method predicts from one rep.  Thus
`mcse_vs_sd` is a calibration check of the MCSE:

| `mcse_vs_sd` | meaning |
|---|---|
| near 1 | the MCSE of one rep predicts the variability over reps |
| below 1 | the MCSE is too small; it claims more precision than the estimate has |
| above 1 | the MCSE is too large; it claims less precision than the estimate has |

- The `rss` source usually gives a ratio below 1 for PSIS-type
  methods (§2.4).  The report marks rows with `rss` (§6).
- With `R'` reps, the relative standard error of `tot_sd` is about
  `1 / sqrt(2 (R' - 1))`.  That is 0.07 at 100 reps for a normal
  error.  Heavy-tailed errors give more noise.
- `mcse_high` is a separate flag.  It marks a method whose own MCSE
  is above 1 nat.
- Do not pool sweeps with the log-normal fold MCSE form and sweeps
  with the delta form in one MCSE calibration.  `load_sweep()` logs a
  line for a sweep directory whose `mcse_<id>` columns have the
  log-normal form (METHODS.md §1.4).
- The verdict does not use the MCSE (§4.1).  `diag_OK` uses
  `mcse_high` in one branch (§4.2).

### 2.6 Bias predictor and `rmse_pred`

Some methods write a per-fold predicted bias.  The estimate
`log(mean_s p_s)` is biased downward by Jensen's inequality.  The
predictor models the upper tail of the summand `p_s` with a
generalized Pareto distribution (Vehtari et al. 2024) truncated at an
upper bound.

`bias_pred_r` is the sum of the finite per-fold values of rep `r`.
`tot_bias_pred` is their mean over the usable reps.

| method | per-fold predictor column |
|---|---|
| `brute` | `bias_jensen_truncgpd_brute_hybrid` |
| `brute_int_<m>`, `<m>` = `an`, `la`, `qu` | `bias_jensen_truncgpd_brute_int_<m>_hybrid` |
| `brute_marg` | `bias_jensen_truncgpd_brute_marg` (`p_max = Inf`) |
| `brute_mm` | `bias_jensen_truncgpd_brute_mmraw` where `mm_brute_mm_applied`, else as `brute` |
| `brute_mmraw` | `bias_jensen_truncgpd_brute_mmraw` where finite, else as `brute` |
| `psis`, `psis_marg` | `bias_jensen_truncgpd_<id>` |
| `psis_int_an`, `_la`, `_qu`, `_la_isc` | `bias_jensen_truncgpd_<id>` |
| `psis_mm` | 0 where `k_psis > 0.7`, else `bias_jensen_truncgpd_psis` |
| `psis_mm_int_<m>` (`<m>` = `an`, `la`, `qu`, `la_isc`) | 0 where `mm_<id>_applied`, else `bias_jensen_truncgpd_psis_int_<m>` |
| `mixis`, `mixis_bal`, `mixis_int_*`, `mixis_bal_int_*` | `bias_jensen_<id>` |
| other methods | none; `tot_bias_pred` is `NA` |

- The `_hybrid` columns use the upper bound
  `min(physical bound, max_s exp(ll_full_s))`.
- The brute-force predictor columns are `-mcse^2 / 2` with the MCSE
  divided by `S relESS`, so they are `1 / relESS` times the `_sdiv`
  columns (METHODS.md §10.2).  Do not pool sweeps with and without
  the `_sdiv` columns in one bias-predictor comparison.
- `brute_marg` has no bound (METHODS.md §8.9).  Its hybrid column is
  `NA`, so the audit reads the physical column, which has only the
  `tau_M` cap.
- For `psis_mm`, the MM side has no valid predictor.  The audit uses 0
  on the folds where MM runs.  This row needs the `psis` columns in
  the same arm.
- `psis_mm_int_<m>` takes the same construction on its own applied
  flag.  A failed MM fold reports the plain value, so it takes the
  plain predictor.  This row needs the `psis_int_<m>` columns in the
  same arm.
- At `k > 1` the predictor depends on S, because the truncation point
  depends on S.  Do not use `bias_pred` from one S to predict the bias
  at another S.
- The `brute` and `brute_int_<m>` rows read the `_hybrid` predictor
  column only.  The `brute_mm` and `brute_mmraw` rows read the post-MM
  column first and the `_hybrid` column second (the table above).  An
  arm whose per-rep files hold no finite value in the columns that the
  method reads gives `tot_bias_pred = NA` for the row.  The
  physical column `bias_jensen_truncgpd_brute` (`p_max = Inf`) is a
  different predictor, and the audit does not read it in its place.
  The report marks such a row (§6).

`bias_pred_r` is a sum over a subset of the folds when some fold of
rep `r` has no finite predictor.  `n_bias_pred_dropped_folds` counts
the (rep, fold) records that these sums left out, over the reps that
enter `tot_bias_pred`.

| value | meaning |
|---|---|
| `0` | every fold of every such rep has a finite predictor |
| `> 0` | `tot_bias_pred` is a mean of partial sums; the report marks the row (§6) |
| `NA` | the row has no `tot_bias_pred`: no predictor column, or no rep with a finite fold |

`rmse_pred = sqrt(tot_bias_pred^2 + tot_mcse^2)` is the error that a
user predicts for one rep from the outputs of that rep.  Compare it
with the realized `tot_rmse`.

### 2.7 What the audit skips

The audit prints one line for each skip.  A skip gives no row.

- A cell without a reference in `MODEL_REGISTRY` gives no row in the
  audit table; when requested, it gets the audit without a reference
  (§2.8).
- A cell without an arm at the method S.
- A cell whose reference arm has no reference column, or whose
  reference has a fold without a finite value.  The audit then reports
  the cell without a reference (§2.8), and the status is 2.
- A method with fewer than two usable reps in every arm.
- A method whose `elpd_<id>` column is in the per-rep files and whose
  id is neither built in nor given in `methods`.  The audit writes one
  line per cell and id.  Give its `method_entry()` in `methods`
  (`--methods-file`) to score it (§3.2).
- The self-audit rule: at a method S at or above the S of the
  reference arm, the audit does not score the reference method.  For
  a composite reference, it does not score the two components either.
  At a lower method S it scores them.  These rows give the finite-S
  error of the reference estimator.

### 2.8 The audit without a reference

A requested cell with `reference = NULL` goes to
`audit_table_noref()`, not to `audit_table()`.  `build_audit()` returns
its rows as `noref`, writes `audit_noref_table.rds`, and the report has
a section "Audit without a reference".  The default cell set still
holds only cells with a reference, and the table of a cell with a
reference does not change.

The rows use the same arms, the same per-rep aggregation (§2.1) and
the same `%flag` rules (§3) as the audit table.  Columns:

- `elpd`: the mean over the reps of the per-rep cell total;
  `elpd_se = tot_sd / sqrt(n_reps)`; `tot_sd`: the cross-rep SD.
- `tot_mcse`, `mcse_source`, `mcse_vs_sd`, `mcse_high`,
  `tot_bias_pred` and `rmse_pred` (the method's own predictions),
  `pct_flagged`, `flag_rule`, `hostile_override`, `sd_vs_psis`,
  `n_dangerous_brute_folds`, `n_bias_pred_dropped_folds`: as in the
  audit table.
- `base`: the method of the cell that is expected to be most accurate,
  the first match in this order: `cvbridge_mm`, `cvbridge_marg`,
  `mlbridge_marg`, `cvbridge_mmall`, `cvbridge`, `cvbridge_int_<m>`,
  `brute_mm`, `brute_marg`, `brute_int_<m>`, `brute`, `mixis_bal_int_<m>`,
  `mixis_bal`, `psis_mm_int_<m>`, `psis_int_<m>`, `psis_mm`,
  `mixis_int_<m>`, `mixis`, `psis` (several matches: registry order).
  `diff = elpd - elpd(base)`.  When both methods come from the same
  arm (the same fits), `diff_se` is the SD over the common reps of the
  per-rep difference, divided by `sqrt(n)`.  Else `diff_se` is
  `sqrt(elpd_se^2 + elpd_se(base)^2)`.  The `base` row has `diff = 0`
  and `diff_se = NA`.
- `declared_ref`: NA for a cell without a reference; for a cell whose
  declared reference has no usable value, its reference method.
- No `ref*`, `tot_bias`, `tot_rmse`, `verdict` or `diag_OK`: these need
  a reference value.

This section also reports a cell whose declared reference value is
missing or unusable, with `declared_ref` set.  Unusable means: no
reference column in the arm at `ref_S` or, as fallback, at `S`; or a
fold without a finite value.  The cell stays in `skipped`, and the
status is 2, because the audit cannot score it against the reference.

A `diff` that is large against `diff_se` shows that at least one of
the two methods is biased.  It does not show which.

## 3. `%flag` per method

### 3.1 Common rules

- The audit computes `%flag` over all records of the arm that scored
  the row: every rep and every fold, pooled.
- Each rule defines which records it fires on and which records it
  counts.  `pct_flagged = 100 * (fired and counted) / counted`.
- `pct_flagged` is `NA` when the method has no `%flag` rule, when the
  rule columns are absent, or when no record is counted.
- The Pareto-k threshold is 0.7 for all rules.  This is the PSIS
  reliability threshold for the draw counts of the audit (Vehtari et
  al. 2024).
- `flag_rule` records the rule text of the row.

### 3.2 Rule per method

"finite k" means: the record is counted when the k value is finite.

| method | fires when | counted records |
|---|---|---|
| `psis` | `k_psis > 0.7` | finite k |
| `psis_marg` | `k_psis_marg > 0.7` | finite k |
| `psis_int_an`, `_la`, `_qu`, `_la_isc` | `k_<id> > 0.7` | finite k |
| `psis_mm` | `k_mm > 0.7` (see below); §3.3 | finite `k_mm` |
| `psis_mm_int_<m>` (`<m>` = `an`, `la`, `qu`, `la_isc`) | as `psis_mm`, on `k_w_<id>`, `k_<id>`, `mm_<id>_applied` | finite value |
| `mixis` | `max(k_mixis, k_mixis_common) > 0.7`, or both NA | max finite, or both NA |
| `mixis_bal` | as `mixis`, on `k_mixis_bal`, `k_mixis_bal_common` | as `mixis` |
| `brute` | `k_truncgpd_brute > 0.7` and `abs(b_hyb) > 1` | both finite |
| `brute_mm` | moment-matching trigger: `abs(b_hyb) > 1` or `k_brute > 1` | either finite |
| `brute_mmraw` | `k_brute_mmraw > 0.7` | finite k |
| `cvbridge` | bridge trust rule fails | every record |
| `cvbridge_mmall` | bridge trust rule fails, on `*_cvbridge_mmall` | every record |
| `cvbridge_mm` | the composite took the rescue component | every record |
| `mlbridge_marg` | elpd not finite, or `mcse_mlbridge_marg >= 0.3` | every record |
| `cvbridge_marg` | bridge trust rule fails, on `*_cvbridge_marg` | every record |
| `cvbridge_int_<m>` | bridge trust rule fails, on `*_<id>` | every record |
| `brute_int_<m>` | `k_truncgpd_<id> > 0.7` and `abs(b_hyb_<id>) > 1` | both finite |
| `brute_marg` | `k_truncgpd_<id> > 0.7` and `abs(b_phys_<id>) > 1` | both finite |
| `mixis_int_*`, `mixis_bal_int_*` | as `mixis`, on `k_<id>`, `k_<id>_common` | as `mixis` |
| a user method | the `flag` field of its entry (below) | the records with a finite value in the rule column, or the records that `keep` selects |

Definitions:

- `b_hyb` is `bias_jensen_truncgpd_brute_hybrid` (§2.6).
- `k_mm` is the post-MM `k_w_psis_mm` on the folds where MM ran
  (`mm_psis_mm_applied`), and `k_psis_mm` on the other folds.  There
  `k_psis_mm` equals the PSIS k.  `k_w` is the Pareto-k of the
  importance weights after moment matching (Paananen et al. 2021).
  `k_F` is in no PSIS + MM rule.  A per-rep file without the `k_w`
  column or the applied flag uses `k_psis_mm > 0.7`.
- `psis_mm` takes the cell-level override of §3.3, on LOO and LOGO
  cells.  `psis_mm_int_<m>` does not.
- `k_brute_mmraw` is `max(k_w, k_F)` on the folds where MM ran, and
  the k before MM on the other folds.  `k_F` is the Pareto-k of the
  weight times the likelihood.
- `k_brute` is the Pareto-k of the likelihood values of the
  brute-force fold refit.  `k_truncgpd_brute` is the shape of the
  truncated generalized Pareto fit of §2.6.  Both come from one
  generalized Pareto fit to one upper tail of one vector, so they are
  equal.  The two names show which rule reads them.
- The bridge trust rule fails when the elpd is not finite, or the
  MCSE is `>= 0.3`, or the cross-density gap is `> 50` nats (Meng and
  Wong 1996 for bridge sampling).  These are the constants
  `mcse_gate` and `gap_wide` in `METHOD_REGISTRY$cvbridge$config`.
- `brute_mm` gives the rate of the moment-matching trigger, with the
  constants
  `bias_gate = 1` and `k_gate = 1` of `METHOD_REGISTRY$brute_mm$config`.
  The estimator keeps the MM value only when MM also passes its
  post-MM check.  Thus the trigger rate can be higher than the rate of
  `mm_brute_mm_applied`.  A per-rep file without `b_hyb` uses
  `bias_jensen_truncgpd_brute` (`p_max = Inf`).  A per-rep file with
  no finite value in either trigger input uses `mm_brute_mm_applied`.
- The elpd, MCSE and bias predictor of `brute_mm` read
  `mm_brute_mm_applied` (§2.4, §2.6).  `brute_mmraw` is the same MM
  run without the post-MM check (METHODS.md §7.3).
- `mlbridge_marg` has no gap column, so its rule has two terms.
- `cvbridge_marg` uses the bridge trust rule of `cvbridge` on
  `elpd_cvbridge_marg`, `mcse_cvbridge_marg` and `gap_cvbridge_marg`,
  with the constants of `cvbridge` (0.3, 50).  The `Inf` thresholds in
  the `cvbridge_marg` config turn its MM rescue off; they are not flag
  thresholds.  A per-rep file without `gap_cvbridge_marg` uses the
  two-term rule of `mlbridge_marg`.
- The integrated brute-force rows use the rule of `brute` on the
  columns of the method.  `<m>` is `an`, `la` or `qu`.
  `b_hyb_<id>` is `bias_jensen_truncgpd_<id>_hybrid` and `b_phys_<id>`
  is `bias_jensen_truncgpd_<id>`.  `brute_marg` has no hybrid bound
  (§2.6), so it reads the physical column.  The audit uses the
  first (k, bias) pair whose two columns have finite values in the
  arm.  The `int` methods: (`k_truncgpd_<id>`, `b_hyb_<id>`), then
  (`k_<id>`, `b_hyb_<id>`), then (`k_<id>`, `b_phys_<id>`).
  The `marg` methods: (`k_truncgpd_<id>`, `b_phys_<id>`), then
  (`k_<id>`, `b_phys_<id>`).  Without a bias column the rule is
  `k_<id> > 0.7`.  Per-rep files without `k_truncgpd_<id>` take the
  later pairs.
- A record of `mixis`, `mixis_bal` or an integrated MixIS id with both
  k values `NA` comes from a degenerate mixture.  The diagnostic gives
  no information about that fold, so the record counts as flagged.
- A user method (`GLOSSARY.md` §1) is an estimator that the caller
  defines with `method_entry()` and gives in the `methods` argument of
  the audit, usually from a methods file (`read_methods()`).  The
  `flag` field of the entry gives the `%flag` rule in one of three
  forms:
  - one column name of the method: the rule is `<column> > 0.7`.  The
    counted records are the records with a finite value in that
    column.  A per-rep file without the column gives no `%flag` rule.
  - a function of the per-fold frame: it returns
    `list(fired, keep, rule)`.  `fired` and `keep` hold one logical
    value per record, and `rule` holds the rule text of the row.  `NA`
    in `fired` counts as not fired, and `NA` in `keep` as not counted.
    A function that fails, or returns another shape, gives no `%flag`
    rule.  The audit then writes one log line that names the method
    and the reason.
  - `NULL`: the rule is `k_<id> > 0.7` when the per-rep files carry
    `k_<id>`.  Without that column the audit gives no `%flag` rule.

  Without a `%flag` rule, `pct_flagged` and `flag_rule` are `NA` and
  `diag_OK` is the string `"N/A"`.  A user method has no bias
  predictor (`tot_bias_pred` and `rmse_pred` are `NA`).  No
  cell-level override applies to it (§3.3).  Its cell-total MCSE is
  the per-fold RSS, unless the entry names a `mcse_total` column
  (§2.4).
- A user entry of kind `derived` is a derived row (§1.1): a second
  estimate that one user estimator writes in its own columns.  The
  audit scores it by the rules of this section, from the columns that
  the entry declares.  With `flag = NULL` and no `k_<id>` column, the
  rule is `k_<component> > 0.7`.  This rule belongs to a user entry;
  the table above gives the rule of the built-in derived row
  `brute_mmraw` (`k_brute_mmraw > 0.7`).  The caller gives the
  estimator and its derived row(s) together in `methods`.  The row
  takes the classes, fold kinds and program role of its component, so
  the audit scores it only on the cells where the component runs.
- The audit scores a user method only on a cell that has the program
  of its `requires_program` role, also when the per-rep files hold its
  columns.

### 3.3 Cell-level PSIS-hostility override

Only `psis_mm` has this override.  It applies on LOO and LOGO cells.
It reads `k_psis`, so the arm must also hold the `psis` columns.

```
cell_hostile_score = 100 * mean(k_psis > 0.7)
```

The mean is over all records of the arm with a finite `k_psis`.  When
`cell_hostile_score >= 8`, the audit sets
`pct_flagged = max(pct_flagged, cell_hostile_score)`.  It also sets
`hostile_override = TRUE` and adds the override to `flag_rule`.

Reason: when at least 8 % of the folds have `k_psis > 0.7`, the
full-data posterior is a poor proposal for the cell as a whole.  An MM
rescue of single folds does not make the cell total reliable.

### 3.4 Dangerous brute-force folds

`n_dangerous_brute_folds` counts the records of an arm where the
`brute` rule of §3.2 fires: `k_truncgpd_brute > 0.7` and
`abs(b_hyb) > 1`.  It counts only records where both values are
finite.  The count and the `brute` `%flag` use one choice of columns,
so on one arm the count is the number of records that the flag fires
on.

- A per-rep file without these two columns (§1.5) uses
  `k_brute > 0.7` and `abs(bias_jensen_truncgpd_brute) > 1`, as the
  flag does.  That bias column has `p_max = Inf`, so this pair fires on
  more folds than the first pair.
- The audit takes the largest count over the arms of the cell at the
  method S.
- The value is `NA` when no arm has a pair with finite values.  Thus
  a cell without brute-force data does not get a count of 0.
- The report prints the count above the tables of the cell when it is
  above 0.

## 4. Verdict rules and `diag_OK`

The audit gives two summaries per row.  `verdict` asks: "is the mean
acceptable?".  `diag_OK` asks: "did the diagnostic fire when it had
to?".  The rules are the same for every cell class and fold kind.

Two signals enter both summaries:

- `sd_signal = tot_sd > 1`.  An `NA` SD gives `FALSE`.
- `mcse_signal = tot_mcse > 1` (`mcse_high`).  An `NA` MCSE gives
  `FALSE`.

### 4.1 Verdict rules

| `abs(tot_bias)` (nats) | verdict | modifier |
|---|---|---|
| `< 1` | `OK` | `high-sd` when `tot_sd > 1` |
| `1` to `< 2` | `borderline` | none |
| `>= 2` | `BAD` | none |
| `NA` | `NA` | none |

- Do not use a result with `abs(bias) >= 2` nats as it is.
- The `high-sd` modifier applies only to `OK`.  A `borderline` or
  `BAD` row keeps its verdict at any SD.
- The bias magnitude stays in the `tot_bias` column.

### 4.2 `diag_OK` rubric

| `%flag` | `abs(bias)` | other condition | `diag_OK` |
|---|---|---|---|
| `NA` | any | | `N/A` |
| any | `NA` | | `N/A` |
| `0` | `< 1` | `sd_signal` | `high-sd-noflag` |
| `0` | `< 1` | no `sd_signal` | `YES` |
| `0` | `1` to `< 2` | | `YES` |
| `0` | `>= 2` | | `NO` |
| `> 0` | `< 1` | `sd_signal` | `TP` |
| `> 0` | `< 1` | no `sd_signal`, no `mcse_signal` | `YES` |
| `> 0` | `< 1` | no `sd_signal`, `mcse_signal` | `FP` |
| `> 0` | `>= 1` | | `YES` |

| code | meaning |
|---|---|
| `YES` | correct silence, or a flag on a method with a real error |
| `TP` | justified variance warning: a flag, a small bias and `sd > 1` |
| `FP` | over-cautious flag: small bias, small SD, but the method's own MCSE `> 1` |
| `high-sd-noflag` | no flag, small bias, but `sd > 1`: the diagnostic missed the noise |
| `NO` | silent failure: no flag and `abs(bias) >= 2`.  This is the bad case. |
| `N/A` | the method has no `%flag` rule, or a rule column is absent, or `bias` is `NA` |

- A flag on a method with a small bias and a small SD gives `YES`,
  unless the method's own MCSE is above 1 nat.  The flag is
  conservative, but the method reports its own uncertainty.
- A silent diagnostic on a `borderline` method gives `YES`.  Only a
  silent diagnostic at `abs(bias) >= 2` gives `NO`.
- The override of §3.3 can raise `%flag` from 0.  Then the row is in
  the `> 0` branch.

## 5. Method-comparison recipes

The audit table gives the accuracy of each method on each cell.  The
three recipes below give more detail.  They use the same per-rep
aggregation (§2).

### 5.1 Per-cell totals

Make one table with one row per cell and one column per method.  Each
entry is `tot_bias ± tot_sd` at one S.

```r
tab <- readRDS(file.path("refs_loobench", "audit_table.rds"))
tab <- tab[tab$S == 4000L, ]
tab$entry <- sprintf("%.2f ± %.2f", tab$tot_bias, tab$tot_sd)
wide <- reshape(tab[, c("cell", "method", "entry")], idvar = "cell",
                timevar = "method", direction = "wide")
```

- Put the plain methods and their rescues side by side, for example
  `psis`, `psis_mm`, `brute`, `brute_mm`, `brute_mmraw`, `mixis`,
  `cvbridge`, `cvbridge_mm`.
- The uncertainty of the bias is `tot_se`, not `tot_sd`.  Use
  `tot_sd` to show the spread of one rep.
- Also show `ref_sd / sqrt(ref_n_reps)`.  It is the noise of the
  reference, and it is the same for all methods of the cell (§2.1).

### 5.2 Error decomposition by fold subset

Split the error of each rep into disjoint fold subsets.  This shows
which folds cause the bias.  The subsets can differ between reps,
because they depend on the diagnostics of that rep.

```
e[r, f]  = elpd_m[r, f] - elpd_ref_bar[f]
err_rj   = sum over f in subset j of rep r of e[r, f]
sum_j err_rj = err_r
```

For each subset `j`, report:

- the mean over reps of `err_rj` (the bias part of the subset);
- the number of records in the subset;
- the 50 %, 90 % and 99 % quantiles and the maximum of `abs(e[r, f])`.

Subsets for `psis_mm`:

| subset | condition | what it shows |
|---|---|---|
| low k | `k_psis <= 0.7` | the bias floor of PSIS |
| high k, MM not taken | `k_psis > 0.7`, `mm_psis_mm_applied` false | folds without rescue |
| MM taken, trusted | MM taken, `k_w_psis_mm < 0.7` | residual bias of MM |
| MM taken, not trusted | MM taken, `k_w_psis_mm >= 0.7` | candidates for a fold refit |

Subsets for `brute_mm`: the moment-matching trigger did not fire; the
trigger fired and MM was taken (`mm_brute_mm_applied`); the trigger
fired and the post-MM check refused MM.  On the last subset, compare `brute_mm` with `brute_mmraw`.

`loobench` has no function for this recipe.  The exported functions
give the inputs:

```r
spec <- resolve_model("sleep")
arm <- compose_hybrids(load_sweep(file.path("refs_loobench", "sleep",
                                            "S4000_fast")), spec)
ref <- reference_per_fold(load_sweep(file.path("refs_loobench", "sleep",
                                               "S16000_ref")), spec)
bar <- ref$per_fold$elpd_ref_bar[match(arm$fold, ref$per_fold$fold)]
arm$err <- arm$elpd_psis_mm - bar
```

### 5.3 Bias versus S

Build one table with two method draw counts, for example
`--S 4000,16000`.  For each (cell, method) with rows at both S:

```
ratio = abs(tot_bias at 4S) / abs(tot_bias at S)
```

Both rows use the same reference arm.  The expected ratio depends on
the source of the bias.  The bias of `log(mean_s p_s)` is a Jensen
bias.

| source of the bias | bias scales as | ratio for 4x draws |
|---|---|---|
| Jensen bias, finite variance (`k < 0.5`) | `1/S` | 0.25 |
| Jensen bias, GPD tail, `0.5 < k < 1` | `S^(1 - 1/k)` | `4^(1 - 1/k)` |
| `k >= 1`, or a structural offset | no decay | 1 |
| bias not resolved (noise only) | `1/sqrt(S)` | 0.5 |

Interpretation:

- Near 0.25: a finite-variance Jensen bias.  More draws reduce it.
- Near 0.5: the measured bias is Monte Carlo noise.  The bias is not
  resolved at these S.  A ratio near 0.5 is not evidence of a
  reducible bias.
- Near 1: a structural bias (a different estimand, a model problem,
  an offset of the reference) or a tail with `k >= 1`.  More draws do
  not remove it at a practical S.  Use a different method.
- Between 0.25 and 1: a GPD tail with `0.5 < k < 1`.  At
  `k = 2/3` the expected ratio is 0.5, the same as noise.  Check the
  Pareto-k of the folds before you interpret such a ratio.

Rules for a valid ratio:

- Compute the ratio only when the bias at the lower S is above the
  noise.  A practical test is
  `abs(tot_bias) > 3 * sqrt(tot_se^2 + (ref_sd / sqrt(ref_n_reps))^2)`.
- Get an interval for the ratio with a bootstrap over the reps, with
  independent resamples at each S.
- A per-fold ratio needs a per-fold bias well above the per-fold
  offset between the reference and the method.  Such offsets can be a
  few hundredths of a nat.  They cancel in the cell total.
- When the summand is bounded, every fold returns to `1/S` at a large
  S.  The practical question is the rate at the S that a user can
  run.
- A composite can choose a different component at a different S.
  Then its ratio does not measure a decay.
- Do not compare `tot_bias_pred` across S for folds with `k > 1`
  (§2.6).
- At the reference S, the self-audit rule removes the reference
  method and its components (§2.7).

### 5.4 Reference drift

`reference_drift()` applies the same scaling logic to the reference
itself.  It checks whether the cross-rep SD of the reference cell
total falls by `sqrt(S_high / S_low)` when the draw count rises.

It reads the reference method of the cell from one arm at `S_low` and
one arm at `S_high`.  The arm order is: tag `ref`, then
`LB_ARM_PRIORITY`, then other tags, then `ij`.  It keeps the first arm
with at least two complete reference cell totals.  It uses the same
reference method at both S.  A composite and its plain component do
not have comparable SDs.

```
ratio = sd(S_low) / sd(S_high)                  2 for S_high = 4 S_low
delta = mean(S_high) - mean(S_low)
se    = sqrt(sd_low^2 / n_low + sd_high^2 / n_high)
z     = delta / se
```

| condition | `verdict` |
|---|---|
| `ratio` not finite | `no S=16000 arm` |
| `ratio >= 1.8` and (`abs(z) < 2` or `z` is `NA`) | `sqrt(S) OK` |
| `ratio < 1.8` and `abs(z) >= 2` | `FINITE-S BIAS` |
| `ratio < 1.8` | `sub-sqrt(S) scaling` |
| otherwise (`ratio >= 1.8`, `abs(z) >= 2`) | `shifted mean (check)` |

- The thresholds assume a 4x draw ratio.
- A ratio near 1 with a significant shift shows a finite-S bias of
  the reference.
- The trimmed columns drop values with
  `abs(x - median(x)) / mad(x) > 5` (`stats::mad()`, scaled).  The
  trim needs at least three values and a positive MAD.

The columns of `reference_drift_table.rds`:

| column | meaning |
|---|---|
| `cell`, `fold_kind` | cell id and fold kind |
| `ref` | `<reference method>@S<S_high>` |
| `ref_col` | the elpd column of the reference |
| `dir_S4000`, `dir_S16000` | the arms read at `S_low` and `S_high` |
| `n_S4000`, `n_S16000` | complete reference cell totals per arm |
| `sd_S4000`, `sd_S16000` | cross-rep SD of the totals |
| `ratio` | `sd_S4000 / sd_S16000` |
| `delta_ref_value`, `se_delta`, `z` | the mean shift, its SE and `delta / se` |
| `verdict` | the rules above |
| `n_out_S4000`, `n_out_S16000` | values removed by the trim |
| `sd_S4000_trim`, `sd_S16000_trim`, `ratio_trim` | the same after the trim |

The suffixes `S4000` and `S16000` name the roles `S_low` and
`S_high`, also when other draw counts are used.

## 6. How to read the report

`audit_report_md()` renders the table.  It returns lines and writes no
file.  The report has these sections, in this order:

1. Header: the generation time, the `provenance` attribute, the row,
   cell and method counts, and the `diag_OK` tally.
2. Reference convention: the default reference and the cells with a
   different reference.
3. Column meanings.
4. Verdict rules and `diag_OK` interpretation (§4).
5. `LOO audit`: the cells with `fold_kind = loo`.
6. `LOGO-CV audit`: the cells with `fold_kind = logo`.
7. `Other fold kinds`: only when such rows exist.
8. `Reference drift`: only with `--drift` (§5.4).
9. `Footnotes`: only the markers that the body uses.

Each fold-kind section starts with its row count, cell count and
`diag_OK` tally.  Then it has one `### <cell>` block per cell, in
registry order.  A cell block has:

- a header line: `Reference: <ref> (cross-rep sd=<ref_sd>) · folds:
  <n_folds> · class: <class>`;
- optional notes: the number of dangerous brute-force folds (§3.4),
  and a note when the hostility override (§3.3) raised `%flag`;
- an accuracy table and a diagnostic table.  The two tables share the
  key `(S, method)`.  Rows are sorted by S, then by method.

| accuracy column | table column | diagnostic column | table column |
|---|---|---|---|
| `reps` | `n_reps` | `mcse` | `tot_mcse` |
| `bias` | `tot_bias` | `mcse/sd` | `mcse_vs_sd` |
| `bias_pred` | `tot_bias_pred` | `mcse_high` | `mcse_high` (`Y` or blank) |
| `sd` | `tot_sd` | `rmse_pred` | `rmse_pred` |
| `se` | `tot_se` | `%flag` | `pct_flagged` |
| `rmse` | `tot_rmse` | `diag_OK` | `diag_OK` |
| `verdict` | `verdict` | | |

- `-` means that the value is absent or cannot be computed.
- `%flag` prints `0` for zero, else one decimal and `%`.
- A marker such as `[2]` after a method id points to a footnote.

| marker | rows | content of the footnote |
|---|---|---|
| `[1]` | `mixis_bal` | the `mixis_bal` flag rule (§3.2) |
| `[2]` | `brute`, `brute_mm` | the brute-force flag columns (§3.2) |
| `[3]` | `mlbridge_marg` | the two-term rule of `mlbridge_marg` (§3.2) |
| `[4]` | rows with `mcse_source = rss` | `mcse` is the per-fold RSS (§2.4) |
| `[5]` | rows with `n_mcse_dropped_reps` > 0 | the RSS left out folds with a non-finite MCSE (§2.4) |
| `[6]` | rows with `n_bias_pred_dropped_folds` > 0 | `bias_pred` is a sum over the folds with a finite predictor, with the count of the records left out (§2.6) |
| `[7]` | `brute`, `brute_mm`, `brute_mmraw`, `brute_int_<m>` rows with `bias_pred` = `-` | the row has no predicted bias; the `p_max = Inf` column is not read in its place (§2.6) |

A reading order for one cell:

1. Read `ref` and `ref_sd`.  A tag other than the reference S marks a
   fallback.
2. Read `verdict` and `bias`.  Compare a small `abs(bias)` with the
   reference SE (§2.1).
3. Read `diag_OK`.  Look for `NO` and `high-sd-noflag` first.
4. Read `mcse/sd`.  A value far below 1 means that the MCSE of the
   method is too small; check for marker `[4]`.
5. Compare `rmse_pred` with `rmse`.  A large difference means that the
   method's own outputs do not predict its error.

## 7. References

- Efron, B. (1982). *The Jackknife, the Bootstrap and Other
  Resampling Plans*. SIAM.
- Jaeckel, L. A. (1972). The infinitesimal jackknife. Bell
  Laboratories Memorandum MM 72-1215-11.
- Meng, X.-L. and Wong, W. H. (1996). Simulating ratios of
  normalizing constants via a simple identity: a theoretical
  exploration. *Statistica Sinica* 6, 831–860.
- Paananen, T., Piironen, J., Bürkner, P.-C. and Vehtari, A. (2021).
  Implicitly adaptive importance sampling. *Statistics and Computing*
  31, 16.
- Silva, L. A. and Zanella, G. (2024). Robust leave-one-out
  cross-validation for high-dimensional Bayesian models. *Journal of
  the American Statistical Association* 119(547), 2369–2381.
- Vehtari, A., Gelman, A. and Gabry, J. (2017). Practical Bayesian
  model evaluation using leave-one-out cross-validation and WAIC.
  *Statistics and Computing* 27, 1413–1432.
- Vehtari, A., Simpson, D., Gelman, A., Yao, Y. and Gabry, J. (2024).
  Pareto smoothed importance sampling. *Journal of Machine Learning
  Research* 25(72), 1–58.
