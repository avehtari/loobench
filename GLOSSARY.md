# loobench glossary

Last updated: 2026-12-13

This document defines the terms of the `loobench` package and every
column of its per-fold result frames and of its audit table.  The
package code is the authority: each row names the file in `R/`
that defines the term.  For the full estimator definitions, the
reference policy and the scoring rules, see the companion documents
`METHODS.md`, `REFERENCES.md` and `AUDIT.md`.

Conventions:

- All log scores and errors are in nats (natural-log units).
- `<id>` is a method id of `METHOD_REGISTRY`, for example `psis`.
- `<m>` is an integration mode: `an`, `la` or `qu`.
- A "per-rep scalar" is one value per rep, written on every fold row
  of that rep.  Read it once per rep.  Do not sum it over folds.
- The complete column list of a method is `method_columns("<id>")`.
  The complete required column list of a method selection is
  `schema_for(<ids>)`.

## Contents

- [1. General terms](#1-general-terms)
- [2. Infrastructure terms](#2-infrastructure-terms)
- [3. Per-fold columns](#3-per-fold-columns)
  - [3.1 Key columns](#31-key-columns)
  - [3.2 PSIS](#32-psis)
  - [3.3 Moment matching on PSIS](#33-moment-matching-on-psis)
  - [3.4 Brute force](#34-brute-force)
  - [3.5 CV bridge](#35-cv-bridge)
  - [3.6 Mixture importance sampling](#36-mixture-importance-sampling)
  - [3.7 Integrated PSIS](#37-integrated-psis)
  - [3.8 Integrated brute force](#38-integrated-brute-force)
  - [3.9 Integrated mixture importance sampling](#39-integrated-mixture-importance-sampling)
  - [3.10 Bridges on the marginal model](#310-bridges-on-the-marginal-model)
  - [3.11 Composite columns (added at assembly)](#311-composite-columns-added-at-assembly)
- [4. Audit table columns](#4-audit-table-columns)
  - [4.1 Primary per-fold flag per method](#41-primary-per-fold-flag-per-method)
  - [4.2 Drift table columns](#42-drift-table-columns)
- [5. Settings and environment variables](#5-settings-and-environment-variables)
- [6. Old method ids and column names](#6-old-method-ids-and-column-names)
- [References](#references)

## 1. General terms

| term | meaning | defined in |
|---|---|---|
| **balanced mixture IS** (`mixis_bal`) | Mixture IS with component weights `alpha_j = exp(e_j - max e)`, where `e_j` is the PSIS elpd of fold `j` on the full fit. It is a second mixture fit; it does not reweight the first fit. | `R/est_mixis.R` |
| **bridge sampling (CV bridge)** | Meng–Wong bridge sampling (Meng and Wong 1996; Gronau et al. 2017) between the draws of the full-data posterior and the draws of the fold posterior. `elpd = -(log r + lstar)`. Methods `cvbridge`, `cvbridge_mmall`, `cvbridge_marg` on the marginal model, and `cvbridge_int_<m>` on the integrated log-likelihood at the draws of the conditional fits. | `R/est_bridge.R`, `R/est_integrated_cv.R` |
| **bridge trust rule** (suspect fold) | A CV-bridge fold is suspect when the plain estimate or its MCSE is not finite (this includes a fold without a `d_check` MCSE: `dcheck_ratio_cvbridge` NA or not positive), `mcse_cvbridge >= 0.3`, or `gap_cvbridge > 50`. A suspect fold takes the rescue component (`cvbridge_mmall`) in `cvbridge_mm`. | `R/est_bridge.R`, `R/audit.R` |
| **cell** | One model × data combination, the unit of a sweep. 27 built-in cells: 8 `brms`/`loo`, 12 `brms`/`logo`, 7 `stan`/`loo`. Each is one entry of `MODEL_REGISTRY`. A user adds cells with a cells file. | `R/registry_models.R` |
| **cells file** | An R file outside the package that assigns a list of `model_entry()` results to `cells`. `read_cells()` reads it (in the scripts: `--cells-file`). The caller passes its entries as the cell argument of `run_sweep()`, `plan_sweep()`, `build_audit()` or `check_cell()`. Inside that call `resolve_model()` finds them after the built-in cells, and a sweep sends them to its daemons in the task runtime. An id that is also a built-in id is an error. File paths in its entries are absolute or relative to the directory of the cells file. | `R/registry_user.R` |
| **cell check** (`check_cell()`) | The checks of a cell before its first sweep, in steps: the entry, the files and program declarations, and (with `fit = TRUE`) compile, short-fit, mixture-program and integrated-program checks; plus the table of the methods that can run on the cell. It takes one cell or several. `exec/check_cell.R` runs it from the command line (`--fit`). | `R/check_cell.R` |
| **cell total** | The sum over all folds of one rep: the elpd of the whole data set for that rep. The audit scores cell totals, not single folds. | `R/audit.R` |
| **cell-total MCSE** | MCSE of the cell total of one rep. Sources, in order: IJ sidecar, per-rep `_ij` or `_total` column, else the root sum of squares (RSS) of the per-fold MCSEs. | `R/audit.R` |
| **class** | How a cell specifies its model: `brms` (brms inputs and generated Stan) or `stan` (Stan source and Stan data list). Selects the adapter. | `R/registry_models.R` |
| **composite** (`cvbridge_mm`) | A method that selects, per fold, between a plain component and a rescue component. It has no estimator; `compose_hybrids()` fills it at assembly from the component columns. `cvbridge_mm` is the only composite. | `R/registry_methods.R`, `R/audit.R` |
| **cross-density gap** | `abs(median(l1) - median(l2))` in nats, with `l1`, `l2` the bridge log-ratios at the two draw sets. It measures the overlap of the two posteriors. `> 50` is wide and the fold is suspect; `> 500` is disjoint (almost no overlap). It is not a Pareto k̂. | `R/est_bridge.R` |
| **derived audit row** (`brute_mmraw`) | A registry entry of kind `"derived"`: the audit scores it from columns that another estimator writes. `brute_mmraw` is `brute_mm` without the post-MM check; `brute_mm` writes its `*_brute_mmraw` columns. It is not a method of `run_sweep()`: `resolve_methods()` refuses it with the message "derived audit row". It is not in `"headline"`. A caller can define one outside the registry with `method_entry(kind = "derived", components = <user estimator>)`: its columns are columns of that estimator, and the audit scores it as a row of its own (`USER_GUIDE.md` §14.2). Such a row takes the classes, fold kinds and program role of its component. | `R/registry_methods.R`, `R/audit.R`, `R/registry_user_methods.R` |
| **elpd** | Expected log pointwise predictive density. Per fold, the estimated held-out log score `log p(y_fold \| y_-fold)`. The cell total is the sum over folds. | `R/registry_methods.R` |
| **estimator** | A method that a worker computes. It returns a named list of scalars whose names equal its `columns`. `method_ids("estimator")` lists the 28 built-in estimators. The other method kinds are composite and derived audit row. | `R/registry_methods.R` |
| **fold** | One held-out unit: one observation (LOO) or one group (LOGO). Fold ids are `1:n_folds`; for LOGO, groups are in `sort(unique(group))` order. | `R/folds.R` |
| **fold kind** (`fold_kind`) | `loo` or `logo`: what one fold leaves out. A method declares the fold kinds it is valid on. A method id has no fold kind; the cell gives it. | `R/registry_models.R`, `R/registry_methods.R` |
| **fold refit** | An MCMC fit of the model without the observations of one fold. Brute force, the CV bridge and the integrated brute force use it. | `R/adapter.R`, `R/memo.R` |
| **Gauss–Hermite** | Quadrature rule for a Gaussian-weighted integral. The integrated Stan programs use it to marginalize a group effect; the node count is the cell's `adapter_opts$gh_nodes` (`adapter_opts$marg_gh_nodes` for the `marg` program). | `R/quadrature.R`, `R/adapter_integrated.R` |
| **headline** | Method-selection keyword: every estimator that is valid on the cell's class and fold kind and whose Stan program the cell ships. Composites, derived audit rows and the estimators with `headline = FALSE` are not in it: the plain Laplace ids (`*_int_la`; the default is the ISC variant `*_int_la_isc`) and every user method. | `R/registry_methods.R` |
| **IJ MCSE** | Covariance-aware infinitesimal-jackknife cell-total MCSE. It sums the per-draw influences of all folds before squaring, so it keeps the cross-fold covariance. The per-fold RSS understates the cross-rep SD 1.4 to 2 times for the PSIS family. | `R/diagnostics.R`, `R/worker.R` |
| **integrated LOO / integrated log score** | Held-out score with the group-level parameter `b_g` integrated out: `log ∫ p(y_g \| θ, b_g) p(b_g \| θ) db_g`. The `int` program computes it in generated quantities; PSIS or another estimator then handles the global parameters. | `R/est_integrated.R`, `R/est_integrated_cv.R` |
| **integration mode** (`an`, `la`, `qu`) | How the group effect is integrated: `an` analytic, `la` embedded Laplace approximation, `qu` one-dimensional quadrature. A cell lists its modes in `integration`. A cell with an `int` program must declare `integration`; a LOO cell declares one mode. | `R/registry_models.R`, `R/adapter_integrated.R` |
| **ISC** (importance-sampling correction) | Method `psis_int_la_isc`. For each posterior draw and group, it estimates the group marginal by importance sampling against the Laplace normal, then runs PSIS-LOGO on the corrected matrix. It needs the cell's `isc` program. Stan engine only. | `R/est_isc.R` |
| **Jensen bias predictor** | Predicted bias of a log-mean estimate caused by Jensen's inequality, about `±mcse_log^2 / 2` per fold. Its fold sum predicts the cell-total bias. Columns `bias_jensen_*`. | `R/diagnostics.R` |
| **joint log score** | Log score of several observations together, `log p(y_S \| ...)`. A LOGO fold uses the joint score of all observations of the group. | `R/est_psis.R`, `R/folds.R` |
| **LOGO** | Leave-one-group-out cross-validation. Fold count = number of groups. | `R/folds.R` |
| **LOO** | Leave-one-observation-out cross-validation. Fold count = number of observations. | `R/folds.R` |
| **marginal model** | A Stan model that integrates out the varying effects inside the model block. The cell's `marg` program. On a LOO cell (`roaches`) it integrates them out per observation (`psis_marg`); on a LOGO cell (`pupil_group`, `pupil_sigma_group`) per group (`brute_marg`, `mlbridge_marg`, `cvbridge_marg`). | `R/adapter_integrated.R`, `R/est_integrated_cv.R` |
| **MCSE** | Monte Carlo standard error of an estimate, from the finite number of draws. Per-fold columns `mcse_<id>`. | `R/diagnostics.R` |
| **method** | One entry of `METHOD_REGISTRY`: an id, a family, a kind (estimator, composite or derived), a column contract and a configuration. 30 entries: 28 estimators, 1 composite, 1 derived audit row. A user method is an entry of the same form outside the registry. | `R/registry_methods.R` |
| **method family** | The group of methods that one estimator module implements: `psis`, `mm`, `mixis`, `bridge`, `brute` and `integrated`. The family `user` holds the methods outside the package and has no module. `METHOD_FAMILIES` lists every family. | `R/registry_methods.R` |
| **method id** | `<estimator>[_<variant>][_<rescue>][_<integration>]`. Estimator: `psis`, `mixis`, `cvbridge`, `mlbridge`, `brute`. Variant: `bal`. Rescue: `mm` (MM on the folds that the rule of the method selects) or `mmall` (MM on every fold). Integration: `int_an`, `int_qu`, `int_la`, `int_la_isc` (GQ-integrated log-likelihood) or `marg` (a fitted marginal model); no integration token means conditional. The id is the suffix of the method's columns. The derived audit row `brute_mmraw` is outside this grammar. | `R/registry_methods.R` |
| **methods file** | An R file outside the package that assigns a list of `method_entry()` results to `methods`. `read_methods()` reads it (in the scripts: `--methods-file`). Every entry is an estimator of family `"user"`. The file runs in an environment whose parent is `baseenv()` and calls `method_entry()`, the estimator helpers and another package with `pkg::fun`. `USER_GUIDE.md` section 14 gives the entry rules and the helpers. The result carries the absolute path of the file in its attribute `file`, and every entry carries it in its own attribute `methods_file`. A subset (`my["is_raw"]`) and a mixed list (`c(list("psis"), my)`) therefore still name the file. | `R/registry_user_methods.R` |
| **mixture IS** (`mixis`) | Mixture importance sampling (Silva and Zanella 2024). One extra MCMC run per rep samples `q_mix(θ) ∝ p(θ \| y) Σ_j alpha_j / p(y_j \| θ)`; the estimates of all folds are then closed-form. The mixture model is the cell's `mixis` program, or a data flag of the base program. | `R/est_mixis.R` |
| **moment matching** (MM) | Implicit adaptive importance sampling (Paananen et al. 2021): affine transforms of the draws that match the moments of the fold posterior. `psis_mm` and `psis_mm_int_<m>` use a copy of `loo::loo_moment_match()` whose PSIS steps take the tail length of the setting `tail_reff` (`R/est_mm_loo_copy.R`); `brute_mm` uses `iwmm`; `cvbridge_mmall` uses a mean shift. | `R/est_mm.R`, `R/est_mm_loo_copy.R`, `R/est_bridge.R` |
| **moment-matching trigger** | The per-fold test of `brute_mm` that selects the folds for MM: MM runs on a fold when `abs(bias_jensen_truncgpd_brute_hybrid) > bias_gate` or `k_brute > k_gate` (both 1). The bias input is the default (relESS) column. `brute_mm` keeps the result only when the post-MM check passes. Function `.lb_bf_mm_trigger()`. | `R/est_bridge.R` |
| **Pareto k̂** | Shape estimate of a generalized Pareto distribution fitted to the right tail of importance ratios or of a summand. Package convention: `r_eff = 1`, right tail, raw (not smoothed) input. Threshold `> 0.7`. Columns `k_*`. Code comments write Pareto-k. | `R/diagnostics.R` |
| **post-MM check** | The k̂ test after MM in `brute_mm`: `brute_mm` keeps the MM value only when the post-MM functional k̂ is `<= 0.7`. | `R/est_bridge.R` |
| **program role** (`programs`) | The name of an extra Stan program in the `programs` field of a cell: `mixis` (mixture program; `adapter_opts$mixis_mode` then defaults to `"separate_stan"`), `int` (integrate-loo program, generated quantities only), `isc` (ISC shell), `marg` (marginal model). `METHOD_PROGRAM_ROLES` lists them. A method with `requires_program` runs only on a cell that declares that role. | `R/registry_models.R`, `R/registry_methods.R` |
| **PSIS** | Pareto-smoothed importance sampling (Vehtari et al. 2017, 2024) with the full-data draws as proposal. Method `psis` on LOO and LOGO; on a LOGO cell the fold log-likelihood is the group sum, and `psis` does not integrate out the group effects. | `R/est_psis.R`, `R/diagnostics.R` |
| **r_eff** | Relative efficiency `ESS / S` of a draw series. The PSIS smoothing uses `r_eff = 1`. The per-fold MCSE then divides by the `r_eff` of the influence series of the fold estimate, clipped to [1e-3, 1]; the `_loopkg` variant uses the per-observation `r_eff` of the likelihood. | `R/diagnostics.R` |
| **reference** | The method whose per-fold value, averaged over reps, is the target of the audit for one cell. A cell declares it as `reference = list(method, S)`; `NULL` for a cell without a reference. | `R/registry_models.R`, `R/audit.R` |
| **relESS** | Relative effective sample size `ESS / S` of a brute-force summand, clipped to [1e-3, 1]: the by-chain `ess_basic()` of the influence series of the estimate (for a plain mean, of the likelihood values). The brute-force truncGPD MCSE divides the variance by `S relESS`; the `_sdiv` columns divide by `S`. | `R/diagnostics.R` |
| **rep** (`rep_id`) | One independent replication of the whole cell: new MCMC seeds for every fit. Rep ids are `1:reps`. | `R/worker.R`, `R/fit.R` |
| **resources** (`resources`) | The memory, wall time and cores of one daemon of a cell: a list with `mem`, `time`, `cpus`. Local runs use it too. Constants: `RESOURCES_SMALL` (16G, 6 h, 2 cores), `RESOURCES_DEFAULT` (16G, 12 h, 4 cores), `RESOURCES_LARGE` (32G, 12 h, 4 cores). | `R/registry_models.R` |
| **RQMC** | Randomized quasi-Monte Carlo. In `psis_int_la_isc`, the inner IS points come from a randomized lattice, with `r` independent replicates and a split-normal proposal. | `R/est_isc.R` |
| **S** | Total post-warmup draws of a fit, over all chains. Methods run at `S = 4000`; references at `S = 16000`. | `R/registry_models.R`, `R/worker.R` |
| **`tail_reff`** | Config key of `psis_mm` and `psis_mm_int_<m>`: the relative efficiency that sets the PSIS tail length inside moment matching. `"one"` (default) is the `r_eff = 1` rule of every other PSIS value of the package; `"ess"` is the ESS-based `r_eff` of the fold, the rule of `loo::loo_moment_match()`. It changes the reported values, so the sweep manifest records it in `method_settings` and a resume with another value stops. | `R/est_mm.R`, `R/est_mm_loo_copy.R`, `R/sweep_cli.R` |
| **truncated GPD** (truncGPD) | A generalized Pareto tail fit, truncated at `tau_eff = min(tau_phys, tau_M)` (`tau_M = (1 - 0.95^(1/M))^(-k)`, the 0.95 quantile of the largest of the `M` tail draws) and combined with the empirical bulk. It gives a Pareto-corrected MCSE and a Jensen bias predictor for `log(mean(exp(x)))`. | `R/diagnostics.R` |
| **user method** | An estimator that the caller defines with `method_entry()` outside the package, usually in a methods file. Its `family` is `"user"` and its `kind` is `"estimator"` or `"derived"` (a derived audit row of one of its estimators; no sweep runs that row). Its columns carry its id (`elpd_<id>`, `mcse_<id>`, and a diagnostic such as `k_<id>`). The caller gives the entry in the `methods` argument of `run_sweep()`, `plan_sweep()`, `check_cell()` or `build_audit()`. loobench registers the entry for that call, and a sweep sends it to its daemons in the task runtime. The keyword `"headline"` never selects it; the caller names its id. The audit scores it together with the built-in methods: it applies the `%flag` rule of the `flag` field (§4.1, `AUDIT.md` §3.2), gives the method no bias predictor, and takes the per-fold RSS as the cell-total MCSE, or the column that the entry names in `mcse_total` (`AUDIT.md` §2.4). The sweep manifest records the definition and an md5 of it. A launch into a sweep directory stops in three cases: another recorded definition of the id, output with `elpd_<id>` and no recorded definition, or a column that another method of the manifest also writes. | `R/registry_user_methods.R` |

## 2. Infrastructure terms

| term | meaning | defined in |
|---|---|---|
| **%flag** (`pct_flagged`) | Percentage of fold records on which the method's primary per-fold diagnostic fires (§4.1). | `R/audit.R` |
| **adapter** | A list of functions that hides the class of a cell: data load, Stan source, full fit, fold refit, mixture fit, log-likelihood, unconstrain and log density. `adapter_for(class)` returns it. | `R/adapter.R` |
| **arm** | One sweep directory `<cell>/S<S>[_<tag>]`, named by its tag (the `_<tag>` suffix), for example `slow`, `fast`, `ref`, `ij`. The methods of one cell at one `S` can be in several arms. For scoring, the audit selects the `ij` arm last. A part of a composite is a component, not an arm. | `R/io.R`, `R/audit.R` |
| **audit table** | One row per (cell, method) at one method `S`, scored against the cell reference. `audit_table()` builds it. Columns in §4. | `R/audit.R` |
| **audit build** (`build_audit()`) | The R call that builds the audit table, the markdown report and (with `drift = TRUE`) the drift table from a results root. It writes them to files. It returns an `lb_audit_result` (`status`, `table`, `scored`, `skipped`); `as.data.frame()` gives the table. `exec/build_audit.R` calls it. | `R/audit_build.R` |
| **batch** | The folds of one task. Fast methods: one task per rep. Slow methods: `ceiling(n_folds / 8)` folds per task, unless the caller sets `batch_size`. | `R/master.R`, `R/folds.R` |
| **controls file** | `master_controls[_<tag>].R` in the sweep directory. The master re-reads it on each respawn tick; it can change pool size, walltime and retry settings of a running sweep. A new launch rewrites it with the command-line values and logs each old value that differs. | `R/master.R` |
| **daemon** | One `mirai` process, normally in its own SLURM job. It runs the tasks that the master sends; the worker function `run_task()` runs inside it. The names `--workers`, `N_WORKERS`, worker cap (the maximum number of daemons) and worker-h (`est_worker_h`, daemon hours) count daemons. | `R/master.R`, `R/cluster.R` |
| **diag_OK** | Audit code that tells if the per-fold diagnostic fired when it should: `YES`, `TP`, `FP`, `high-sd-noflag`, `NO`, `N/A` (§4). | `R/audit.R` |
| **drift table** | One row per cell: does the cross-rep SD of the reference cell total shrink by `sqrt(S)` from `S = 4000` to `S = 16000`? `reference_drift()` builds it (§4.2). | `R/audit.R` |
| **fit bundle** | The object every estimator receives: `fit`, `model`, `standata`, `draws`, `log_lik`, `diag` (sampler diagnostics, init kind) and `meta` (`cell`, `rep_id`, `target`, `S`, `seed`). Class `lb_bundle`. | `R/fit.R` |
| **fold checkpoint** | `<sweep dir>/<cell>_rep<NNN>_folds/fold<NNNN>.rds`: the one-row frame of one fold, written after all methods of the fold succeed. A fold with any failed method writes nothing. The checkpoints of one rep are in its checkpoint directory `<cell>_rep<NNN>_folds/`. | `R/worker.R`, `R/io.R` |
| **heartbeat** | `<sweep dir>/_master_heartbeat`. The master rewrites it on each poll with time, process id and task counts. It shows if the master is running. | `R/master.R` |
| **id map** (read-time id map) | The two tables `inst/manifest/method_id_map.csv` and `inst/manifest/column_map.csv`. Every reader of a per-rep file, a fold checkpoint or an IJ sidecar applies them. The reader then reads a file with old method ids under the new names (§6). The readers rewrite no stored file. | `R/id_alias.R` |
| **IJ sidecar** | `<sweep dir>/<cell>_rep<NNN>_ij.rds`: the rep-level IJ MCSE of the CV-bridge methods, and of `psis_mm`, `psis_mm_int_<m>` and `cvbridge_int_<m>` from a sweep with `config$ij_mcse = TRUE`. A fold contributes a length-`S` influence vector, so this value cannot be a column. | `R/worker.R`, `R/io.R` |
| **per-draw IJ sidecar** | `<sweep dir>/<cell>_rep<NNN>_ijdraws.rds`, written when the fold IJ terms of `cvbridge` carry per-draw records (`config$ij_mcse = TRUE` and `config$ij_draws = TRUE`): per component (`cvbridge`, `cvbridge_mmall`) and per fold, the log-ratio inputs `l1` (refit draws) and `l2` (full-fit draws, can hold `-Inf`) of the bridge, the refit chain count and the mean shift `delta` of the MM component. The bridge on `l1` and `l2` gives the IJ influence vectors again, so a diagnostic of the influence terms needs no new fit. The MM component also has the block-shift records `batch$K4` and `batch$K8` (`K`, the inputs with one shift per contiguous block of draws, the shifts, and the block sizes `blocks_loo` and `blocks_full`), for the variance that comes from the estimate of the shift; `incomplete` names a component whose block-shift records are missing on some folds. A component enters only when every fold has its record. | `R/worker.R`, `R/io.R` |
| **fit-diagnostic sidecar** | `<sweep dir>/<cell>_rep<NNN>_fitdiag.rds`: the convergence statistics of the mixture fit(s) of one rep over every parameter (generated quantities excluded) and `lp__` (worst rhat, smallest `ess_bulk` and `ess_tail`, the `lp__` values, the variable counts, `bundle$diag`), and the MCMC ESS and Kish ESS of the common weight `u` of each MixIS method. Rep-level properties of a fit, so not columns. | `R/worker.R`, `R/io.R` |
| **draws sidecar** | `<sweep dir>/<cell>_rep<NNN>_draws.rds`, written only by a sweep with `--keep-draws`: the per-draw held-out log-likelihood of every fold at the full-fit draws (`log_lik_full`, `S x n_folds`) and, where `brute` ran, at the fold-refit draws with the physical and full-data bounds (`brute`). Where integrated methods ran, also the integrated held-out log-likelihood per mode at the full-fit draws (`int`) and per integrated brute-force method at its refit draws with the bounds (`brute_int`). A diagnostic of the per-draw values then needs no new fit. `assemble_per_rep()` writes it before it prunes the checkpoints. | `R/draws.R`, `R/io.R` |
| **launch** | One start of a master on a sweep. A sweep that resumes has several launches. Each launch rewrites the sweep manifest and the controls file. | `R/sweep_run.R`, `R/master.R` |
| **manifest** | (1) `inst/manifest/data_files.csv` and `stan_files.csv`: shipped assets with size and SHA-256. (2) `inst/manifest/sweeps.csv`: the planned sweeps per cell. (3) `inst/manifest/method_id_map.csv` and `column_map.csv`: the id map. (4) `_sweep_manifest.json`: what one sweep resolves to. It records the cells, methods, `S`, reps, root, site, git SHA, sampler settings, the method settings that change the values (`method_settings`, today the `tail_reff` of each moment-matching method), the commit of each development checkout in `dev_deps`, and the entry of a user cell. | `R/master.R`, `R/sweep_cli.R`, `R/id_alias.R` |
| **master** | The process that controls a sweep. It builds the tasks, keeps the daemon pool at its target size, requeues failed or declined tasks, assembles per-rep files and prunes checkpoints. | `R/master.R` |
| **memo** | A per-task cache (an environment) that the estimators of a fold share: data, log-likelihood matrix, fold refit, mixture fit. `run_task()` deletes the fold-level keys after it writes the fold checkpoint. | `R/memo.R` |
| **per-rep file** | `<sweep dir>/<cell>_rep<NNN>.rds`: all fold rows of one rep. `assemble_per_rep()` assembles it from the fold checkpoints. | `R/worker.R`, `R/io.R` |
| **protected root** | A directory that `loobench` never writes into. `safe_saveRDS()` and `write_sweep_manifest()` refuse a destination inside one. | `R/io.R`, `R/config.R` |
| **rep fit cache** | A per-process cache of the rep-level fits (mixture, marginal, integrated). `run_task()` clears it at the start of each task. | `R/adapter_integrated.R` |
| **results root** | The directory that holds all sweep directories: `lb_config()$refs_root`, default `refs_loobench`. | `R/config.R` |
| **run_task** | The one worker function. It runs one task: one full fit, then every selected method on every fold of the batch, then one checkpoint per fold. | `R/worker.R` |
| **safe_saveRDS** | The only writer near a results tree. It removes a symlink at the destination, refuses a protected root, and writes through a temporary file. | `R/io.R` |
| **sampler arguments** (sampler patch) | The cmdstanr `$sample()` arguments that a sweep call gives: `chains`, `iter_warmup`, `adapt_delta`, `max_treedepth`, `sig_figs` and other arguments through `...`. The daemon merges them over the cell's `sampling` and sets `iter_sampling = S / chains`. The sweep call refuses the arguments that loobench sets itself, and `thin` (`LB_SAMPLE_RESERVED`: for example `data`, `seed`, `init`, `output_dir`). The sweep manifest records the settings; a resume with other settings stops. `sig_figs` is the CSV precision: the CmdStan default is 8 digits, a cell one of whose programs declares a `cholesky_factor_corr` parameter runs with 18 (`LB_SIG_FIGS_CHOLESKY`, `sampling_for()`), and a record without the field reads as the CmdStan default. The value also sets the precision of the Pathfinder run whose draws become the inits. | `R/sweep_sampler.R`, `R/registry_models.R` |
| **schema** | The required column set of a method selection: the key columns plus the `columns` of every estimator. `assert_schema()` checks it after each save and never stops. | `R/schema.R` |
| **site** (site entry, site file) | Where the daemons of a sweep run. `local`: on this machine. A SLURM site is a site entry (`site_entry()`, class `lb_site`): name, `#SBATCH` account, partition and extra lines, shell setup lines, R library, CmdStan path and per-job temporary directory. A site file assigns one to `site`; `read_site()` reads it. A built-in site is a site file `<name>.R` in the directory `LOOBENCH_SITE_DIR` or in `inst/sites/` of the checkout. The package contains no built-in site; `inst/examples/site_slurm.R` is an example. `cluster_config_for()` turns a site into the sbatch preamble of each daemon. `sweep_job_script()` turns it into a job script that runs one sweep in one allocation (master and local daemons). | `R/site.R`, `R/cluster.R`, `R/sweep_job.R` |
| **sweep** (`run_sweep()`) | One run of the selected methods on every requested rep of the selected cells. `run_sweep()` starts it from R; `exec/run_sweep.R` from the command line. Both call the same planner and body. It returns an `lb_sweep_result` (`status` `complete`, `partial`, `failed` or `dry run`; `exit_status` 0, 2, 1; `cells` with the reps done and the directory). The same call resumes a sweep. | `R/sweep.R`, `R/sweep_run.R` |
| **sweep plan** (`plan_sweep()`) | What `run_sweep()` would run with the same arguments: cells, fold counts, methods, `S`, tasks, batch size, workers and SLURM sizing. It writes nothing. Class `lb_sweep_plan`. | `R/sweep.R`, `R/sweep_cli.R` |
| **sweep directory** | `<results root>/<cell>/S<S>[_<tag>]`. One convention for every class. | `R/io.R` |
| **task** | One unit of dispatch: `(cell, rep_id, fold_set)` plus the method list. A task never mixes reps. | `R/master.R`, `R/worker.R` |
| **verdict** | Audit grade of the bias of the cell total: `OK`, `high-sd`, `borderline`, `BAD` (§4). | `R/audit.R` |
| **walltime guard** | Before each fold, the worker compares the expected fold time with the SLURM time left. If the fold cannot finish, the task stops with `lb_walltime` and the master requeues the remaining folds. | `R/worker.R` |

## 3. Per-fold columns

Each estimator writes the columns of its registry entry.  Prefixes
have fixed roles: `elpd_` point estimate, `mcse_` Monte Carlo SE, `k_`
Pareto k̂, `k_w_` / `k_F_` post-MM weight / functional k̂, `gap_`
cross-density gap, `bias_` Jensen bias predictor, `mm_` moment-matching
flag, `la_isc_` ISC provenance, `n_lp_inf_` count of draws with a
non-finite log value (after MM; for `cvbridge_int_<m>`, the draws that
the bridge leaves out).  Rows are alphabetical in each table.

### 3.1 Key columns

Every per-fold frame has these columns, for any method selection
(`KEY_COLUMNS`, `R/schema.R`).  `R/worker.R` writes them.  The frame
order is `cell, rep_id, fold, S, fit_full_*, fit_mix_init_kind`.

| column | meaning | method(s) |
|---|---|---|
| `cell` | Cell id. | all |
| `fit_full_init_kind` | Initialization of the full fit: `pathfinder` or `random` (fallback). | all |
| `fit_full_min_ebfmi` | Smallest E-BFMI over the chains of the full fit. | all |
| `fit_full_n_divergent` | Number of divergent transitions in the full fit. | all |
| `fit_full_n_max_treedepth` | Number of transitions at the maximum tree depth in the full fit. | all |
| `fit_mix_init_kind` | Initialization of the mixture fit; NA when the task ran no mixture fit. | all |
| `fold` | Fold id, `1:n_folds`. | all |
| `rep_id` | Rep id. | all |
| `S` | Post-warmup draws of the full fit (chains × iterations). | all |

### 3.2 PSIS

`psis` runs on LOO and LOGO cells.  On a LOGO cell the fold
log-likelihood is the group sum, and `psis` does not integrate out
the group effects.

| column | meaning | method(s) |
|---|---|---|
| `bias_jensen_truncgpd_psis` | Jensen bias predictor, truncGPD on the raw ratios, `p_max = Inf`, scaled by `1 / r_eff`. | `psis` |
| `elpd_psis` | PSIS-LOO elpd (LOO cell) or PSIS-LOGO elpd (LOGO cell) of the fold. | `psis` |
| `k_psis` | Pareto k̂ of the PSIS ratios. | `psis` |
| `mcse_psis` | Per-fold MCSE: delta form of the influence series of the PSIS weights, with its `r_eff` clipped to [1e-3, 1]. | `psis` |
| `mcse_psis_loopkg` | Per-fold MCSE of the loo package (loo Eq. 6, corrected with the `r_eff` of the likelihood). A comparison variant. | `psis` |
| `mcse_psis_ij` | IJ cell-total MCSE. Per-rep scalar. | `psis` |

### 3.3 Moment matching on PSIS

`psis_mm` runs on LOO and LOGO cells.

| column | meaning | method(s) |
|---|---|---|
| `bias_jensen_truncgpd_psis_mm` | Jensen term `+ mcse_tg² / (2 r_eff)` of the truncGPD fit of the post-MM integrand, `p_max = Inf`, with `r_eff` the influence r_eff of the post-MM weighted estimate; NA where MM did not run or no log-likelihood pairs with the post-MM weights. Not a bias predictor; the audit does not read it. | `psis_mm` |
| `bias_jensen_truncgpd_psis_mm_wlik` | The same term with `r_eff = ESS_mean(w lik) / S`. A variant. | `psis_mm` |
| `elpd_psis_mm` | Post-MM elpd where MM ran (`k_psis > 0.7`), else the PSIS elpd. | `psis_mm` |
| `k_F_psis_mm` | Post-MM Pareto k̂ of the integrand `w_s p(y \| θ_s)` (functional side). | `psis_mm` |
| `k_psis_mm` | `max(k_w, k_F)` where MM ran, else `k_psis`. | `psis_mm` |
| `k_w_psis_mm` | Post-MM Pareto k̂ of the importance weights. | `psis_mm` |
| `mcse_psis_mm` | MCSE of the reported value: delta form of the post-MM influence series where MM ran. NA on a fold where MM ran and no recorded log-likelihood pairs with the post-MM weights (`mcse_psis_mm_loopkg` stays finite there). | `psis_mm` |
| `mcse_psis_mm_loopkg` | loo's MCSE of the reported value (as loo returns it where MM ran). A comparison variant. | `psis_mm` |
| `mm_psis_mm_applied` | `TRUE` when MM ran on the fold. | `psis_mm` |

### 3.4 Brute force

`brute_mm` writes two column sets.  The `*_brute_mm` columns are the
checked result: the MM value where the moment-matching trigger fired
and the post-MM check passed, the `brute` value elsewhere.  The
`*_brute_mmraw` columns are the unchecked MM value: the MM value on
every fold where the trigger fired.  The audit scores them as the
derived audit row `brute_mmraw`.

The truncGPD MCSE and bias columns divide the variance by `S relESS`.
Each has an `_sdiv` variant with the divisor `S`: `mcse_*_sdiv =
mcse * sqrt(relESS)`, `bias_*_sdiv = bias * relESS`.  The audit and the
trigger read the default columns.

| column | meaning | method(s) |
|---|---|---|
| `bias_jensen_truncgpd_brute` | Jensen bias predictor, truncGPD at the physical bound of the likelihood. | `brute` |
| `bias_jensen_truncgpd_brute_hybrid` | Same GPD fit at the hybrid bound `min(physical, max_s exp(ll_full_s))`. The audit bias predictor and an input of the moment-matching trigger. | `brute` |
| `bias_jensen_truncgpd_brute_sdiv`, `bias_jensen_truncgpd_brute_hybrid_sdiv` | The two predictors with the divisor `S` instead of `S relESS`. | `brute` |
| `bias_jensen_truncgpd_brute_mmraw_sdiv` | The post-MM predictor with the divisor `S`. | `brute_mm` (row `brute_mmraw`) |
| `bias_jensen_truncgpd_brute_mmraw` | Jensen bias predictor of the post-MM summand, `p_max = Inf`; NA where MM did not run. | `brute_mm` (row `brute_mmraw`) |
| `elpd_brute` | `log mean_s exp(ll_s)` on the fold refit's held-out log-likelihood. | `brute` |
| `elpd_brute_mm` | Post-MM (`iwmm`) value where the moment-matching trigger fired and the post-MM check passed, else `elpd_brute`. | `brute_mm` |
| `elpd_brute_mmraw` | Post-MM value where the moment-matching trigger fired, else the plain value. | `brute_mm` (row `brute_mmraw`) |
| `k_brute` | Pareto k̂ of the raw held-out per-draw likelihood. | `brute` |
| `k_brute_mm` | `max(k_w, k_F)` of the MM run where `mm_brute_mm_applied`, else `k_brute`. | `brute_mm` |
| `k_brute_mmraw` | `max(k_w, k_F)` of the MM run where the moment-matching trigger fired, else `k_brute`. | `brute_mm` (row `brute_mmraw`) |
| `k_truncgpd_brute` | Shape of the truncGPD fit (dangerous-fold rule). | `brute` |
| `k_truncgpd_brute_mmraw` | Shape of the post-MM truncGPD fit; NA where MM did not run. | `brute_mm` (row `brute_mmraw`) |
| `mcse_brute` | Plain MCSE (delta form, `w_s = 1/S`, influence `r_eff`). | `brute` |
| `mcse_brute_lognormal` | Plain MCSE, loo Eq. 6 log-normal form. A variant. | `brute` |
| `mcse_brute_mm` | MCSE of the checked value. | `brute_mm` |
| `mcse_brute_mm_lognormal` | Log-normal variant of `mcse_brute_mm`. | `brute_mm` |
| `mcse_brute_mmraw` | MCSE of the unchecked value. | `brute_mm` (row `brute_mmraw`) |
| `mcse_brute_mmraw_lognormal` | Log-normal variant of `mcse_brute_mmraw`. | `brute_mm` (row `brute_mmraw`) |
| `mcse_truncgpd_brute` | truncGPD MCSE at the physical bound. | `brute` |
| `mcse_truncgpd_brute_hybrid` | truncGPD MCSE at the hybrid bound. The audit per-fold MCSE. | `brute` |
| `mcse_truncgpd_brute_mmraw` | truncGPD MCSE of the post-MM summand; NA where MM did not run. | `brute_mm` (row `brute_mmraw`) |
| `mcse_truncgpd_brute_sdiv`, `mcse_truncgpd_brute_hybrid_sdiv`, `mcse_truncgpd_brute_mmraw_sdiv` | The truncGPD MCSEs with the divisor `S` instead of `S relESS`. | `brute`, `brute_mm` |
| `rel_ess_truncgpd_brute` | relESS of the truncGPD pair: `(mcse_truncgpd_brute_sdiv / mcse_truncgpd_brute)^2`. | `brute` |
| `rel_ess_truncgpd_brute_mmraw` | relESS of the post-MM truncGPD pair (influence series of the weighted estimate; by halves after the iwmm split step, METHODS.md §1.4); NA where MM did not run. | `brute_mm` (row `brute_mmraw`) |
| `mm_brute_mm_applied` | `TRUE` when the moment-matching trigger fired and the post-MM check passed. | `brute_mm` |

For the folds without MM, the audit reads the `brute` columns of the
same arm (the truncGPD MCSE and the bias predictor of `brute_mm` and
`brute_mmraw`).

### 3.5 CV bridge

| column | meaning | method(s) |
|---|---|---|
| `elpd_cvbridge` | Plain CV-bridge elpd. | `cvbridge` |
| `elpd_cvbridge_mmall` | CV-bridge elpd after a mean-shift transform of the draws, on every fold. | `cvbridge_mmall` |
| `gap_cvbridge` | Cross-density gap of the plain bridge, nats. | `cvbridge` |
| `gap_cvbridge_mmall` | Cross-density gap of the mean-MM bridge, nats. | `cvbridge_mmall` |
| `mcse_cvbridge` | Bridge MCSE (ESS of both draw sets, delta form, sample derivative `d_check`). | `cvbridge` |
| `dcheck_ratio_cvbridge` | Sample derivative over expected derivative of the bridge fixed point; `mcse_cvbridge` is the expected-derivative MCSE divided by it. NA or not positive: NA fold MCSE, flagged. Also `dcheck_ratio_cvbridge_mmall`, `dcheck_ratio_cvbridge_marg`. | `cvbridge` |
| `mcse_cvbridge_lognormal` | Log-normal form of the same relative variance. A variant. | `cvbridge` |
| `mcse_cvbridge_ijfold` | Fold MCSE from the IJ influences with the `r_eff` of each side by chains: the IJ total of a cell with this fold only. Its RSS over folds is not the IJ cell total (no cross-fold covariance). A variant. Also `mcse_cvbridge_mmall_ijfold`. | `cvbridge` |
| `mcse_cvbridge_mmall` | Bridge MCSE of the mean-MM bridge. | `cvbridge_mmall` |
| `mcse_cvbridge_mmall_lognormal` | Log-normal variant of `mcse_cvbridge_mmall`. | `cvbridge_mmall` |
| `mm_cvbridge_mmall_applied` | `TRUE` when the plain bridge is suspect (bridge trust rule). | `cvbridge_mmall` |

The IJ cell-total MCSE of `cvbridge` and `cvbridge_mmall` is in the IJ
sidecar, not in a column (§2).

### 3.6 Mixture importance sampling

| column | meaning | method(s) |
|---|---|---|
| `bias_jensen_mixis` | Jensen bias predictor: per-fold `v` term plus the common-`u` term. | `mixis` |
| `bias_jensen_mixis_bal` | Same, on the balanced fit. | `mixis_bal` |
| `elpd_mixis` | Mixture-IS elpd, `log E[u] - log E[v_i]`, no smoothing. | `mixis` |
| `elpd_mixis_bal` | Same, on the balanced mixture fit. | `mixis_bal` |
| `k_mixis` | Pareto k̂ of the fold weights `v[, i]`. Supporting diagnostic (simplex-bounded). | `mixis` |
| `k_mixis_bal` | Same, balanced fit. | `mixis_bal` |
| `k_mixis_bal_common` | Common-`u` Pareto k̂, balanced fit. Per-rep scalar. | `mixis_bal` |
| `k_mixis_common` | Pareto k̂ of the common weights `u_s = 1 / m_s`. Per-rep scalar; the primary trust diagnostic. | `mixis` |
| `mcse_mixis` | Per-fold MCSE (influence function, ESS-corrected). | `mixis` |
| `mcse_mixis_bal` | Per-fold MCSE, balanced fit. | `mixis_bal` |
| `mcse_mixis_bal_total` | Joint cell-total MCSE, balanced fit. Per-rep scalar. | `mixis_bal` |
| `mcse_mixis_total` | Joint cell-total MCSE, includes the common term. Per-rep scalar. | `mixis` |

### 3.7 Integrated PSIS

`psis_int_<m>` and `psis_mm_int_<m>` run on LOO and LOGO cells with an
`int` program.  On a LOO cell they read the integrated per-observation
log-likelihood; on a LOGO cell, the integrated group log-likelihood.
`psis_int_la_isc` runs on LOGO cells with an `isc` program.
`psis_marg` runs on the LOO cell `roaches` with its `marg` program.

| column | meaning | method(s) |
|---|---|---|
| `bias_jensen_truncgpd_psis_int_an`, `bias_jensen_truncgpd_psis_int_la`, `bias_jensen_truncgpd_psis_int_qu` | PSIS Jensen bias predictor on the integrated log-likelihood, per mode. | `psis_int_<m>` |
| `bias_jensen_truncgpd_psis_int_la_isc` | Same, on the ISC-corrected Laplace matrix. | `psis_int_la_isc` |
| `bias_jensen_truncgpd_psis_marg` | Same, on the log-likelihood of the marginal model. | `psis_marg` |
| `elpd_psis_int_an`, `elpd_psis_int_la`, `elpd_psis_int_qu` | Integrated PSIS-LOO or PSIS-LOGO elpd, per mode. | `psis_int_<m>` |
| `elpd_psis_int_la_isc` | PSIS-LOGO elpd on the ISC-corrected Laplace matrix. | `psis_int_la_isc` |
| `elpd_psis_marg` | PSIS-LOO elpd on the fitted marginal model (roaches). | `psis_marg` |
| `k_psis_int_an`, `k_psis_int_la`, `k_psis_int_qu` | Pareto k̂, per mode. | `psis_int_<m>` |
| `k_psis_int_la_isc` | Pareto k̂ of the outer PSIS on the corrected matrix. | `psis_int_la_isc` |
| `k_psis_marg` | Pareto k̂. | `psis_marg` |
| `la_isc_engine_used` | Engine that ran the correction; always `stan`. | `psis_int_la_isc` |
| `mcse_psis_int_an`, `mcse_psis_int_la`, `mcse_psis_int_qu` | Per-fold MCSE, per mode (as `mcse_psis`). | `psis_int_<m>` |
| `mcse_psis_int_an_loopkg`, `mcse_psis_int_la_loopkg`, `mcse_psis_int_qu_loopkg` | loo variant of the per-fold MCSE, per mode. | `psis_int_<m>` |
| `mcse_psis_int_an_ij`, `mcse_psis_int_la_ij`, `mcse_psis_int_qu_ij` | IJ cell-total MCSE, per mode. Per-rep scalar. | `psis_int_<m>` |
| `mcse_psis_int_la_isc` | Per-fold PSIS MCSE. | `psis_int_la_isc` |
| `mcse_psis_int_la_isc_loopkg` | loo variant of the per-fold PSIS MCSE. | `psis_int_la_isc` |
| `mcse_psis_int_la_isc_ij` | IJ cell-total MCSE on the corrected matrix. Per-rep scalar. | `psis_int_la_isc` |
| `mcse_psis_marg` | Per-fold MCSE. | `psis_marg` |
| `mcse_psis_marg_loopkg` | loo variant of the per-fold MCSE. | `psis_marg` |

Integrated PSIS with moment matching (METHODS.md): the columns
of `psis_mm` (§3.3), with the method id as suffix, plus
`n_lp_inf_<id>`. `<id>` is one of `psis_mm_int_an`, `psis_mm_int_la`,
`psis_mm_int_qu`, `psis_mm_int_la_isc`.

| column | meaning | method(s) |
|---|---|---|
| `bias_jensen_truncgpd_<id>` | Jensen term of the truncGPD fit of the post-MM summand, where MM ran, divided by the influence r_eff of the post-MM weighted estimate; `NA` elsewhere. The audit does not read it. | `<id>` |
| `bias_jensen_truncgpd_<id>_wlik` | The same term divided by `ESS_mean(w lik) / S`. A variant. | `<id>` |
| `elpd_<id>` | MM elpd on the integrated fold log-likelihood where MM ran, the plain integrated PSIS elpd elsewhere. | `<id>` |
| `k_<id>` | `max(k_w, k_F)` where MM ran, the plain integrated `k̂` elsewhere. | `<id>` |
| `k_F_<id>` | Post-MM functional k̂, on the draws with nonzero post-MM weight. | `<id>` |
| `k_w_<id>` | Post-MM k̂ of the weights; the audit flag where MM ran. | `<id>` |
| `mcse_<id>` | Post-MM delta-form MCSE where MM ran, the plain integrated MCSE elsewhere. NA on a fold where MM ran and no recorded log-likelihood pairs with the post-MM weights (`mcse_<id>_loopkg` stays finite there). | `<id>` |
| `mcse_<id>_loopkg` | loo's MCSE where MM ran (no second `r_eff` correction), the plain loo variant elsewhere. | `<id>` |
| `mm_<id>_applied` | `TRUE` when MM fired and the run finished. A failed run is `FALSE` (passthrough). | `<id>` |
| `n_lp_inf_<id>` | Count of draws with a `-Inf` log density after moment matching (a Stan domain exception); 0 where MM did not run. | `<id>` |

### 3.8 Integrated brute force

The columns of `brute` (§3.4), with the method id as suffix.  `<id>`
is one of `brute_int_an`, `brute_int_la`, `brute_int_qu` (fold refit,
then the integrated score per mode, with the `int` program),
`brute_int_la_isc` (the same refit, then the ISC-corrected Laplace
score of the held-out group, with the `isc` program) and `brute_marg`
(the marginal model refitted without the group, with the `marg`
program).  LOGO cells only.

| column | meaning | method(s) |
|---|---|---|
| `bias_jensen_truncgpd_<id>` | Jensen bias predictor at the physical bound. For `brute_marg`: `p_max = Inf`, and the audit bias predictor. | `<id>` |
| `bias_jensen_truncgpd_<id>_hybrid` | Jensen bias predictor at the hybrid bound; the audit bias predictor for `brute_int_<m>`. `NA` for `brute_marg` (no bound). | `<id>` |
| `elpd_<id>` | `log mean_s M_g(θ_s)` over the refit draws, with `M_g` the integrated group likelihood. | `<id>` |
| `k_<id>` | Pareto k̂ of the raw per-draw integrated likelihood. | `<id>` |
| `k_truncgpd_<id>` | Shape of the truncGPD fit; the k of the audit flag rule. | `<id>` |
| `mcse_<id>` | Plain MCSE; the audit per-fold MCSE. | `<id>` |
| `mcse_<id>_lognormal` | Log-normal variant of the plain MCSE. | `<id>` |
| `mcse_truncgpd_<id>` | truncGPD MCSE at the physical bound. | `<id>` |
| `mcse_truncgpd_<id>_hybrid` | truncGPD MCSE at the hybrid bound. | `<id>` |
| `*_truncgpd_<id>_sdiv`, `*_truncgpd_<id>_hybrid_sdiv` | The four truncGPD MCSE and bias columns with the divisor `S` instead of `S relESS`. | `<id>` |
| `rel_ess_truncgpd_<id>` | relESS of the truncGPD pair: `(mcse_truncgpd_<id>_sdiv / mcse_truncgpd_<id>)^2`. | `<id>` |

### 3.9 Integrated mixture importance sampling

The columns of `mixis` (§3.6), computed on the integrated fold
log-likelihood (per group on LOGO cells, per observation on LOO cells)
with the draws of the `mixis` fit (`mixis_int_<m>`) or the `mixis_bal`
fit (`mixis_bal_int_<m>`).  No extra MCMC run.  In the table, `<id>` is one of `mixis_int_an`, `mixis_int_la`,
`mixis_int_qu`, `mixis_bal_int_an`, `mixis_bal_int_la`,
`mixis_bal_int_qu`.  `mixis_int_la_isc` and `mixis_bal_int_la_isc` have
the same columns, on the ISC-corrected Laplace marginal of the same
draws (`isc` program instead of `int`).

| column | meaning | method(s) |
|---|---|---|
| `bias_jensen_<id>` | Jensen bias predictor. | `<id>` |
| `elpd_<id>` | Integrated mixture-IS elpd. | `<id>` |
| `k_<id>` | Pareto k̂ of the fold weights. | `<id>` |
| `k_<id>_common` | Common-`u` Pareto k̂. Per-rep scalar. | `<id>` |
| `mcse_<id>` | Per-fold MCSE. | `<id>` |
| `mcse_<id>_total` | Joint cell-total MCSE. Per-rep scalar. | `<id>` |

### 3.10 Bridges on the marginal model

Both methods use the cell's `marg` program on LOGO cells (the two
pupil cells).

| column | meaning | method(s) |
|---|---|---|
| `elpd_cvbridge_marg` | Meng–Wong bridge between the full and the leave-group-out marginal posteriors. | `cvbridge_marg` |
| `elpd_mlbridge_marg` | Log marginal likelihood of the full marginal fit minus that of the leave-group-out fit. Bridge sampling against a normal proposal computes each of the two. | `mlbridge_marg` |
| `gap_cvbridge_marg` | Cross-density gap of the bridge component that gave the reported value, nats. Audit flag input. | `cvbridge_marg` |
| `mcse_cvbridge_marg` | Bridge MCSE. | `cvbridge_marg` |
| `mcse_cvbridge_marg_lognormal` | Log-normal variant of the bridge MCSE. | `cvbridge_marg` |
| `mcse_mlbridge_marg` | MCSE. | `mlbridge_marg` |
| `mcse_mlbridge_marg_lognormal` | Log-normal variant of the MCSE. | `mlbridge_marg` |
| `mm_cvbridge_marg_applied` | MM-mean rescue flag; always `FALSE`, because both rescue thresholds are `Inf`. | `cvbridge_marg` |

`cvbridge_int_<m>` (`<m>` = `an`, `qu`, `la`) is the same bridge
between the two marginal posteriors, but from the draws of the
conditional fits: it uses the integrated held-out log-likelihood of the
cell's `int` program at the fold-refit draws and at the full-fit draws,
and no `marg` program.  LOO and LOGO cells.

| column | meaning | method(s) |
|---|---|---|
| `elpd_<id>` | Meng–Wong bridge between the full and the leave-fold-out marginal posteriors. | `cvbridge_int_<m>` |
| `gap_<id>` | Cross-density gap of the bridge, nats. Audit flag input. | `cvbridge_int_<m>` |
| `mcse_<id>` | Bridge MCSE. | `cvbridge_int_<m>` |
| `mcse_<id>_lognormal` | Log-normal variant of the bridge MCSE. | `cvbridge_int_<m>` |
| `dcheck_ratio_<id>` | Sample derivative over expected derivative of the bridge fixed point (as `dcheck_ratio_cvbridge`). | `cvbridge_int_<m>` |
| `n_lp_inf_<id>` | Count of draws with a non-finite integrated log-likelihood, on both sides, that the bridge leaves out. | `cvbridge_int_<m>` |

### 3.11 Composite columns (added at assembly)

`compose_hybrids()` adds these columns when the frame has both component
`elpd_` columns.  A worker never writes them, and `schema_for()` does
not require them.  `cvbridge_mm` is the only composite.

| column | meaning | method(s) |
|---|---|---|
| `elpd_cvbridge_mm` | `elpd_cvbridge_mmall` on suspect folds (or NA flag, or non-finite plain value), else `elpd_cvbridge`. | `cvbridge_mm` |
| `mm_cvbridge_mm_applied` | `TRUE` when the fold took the rescue component. | `cvbridge_mm` |

The code builds the name `mm_cvbridge_mm_applied` as
`mm_<composite>_applied`.  When the stored worker flag is absent,
`compose_hybrids()` derives the composite rule again from the stored
diagnostics.

The derived audit row `brute_mmraw` adds no column: the audit reads
the `*_brute_mmraw` columns that `brute_mm` writes (§3.4).

## 4. Audit table columns

`audit_table()` (`R/audit.R`) returns one row per (cell, method).  The
error of rep `r` is `err_r = total_r - Σ_f elpd_ref_bar[f]`, where
`elpd_ref_bar[f]` is the mean over reps of the reference on fold `f`.
The frame order is the 31 columns `cell, class, fold_kind, S, method,
arm, ref, ref_S, ref_sd, ref_n_reps, n_reps, n_folds, tot_bias,
tot_bias_pred, tot_sd, tot_se, tot_rmse, tot_mcse, mcse_source,
n_mcse_dropped_reps, mcse_vs_sd, mcse_high, rmse_pred, pct_flagged,
flag_rule, hostile_override, sd_vs_psis, n_dangerous_brute_folds,
verdict, diag_OK, n_bias_pred_dropped_folds`.

| column | meaning |
|---|---|
| `arm` | Tag of the sweep directory that scored the row; `""` for an untagged directory. |
| `cell` | Cell id. |
| `class` | Cell class, `brms` or `stan`. |
| `diag_OK` | `N/A` if `pct_flagged` or bias is missing. Not flagged: `high-sd-noflag` if `tot_sd > 1` and `abs(tot_bias) < 1`; `YES` if `abs(tot_bias) < 2`; else `NO`. Flagged: `TP` if `abs(tot_bias) < 1` and `tot_sd > 1`; `FP` if `abs(tot_bias) < 1` and `tot_mcse > 1`; else `YES`. |
| `flag_rule` | Text of the per-fold flag rule that gave `pct_flagged` (§4.1). |
| `fold_kind` | `loo` or `logo`. |
| `hostile_override` | `TRUE` when the cell-level PSIS hostility score (`100 × mean(k_psis > 0.7)` over all (rep, fold) records of the cell) is `>= 8`; `pct_flagged` is then the larger of the per-fold rate and that score. Only `psis_mm`, on LOO and LOGO cells. |
| `mcse_high` | `TRUE` when `tot_mcse > 1` nat. |
| `mcse_source` | Source of the cell-total MCSE: `sidecar`, `ij`, `total` or `rss`; joined with `+` when reps differ. |
| `mcse_vs_sd` | `tot_mcse / tot_sd`. Near 1 means a calibrated MCSE. |
| `method` | Method id (estimator, composite or derived audit row). |
| `n_dangerous_brute_folds` | Number of fold records that the `brute` `%flag` fires on: `k_truncgpd_brute > 0.7` and `abs(bias_jensen_truncgpd_brute_hybrid) > 1`; a per-rep file without these columns uses `k_brute` and `bias_jensen_truncgpd_brute` (AUDIT.md). Cell-level (largest over the arms); NA without a usable column pair. |
| `n_bias_pred_dropped_folds` | Number of (rep, fold) records that the per-rep sums of the bias predictor left out, over the reps that enter `tot_bias_pred`. 0 when every fold of every such rep is finite; NA when the row has no `tot_bias_pred` (AUDIT.md §2.6). |
| `n_folds` | Mean number of finite folds per usable rep, rounded. |
| `n_reps` | Number of reps with a finite error. At least 2, else no row. |
| `pct_flagged` | %flag of the method over all fold records of the scoring arm (§4.1). |
| `ref` | `<reference method>@S<S>`: the reference arm that the audit scores the row against. |
| `ref_n_reps` | Number of reps in the reference cell total. |
| `ref_S` | Draw count of the reference arm, as an integer. Equal to `S` when the reference arm is absent and the audit uses the method arm. |
| `ref_sd` | Cross-rep SD of the per-rep reference cell total. `ref_sd / sqrt(ref_n_reps)` is the reference SE. |
| `rmse_pred` | `sqrt(tot_bias_pred^2 + tot_mcse^2)`. |
| `S` | Method draw count. |
| `sd_vs_psis` | `tot_sd` divided by `tot_sd` of the `psis` row of the cell; NA without a `psis` row. |
| `tot_bias` | `mean_r(err_r)`. |
| `tot_bias_pred` | Mean over reps of the per-rep sum of the per-fold Jensen bias predictor. |
| `tot_mcse` | Mean over reps of the per-rep cell-total MCSE. |
| `tot_rmse` | `sqrt(mean_r(err_r^2))`. |
| `tot_sd` | `sd_r(err_r)`, the cross-rep SD. |
| `tot_se` | `tot_sd / sqrt(n_reps)`. |
| `verdict` | `OK` if `abs(tot_bias) < 1` (`high-sd` if also `tot_sd > 1`); `borderline` if `< 2`; else `BAD`. |

Self-audit rule: at the reference's own `S`, the reference method and
the components of a composite reference get no row.

The table of the cells without a reference (`audit_table_noref()`,
`audit_noref_table.rds`; AUDIT.md §2.8) has the columns of this table
that need no reference value (`rmse_pred` included: the method's own
prediction), and six of its own:

| column | meaning |
|---|---|
| `elpd` | Mean over reps of the per-rep cell total. |
| `elpd_se` | `tot_sd / sqrt(n_reps)`. |
| `base` | The method of the cell that `diff` is measured against: the method expected to be most accurate (order in AUDIT.md §2.8; `cvbridge_mm` first, `psis` last). |
| `declared_ref` | NA for a cell without a reference; the declared reference method of a cell whose reference value is missing or unusable. |
| `diff` | `elpd - elpd(base)`. |
| `diff_se` | SE of `diff`: paired over the common reps when both methods come from one arm, else `sqrt(elpd_se^2 + elpd_se(base)^2)`. |

### 4.1 Primary per-fold flag per method

The audit flags a fold record when the rule fires.  The threshold is 0.7
for every k̂.

| method | flag rule |
|---|---|
| `brute` | `k_truncgpd_brute > 0.7` and `abs(bias_jensen_truncgpd_brute_hybrid) > 1` |
| `brute_int_<m>`, `brute_int_la_isc` | `k_truncgpd_<id> > 0.7` and `abs(bias_jensen_truncgpd_<id>_hybrid) > 1` |
| `brute_marg` | `k_truncgpd_brute_marg > 0.7` and `abs(bias_jensen_truncgpd_brute_marg) > 1` |
| `brute_mm` | moment-matching trigger: `abs(bias_jensen_truncgpd_brute_hybrid) > 1` or `k_brute > 1` |
| `brute_mmraw` | `k_brute_mmraw > 0.7` |
| `cvbridge`, `cvbridge_mmall`, `cvbridge_int_<m>` | bridge trust rule on its own `elpd_`, `mcse_`, `gap_` columns |
| `cvbridge_marg` | bridge trust rule on its own `elpd_`, `mcse_`, `gap_` columns, with the `cvbridge` constants; without `gap_cvbridge_marg`, the two-term rule of `mlbridge_marg` |
| `cvbridge_mm` | the fold took the rescue component |
| `mixis`, `mixis_bal`, `mixis_int_<m>`, `mixis_bal_int_<m>`, `mixis_int_la_isc`, `mixis_bal_int_la_isc` | `max(k_<id>, k_<id>_common) > 0.7`, or both NA |
| `mlbridge_marg` | not finite, or `mcse_mlbridge_marg >= 0.3` |
| `psis`, `psis_int_<m>`, `psis_int_la_isc`, `psis_marg` | `k_<id> > 0.7` |
| `psis_mm` | `k_w_psis_mm` where MM ran, else `k_psis_mm`; `> 0.7`; cell-level hostility override (`hostile_override`) |
| `psis_mm_int_<m>` | `k_w_<id>` where MM ran, else `k_<id>`; `> 0.7` |
| a user method | the `flag` field of its entry: a column of the method (`<column> > 0.7`), a function of the per-fold frame, or the default `k_<id> > 0.7` (`AUDIT.md` §3.2) |

The `brute_int_<m>` and `brute_marg` rules fall back to `k_<id>` when
the truncGPD columns are absent.  The `brute` rule falls back to
`k_brute` and `bias_jensen_truncgpd_brute`.

### 4.2 Drift table columns

`reference_drift()` (`R/audit.R`) returns one row per cell.  The suffix
`S4000` names the low arm, `S16000` the high arm.

| column | meaning |
|---|---|
| `cell`, `fold_kind` | Cell id and fold kind. |
| `delta_ref_value` | `mean(S16000) - mean(S4000)` of the reference cell totals. |
| `dir_S4000`, `dir_S16000` | Sweep directory that `reference_drift()` reads each arm from. |
| `n_out_S4000`, `n_out_S16000` | Reps removed by the trim `abs(x - median) / mad > 5`. |
| `n_S4000`, `n_S16000` | Reps with a finite reference cell total. |
| `ratio` | `sd_S4000 / sd_S16000`; the value under `sqrt(S)` scaling is 2. |
| `ratio_trim` | Same ratio after the trim. |
| `ref`, `ref_col` | Reference `<method>@S16000` and its `elpd_` column. |
| `sd_S4000`, `sd_S16000` | Cross-rep SD of the reference cell total. |
| `sd_S4000_trim`, `sd_S16000_trim` | Same after the trim. |
| `se_delta`, `z` | SE of `delta_ref_value` and `delta_ref_value / se_delta`. |
| `verdict` | `sqrt(S) OK`, `FINITE-S BIAS`, `sub-sqrt(S) scaling`, `shifted mean (check)` or `no S=16000 arm`. |

## 5. Settings and environment variables

`lb_config()` (`R/config.R`) reads these variables.  No other function
reads a method setting from the environment: method settings are
registry data.

| variable | `lb_config()` field | meaning | default |
|---|---|---|---|
| `IWMM_DIR` | `iwmm_dir` | Source checkout of `iwmm` (not on CRAN); `brute_mm` needs it. | none (installed `iwmm`) |
| `LOOBENCH_PROTECTED_ROOTS` | `protected_roots` | `:`-separated directories that the package never writes into. | none |
| `LOOBENCH_SITE` | `site` | `local` or the name of a built-in site: the site of `exec/run_sweep.R` when `--site` and `--site-file` are not given. | `local` |
| `LOOBENCH_SITE_DIR` | `site_dir` | A directory of site files `<name>.R`; each file is a built-in site, found before `inst/sites/`. | none |
| `LOOBENCH_SITE_FILE` | `site_file` | A site file (`read_site()`) for `exec/run_sweep.R` when `--site` and `--site-file` are not given. Setting it together with `LOOBENCH_SITE` is an error. | none |
| `POSTERIOR_DIR` | `posterior_dir` | Source checkout of `posterior`; loaded before anything else when it exists. | none (installed `posterior`) |
| `REFS_ROOT` | `refs_root` | Results root. | `refs_loobench` |

Site and SLURM variables, read only in `R/cluster.R` and in the
built-in site files `inst/sites/` (site configuration, not method
configuration):

| variable | meaning |
|---|---|
| `R_LIBS_USER` | R library path exported to the daemons when the caller gives none. |
| `SLURM_JOB_END_TIME` | End time of the daemon's job, for the walltime guard. |
| `SLURM_JOB_ID`, `SLURM_JOBID` | Job id of the daemon. |
| `WALLGUARD_SELFCANCEL` | `1` lets a daemon cancel its own job when the walltime guard retires it. |

R option `loobench.root` (default `.`): source root that `lb_path()`
uses when the package is not installed.  The daemons of `run_sweep()`
load the package from this root; when the option is not set, from
`system.file(package = "loobench")`.

## 6. Old method ids and column names

Result files (per-rep files, fold checkpoints, IJ sidecars) can hold
old method ids and the old column names of those ids.  The read-time
id map reads them under the new names: `method_id_map()` and
`column_id_map()` return the two tables, and `lb_new_method_ids()`,
`lb_alias_frame()` and `lb_alias_ij()` apply them.  No stored file is
rewritten.  Use the new ids in code and text; this section lists the
old ids only to read old result files.

| old id | new id | note |
|---|---|---|
| `psis` (LOO), `psis_cond` (LOGO) | `psis` | one method on LOO and LOGO |
| `psis_mm_loo` | removed | no map row; its columns keep their old names |
| `hyb_psis_mm` | removed | no map row; its cell-level override is in `psis_mm` |
| `between` | `cvbridge` | |
| `between_mm_mean` | `cvbridge_mmall` | |
| `hyb_bbmm` | `cvbridge_mm` | composite |
| `brute_force` | `brute` | |
| `brute_force_mm` | `brute_mmraw` | derived audit row; `brute_mm` writes its columns |
| `hyb_brute_force_mm` | `brute_mm` | an estimator, not a composite |
| `intloo` (LOO) | `psis_int_<m>` | `<m>`: the mode of the cell (scope `mode:<m>`) |
| `intloo_mm` (LOO) | `psis_mm_int_<m>` | as `intloo` |
| `intpsis` | `psis_marg` | |
| `brute_force_int_an`, `_qu`, `_la` | `brute_int_an`, `_qu`, `_la` | |
| `brute_force_int_A` | `brute_marg` | |
| `mixis_int_bal_an`, `_qu`, `_la` | `mixis_bal_int_an`, `_qu`, `_la` | |
| `intbridge_A` | `mlbridge_marg` | |
| `bbmm_int_A` | `cvbridge_marg` | |

The ids `psis_mm`, `mixis`, `mixis_bal`, `mixis_int_<m>`,
`psis_int_<m>`, `psis_mm_int_<m>` and `psis_int_la_isc` are the same
in old and new files.  The integration mode of `intloo` is `an` on
`sleep` and `qu` on `sleep_t` and `nabiximols`.

Columns whose names differ beyond the id token:

| old column | new column |
|---|---|
| `gap_between`, `mcse_between` | `gap_cvbridge`, `mcse_cvbridge` |
| `elpd_hyb_bbmm` | `elpd_cvbridge_mm` |
| `mm_between_mm_mean_applied` | `mm_cvbridge_mmall_applied` |
| `mm_hyb_bbmm_applied` | `mm_cvbridge_mm_applied` |
| `elpd_hyb_brute_force_mm` | `elpd_brute_mm` |
| `mm_hyb_brute_force_mm_applied` | `mm_brute_mm_applied` |
| `*_brute_force_mm` | `*_brute_mmraw` |
| `n_dangerous_brute_force_folds` (audit table) | `n_dangerous_brute_folds` |

An old file without the checked `*_brute_mm` columns gets them at read
time with the composite rule: the MM value where the stored flag
`mm_brute_mm_applied` is `TRUE`, else the `brute` value.  Without the
flag, the moment-matching trigger alone selects the folds.  ("Rule B"
is an old name of the moment-matching trigger.)

Old cell fields, program roles and names.  A cells file with an old
field, role or `adapter_opts` name stops with a message that names the
new name.

| old name | new name |
|---|---|
| field `sbatch` | field `resources` |
| field `int_stan` | field `programs` |
| `SBATCH_STAN_SMALL` | `RESOURCES_SMALL` |
| `SBATCH_STAN_DEFAULT`, `SBATCH_BRMS_SMALL` | `RESOURCES_DEFAULT` |
| `SBATCH_BRMS_MEDIUM`, `SBATCH_BRMS_LARGE` | `RESOURCES_LARGE` |
| role `mixture` | role `mixis` |
| role `intloo` | role `int` |
| role `isc_gq` | role `isc` |
| roles `marginal`, `intpsis` | role `marg` |
| `adapter_opts$intpsis_data` | `adapter_opts$marg_data` |
| `adapter_opts$marginal_n_gh` | `adapter_opts$marg_gh_nodes` |
| `requires_int_stan` (method entry) | `requires_program` |
| `METHOD_INT_STAN_ROLES` | `METHOD_PROGRAM_ROLES` |

## References

- Gronau, Q. F. et al. (2017). A tutorial on bridge sampling. *Journal
  of Mathematical Psychology* 81, 80–97.
- Meng, X.-L. and Wong, W. H. (1996). Simulating ratios of normalizing
  constants via a simple identity. *Statistica Sinica* 6, 831–860.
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
