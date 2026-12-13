# loobench methods

Last updated: 2026-12-13

This document defines every estimator of the R package `loobench`.
For each method it gives the definition, the fit that the method
needs, the Monte Carlo standard error (MCSE), the diagnostics, the
configuration defaults and the per-fold columns.  It also gives the
rules of the composite methods.  The code is the authority:
`R/registry_methods.R` (`METHOD_REGISTRY`) and the estimator
modules `R/est_*.R`, `R/diagnostics.R`.

## TL;DR

1. Every method estimates one number per fold: `log p(y_i | y_-i)` for
   a LOO fold, the joint log score `log p(y_g | y_-g)` for a LOGO fold.
   The cell total is the sum over the folds.  → §1
2. `METHOD_REGISTRY` has 30 ids: 28 estimators in six families, 1
   composite (`cvbridge_mm`) and 1 derived audit row (`brute_mmraw`).
   The registry entry fixes the columns that a method writes.  An id
   names the estimator, the variant, the rescue and the integration;
   the cell gives the fold kind.  → §2
3. Every Pareto k̂ uses one convention: `r_eff = 1`, right tail, raw
   (not smoothed) summand.  The per-fold flag threshold is
   `k̂ > 0.7`.  → §10.1
4. Brute force is not exact at finite S.  Its Jensen bias is
   downward.  The truncated-GPD predictor estimates it, and the
   moment-matching trigger of `brute_mm` uses it to select the folds
   for moment matching.
   → §7.2, §10.2
5. With finite variance, the Jensen bias decays as 1/S.  At k̂ ≥ ~1.4
   it decays much more slowly.  At k̂ > 1 the bias predictor grows
   with S, so it is valid only for the S at which it is computed.
   → §10.3
6. A cell-total MCSE must keep the covariance between folds: the
   infinitesimal jackknife for PSIS and the bridge, the joint total
   for MixIS.  Never sum a cell-total column in quadrature over folds.
   → §10.7
7. The composite `cvbridge_mm` takes the rescue component
   `cvbridge_mmall` on a fold only when the bridge trust rule fires.
   Composition happens at assembly, never in a worker.  `brute_mm`
   applies its rule inside the estimator.  → §11

## Contents

1. Target and notation
2. Method index
3. PSIS: `psis`
4. Moment matching: `psis_mm`
5. Mixture importance sampling: `mixis`, `mixis_bal`
6. CV bridge sampling: `cvbridge`, `cvbridge_mmall`
7. Brute force: `brute`, `brute_mm`, derived row `brute_mmraw`
8. Integrated methods (20 ids)
9. Composites: `cvbridge_mm`
10. Diagnostics
11. Composite rules
12. References

## 1. Target and notation

### 1.1 The per-fold target

A *cell* is one combination of model, data and fold scheme.  A
*fold* is the set of observations that one cross-validation step
holds out.  loobench has two fold kinds:

- LOO (leave one out): a fold is one observation `i`.  The target
  is `elpd_i = log p(y_i | y_-i)`.
- LOGO (leave one group out): a fold is one group `g`.  The target
  is the joint log score of the group,
  `elpd_g = log p(y_g | y_-g)`.  It is one number per group, not a sum
  of per-observation LOO terms.

Both targets are log predictive densities in nats.  The *cell total*
is the sum of the per-fold targets over all folds of the cell.

A *conditional* log score keeps the group-level parameters of the
held-out group as model parameters.  An *integrated* log score
integrates them out (§8).  The two targets are different numbers.

### 1.2 Notation

| symbol | meaning |
|---|---|
| `θ_s`, `s = 1..S` | posterior draws; `S` = chains × post-warmup iterations |
| `ll[s, i]` | `log p(y_i \| θ_s)`, the log-likelihood matrix (S × N) |
| fold matrix | S × n_folds; LOO: `ll` itself; LOGO: row sums over each group |
| `ll_fold` | the column of the fold matrix for one fold |
| `w_s` | importance weight of draw `s`, normalized to sum 1 |
| `r_eff` | relative efficiency, ESS / S |
| `k̂` | Pareto shape estimate of a tail (§10.1) |
| rep | one independent replication of the whole cell: new MCMC seeds for every fit |

`log mean exp(x)` means `logSumExp(x) − log(length(x))`.

### 1.3 Fits

A method uses one or more of these fits.  All fits of one rep use the
same `S`.

| fit | what it is |
|---|---|
| full fit | MCMC on all data |
| fold refit | MCMC with the fold held out; one per fold |
| mixture fit | MCMC on the mixture proposal of §5; one per rep |
| balanced mixture fit | the same with balanced weights `α`; one per rep |
| GQ pass | standalone generated quantities of a second Stan program on existing draws |
| marginal fits | MCMC on the `marg` program (§8.1): one full fit per rep; LOGO: one per fold |

A fold refit gives the held-out likelihood terms a weight of 0.  The
refit therefore has the same parameters as the full fit.  The bridge
methods (§6) need this property.  All methods of one fold share one
fold refit.

**Seeds and reproducibility.**  Every fit takes its seed from
`seed_for(cell, rep, target)`.  The same seed also seeds R's random
number generator around the sampler call.  cmdstanr needs this: it
draws the chain inits from the Pathfinder output with R's global
generator.  A fit is therefore a function of its seed alone.  Two runs
of one `(cell, rep, target)` give bitwise-identical draws, also on
different node types.  This holds on Intel Cascade Lake, Intel Haswell
and AMD Milan nodes.  Two arms of one cell are therefore paired by
rep.  To test that two arms have the same draws for a rep, compare the
plain PSIS values on the folds where neither arm ran moment matching.
Values from identical draws agree to 1e-12 or better.

### 1.4 Shared conventions

- Adapter classes: `brms` cells use brms-generated Stan code.
  `stan` cells use hand-written Stan programs.  A method declares the
  classes and fold kinds on which it is valid.  The LOGO groups of a
  `brms` cell are the values of the data column `group_col`.  The LOGO
  groups of a `stan` cell are the values 1 to G of the integer vector
  `group_col` of the Stan data list.
- Pareto k̂: one function computes every k̂ (§10.1).
- PSIS `r_eff` split: PSIS smoothing uses `r_eff = 1`, so the tail
  length is the same for every method.  A per-fold `r_eff` then
  corrects the MCSE for autocorrelation (§3.1).
- Per-fold MCSE of a log-mean-exp: the per-fold MCSE of PSIS, post-MM
  PSIS, the CV bridge and plain brute force is the delta form
  `sqrt(c2 / r_eff)`.  `c2` is the relative variance of the fold
  estimate at `r_eff = 1`.  For an importance-sampling estimate
  `p̂ = Σ_s w_s g_s` (normalized `w`), `c2 = Σ_s L_s²` with the
  influence `L_s = w_s (g_s / p̂ − 1)`, and `r_eff = ESS_basic(L) / S`,
  clipped to `[1e-3, 1]` (1 when the ESS is not available).  The ESS
  uses the chains: `L` is an iterations × chains matrix of the
  chain-major draws.  A chain count that does not divide `S` gives one
  chain.  For PSIS the fold MCSE equals the per-fold term of the IJ
  total (§10.7) only when `ESS_basic(L) / S ≤ 1` and the chain count
  divides `S`.  When the chain count does not divide `S`, the IJ total
  uses `r_eff = 1` and the fold MCSE the one-chain ESS: the two use
  different `r_eff` conventions.
- MCSE after the split step of moment matching (`psis_mm`,
  `psis_mm_int_<m>`, `brute_mm`): with `split = TRUE`, rows
  `1..⌊S/2⌋` and the other rows come from two proposals (loo: the
  transformed and the original draws; iwmm: two transformations).  The
  weights refer to the mixture of the two, so the estimate is
  stratified with two strata.  The difference between the mean
  influences of the halves is not Monte Carlo variance.  A by-chain ESS
  of the whole series counts it as between-chain variance and gives a
  relESS near the lower clip.  The variance is therefore
  `v = Σ_h Σ_{s∈h} (L_s − L̄_h)² / r_h`, with `r_h = ESS_basic` of half
  `h` divided by its length, clipped to `[1e-3, 1]`.  With an even `S`
  and an even chain count, each half has `n_chains / 2` whole chains;
  otherwise each half counts as one chain.  The MCSE is `sqrt(v)`.  A
  caller that needs one relESS (the truncated-GPD MCSE and the Jensen
  term) uses `r_eff = c2 / v`, clipped to `[1e-3, 1]`.  `r_eff` can be
  above 1 before the clip, because the strata remove the between-half
  part; the clip at 1 makes it conservative.  The subtraction of the
  half means also removes a real difference between the chains of the
  two halves.  The convergence diagnostics of the full fit must find
  that case.  The `_lognormal` and `_wlik` variant columns use the
  chains of all draws and not the halves.
- MCSE variant columns, each with its own `r_eff`:
  - `mcse_<id>_loopkg` (PSIS family): the MCSE of the loo package.  The
    `r_eff = 1` loo plug-in is mapped back to the relative variance,
    divided by `r_eff = ESS_mean(exp(ll − max ll)) / S` of the
    likelihood values (by chains, clipped to `[1e-3, 1]`), and mapped
    with the log-normal form `sqrt(log(1 + c2 / r_eff))`.  After moment
    matching it is loo's MCSE as returned.
  - `mcse_<id>_lognormal` (brute force and IWMM): loo Eq. 6 in the
    log-normal form, with `r_eff = ESS_mean(log g) / S` of the
    log-likelihood values (by chains, not clipped).
  - `mcse_<id>_lognormal` (CV bridge and `mlbridge_marg`): the
    log-normal form of the same relative variance as the default; the
    `r_eff` is the two-sided bridge ESS of §6.
- Column names: every per-fold column starts with one of
  `elpd_`, `mcse_`, `k_`, `k_w_`, `k_F_`, `gap_`, `bias_`, `mm_`,
  `la_isc_`, `n_lp_inf_`, `rel_ess_`.  The prefix gives the role of the
  column.
- Applied flags: a method with a rescue rule writes
  `mm_<id>_applied` and the diagnostic that its rule read.  The audit
  can then apply a different threshold without a re-run.
- Per-rep scalars: some columns are one value per rep, repeated
  on every fold row (`*_ij`, `*_total`, `k_*_common`).  Read them once
  per rep (§10.7).

## 2. Method index

`kind` is `estimator` (a worker computes it), `composite` (the
assembly step composes it from two estimators, §11) or `derived` (the
audit scores it from columns that an estimator writes, §7.3).  The
`program` column gives the program role that the method needs (§8.1).

| id | family | folds | classes | fit | program | cost |
|---|---|---|---|---|---|---|
| `psis` | psis | loo, logo | brms, stan | full | none | fast |
| `psis_mm` | mm | loo, logo | brms, stan | full | none | fast |
| `mixis` | mixis | loo, logo | brms, stan | mixture | none | fast |
| `mixis_bal` | mixis | loo, logo | brms, stan | balanced mixture | none | fast |
| `cvbridge` | bridge | loo, logo | brms, stan | full + refit | none | slow |
| `cvbridge_mmall` | bridge | loo, logo | brms, stan | full + refit | none | slow |
| `brute` | brute | loo, logo | brms, stan | refit | none | slow |
| `brute_mm` | brute | loo, logo | brms, stan | refit | none | slow |
| `psis_int_an` | integrated | loo, logo | brms, stan | full + GQ | int | fast |
| `psis_int_la` | integrated | loo, logo | brms, stan | full + GQ | int | fast |
| `psis_int_qu` | integrated | loo, logo | brms, stan | full + GQ | int | fast |
| `psis_mm_int_an` | integrated | loo, logo | brms, stan | full + GQ | int | slow |
| `psis_mm_int_qu` | integrated | loo, logo | brms, stan | full + GQ | int | slow |
| `psis_mm_int_la` | integrated | loo, logo | brms, stan | full + GQ | int | slow |
| `brute_int_an` | integrated | loo, logo | brms, stan | refit + GQ | int | slow |
| `brute_int_qu` | integrated | loo, logo | brms, stan | refit + GQ | int | slow |
| `brute_int_la` | integrated | loo, logo | brms, stan | refit + GQ | int | slow |
| `brute_int_la_isc` | integrated | logo | brms | refit + GQ | isc | slow |
| `brute_marg` | integrated | logo | brms | marginal refit | marg | slow |
| `mixis_int_an` | integrated | loo, logo | brms, stan | mixture + GQ | int | fast |
| `mixis_int_qu` | integrated | loo, logo | brms, stan | mixture + GQ | int | fast |
| `mixis_int_la` | integrated | loo, logo | brms, stan | mixture + GQ | int | fast |
| `mixis_int_la_isc` | integrated | logo | brms | mixture + GQ | isc | fast |
| `mixis_bal_int_an` | integrated | loo, logo | brms, stan | bal. mixture + GQ | int | fast |
| `mixis_bal_int_qu` | integrated | loo, logo | brms, stan | bal. mixture + GQ | int | fast |
| `mixis_bal_int_la` | integrated | loo, logo | brms, stan | bal. mixture + GQ | int | fast |
| `mixis_bal_int_la_isc` | integrated | logo | brms | bal. mixture + GQ | isc | fast |
| `psis_int_la_isc` | integrated | logo | brms, stan | full + GQ | isc | fast |
| `psis_mm_int_la_isc` | integrated | logo | brms, stan | full + GQ | isc | slow |
| `psis_marg` | integrated | loo | brms, stan | marginal full | marg | fast |
| `mlbridge_marg` | integrated | logo | brms | marginal full + refit | marg | slow |
| `cvbridge_marg` | integrated | logo | brms | marginal full + refit | marg | slow |
| `cvbridge_int_an` | integrated | loo, logo | brms, stan | full + refit + GQ | int | slow |
| `cvbridge_int_qu` | integrated | loo, logo | brms, stan | full + refit + GQ | int | slow |
| `cvbridge_int_la` | integrated | loo, logo | brms, stan | full + refit + GQ | int | slow |
| `brute_mmraw` | brute (derived) | loo, logo | brms, stan | none | none | slow |
| `cvbridge_mm` | bridge (composite) | loo, logo | brms, stan | none | none | fast |

- `cost` sets the default batch size of the sweep master: `fast` gives
  one task per rep, `slow` splits a rep into fold batches.  A method is
  `slow` only when its expensive work is per fold: a fold refit, a
  marginal fold fit, or moment matching on a fold.  A method whose
  expensive work runs once per rep (a mixture fit, an ISC pass) is
  `fast`, also when that work takes hours: each fold batch would repeat
  it.  A method set with one `slow` method is split, so a fast per-rep
  method in that set still repeats its pass in each batch.  The pass
  is kept in the memory of the task only: a fold that the walltime
  guard declines or that is requeued runs the pass again in its new
  task.
- Every integrated method also needs a cell-specific Stan program
  (§8.1).  A cell that does not ship the program does not have the
  method.  An integrated method with a fixed mode also needs that mode
  in the `integration` field of the cell.
- `method_ids("estimator")` lists the 35 estimators.  `run_sweep()`
  refuses `brute_mmraw` as a derived audit row, and the keyword
  `headline` does not include it.
- Laplace integration uses the ISC correction by default (§8.6).  The
  plain Laplace ids `psis_int_la`, `psis_mm_int_la`, `brute_int_la`,
  `mixis_int_la` and `mixis_bal_int_la` are comparisons that show the
  error the correction removes.  The keyword `headline` leaves them out;
  a sweep runs them only when it names them.  A cell with `la`
  integration and no ISC shell must name them.  `psis_mm_int_la_isc`
  and `brute_int_la_isc` correct the held-out group only, so `headline`
  includes them only on a cell whose ISC shell declares `isc_group`.

**Id grammar.**  An id has the form
`<estimator>[_<variant>][_<rescue>][_<integration>]`:

| part | tokens | meaning |
|---|---|---|
| estimator | `psis`, `mixis`, `cvbridge`, `mlbridge`, `brute` | the estimator family |
| variant | `bal` | balanced mixture weights (§5.2) |
| rescue | `mm` | moment matching on the folds that the rule of the method selects |
| rescue | `mmall` | moment matching on every fold |
| integration | `int_an`, `int_qu`, `int_la` | GQ-integrated log-likelihood of one mode (§8.1) |
| integration | `int_la_isc` | mode `la` with the ISC correction (§8.6) |
| integration | `marg` | a fitted marginal model (§8.1) |

- An id without an integration token is conditional: the group-level
  parameters stay model parameters.
- An id has no fold-kind token.  The cell gives the fold kind, so one
  id can run on LOO and on LOGO cells.
- Examples: `psis_mm_int_qu` is PSIS with the MM rescue on the
  quadrature-integrated log-likelihood.  `mixis_bal_int_la` is MixIS
  with balanced weights on the Laplace-integrated log-likelihood.
- The derived row `brute_mmraw` adds the suffix `raw`: it is the MM
  value of `brute_mm` without the post-MM check (§7.3).

## 3. PSIS

Pareto smoothed importance sampling (PSIS) reweights the draws of the
full fit to the fold posterior (Vehtari, Gelman and Gabry 2017;
Vehtari et al. 2024).  The raw log importance ratio of draw `s` is
`−ll_fold[s]`.

### 3.1 `psis`

- Computes: PSIS on the fold's column of the fold matrix, with
  `loo::loo(ll, r_eff = 1)`.  `elpd_psis` is the pointwise `elpd_loo`:
  `log Σ_s w_s exp(ll[s, i])`, with `w_s` the smoothed normalized
  weights.
  - LOO cell: column `i` of `ll`.
  - LOGO cell: the group-summed log-likelihood, column `g` =
    `Σ_{i in g} ll[s, i]`.  The group-level parameters stay model
    parameters: this is the conditional log score (§1.1).
    `psis_int_<m>` (§8) is the integrated variant.
- Fit: full fit.  Valid on LOO and LOGO cells.
- MCSE: `mcse_psis` is the delta form of the influence series of the
  PSIS weights (§1.4):
  `L_s = w_s (exp(ll[s, i] − elpd_i) − 1)`,
  `mcse = sqrt(Σ_s L_s² / r_eff_i)`, with
  `r_eff_i = ESS_basic(L) / S` clamped to `[1e-3, 1]` (1 when the ESS
  is not available).  This is the per-fold term of the IJ total of
  §10.7.  The `r_eff` does not change `elpd` or `k̂`.
- MCSE variant: `mcse_psis_loopkg` is the per-fold MCSE of the loo
  package: the pointwise loo MCSE at `r_eff = 1` (`m1`), corrected for
  autocorrelation:
  `mcse = sqrt(log(1 + (exp(m1²) − 1) / r_eff_i))`.  Here `r_eff_i` is
  `ESS_mean(exp(ll_i − max ll_i)) / S`, computed per chain and clamped
  to `[1e-3, 1]`.  On folds with `0.5 < k̂ < 1` the ESS of the
  likelihood can be several times smaller than the ESS of `L`, and then
  `mcse_psis_loopkg` is larger than `mcse_psis`.
- Cell-total MCSE: `mcse_psis_ij`, the infinitesimal-jackknife
  (IJ) total (§10.7).  It is a per-rep scalar.
- Diagnostics: `k_psis`, the PSIS k̂ of the fold.  Flag: `> 0.7`.
  `bias_jensen_truncgpd_psis` is the truncated-GPD bias predictor of
  PSIS (§10.4).
- Config: none.
- Columns: `elpd_psis`, `mcse_psis`, `mcse_psis_loopkg`, `k_psis`,
  `mcse_psis_ij`, `bias_jensen_truncgpd_psis`.  The column names are
  the same on LOO and LOGO cells.

## 4. Moment matching

Moment matching (MM) is implicitly adaptive importance sampling
(Paananen et al. 2021).  It transforms the full-fit draws so that the
proposal is closer to the fold posterior.  `psis_mm` uses one MM run
per fold, through a copy of `loo::loo_moment_match.default()`
(`R/est_mm_loo_copy.R`, loo 2.10.1.9000) with `max_iters = 30`,
`split = TRUE`, `cov = TRUE`.  The run needs the sampler object of
the full fit in memory: it evaluates the log density and the fold
log-likelihood at transformed unconstrained draws.

The copy changes one thing, the configuration field `tail_reff`: the
relative efficiency that sets the PSIS tail length of every PSIS step
inside MM.

| `tail_reff` | tail length of each PSIS step |
|---|---|
| `"one"` (default) | `ceiling(min(0.2 S, 3 sqrt(S)))`, the `r_eff = 1` rule of every other PSIS value of the package (§1.4) |
| `"ess"` | `ceiling(min(0.2 S, 3 sqrt(S / r_eff_i)))` with the ESS-based `r_eff_i` of the fold, which is the rule of `loo::loo_moment_match()` |

- The default is `"one"`, so the tail rule is the same in `psis` and
  in `psis_mm`.  The input k̂ of a fold also uses `r_eff = 1`, so the
  acceptance test of MM (`k` improves) compares k̂ values of one tail
  rule.
- `"ess"` reproduces the values of `loo::loo_moment_match()`.  Two
  test fixtures check the two outputs for identity: a one-parameter
  model, also without the covariance step, without the split step, at
  the iteration limit and with a failing log density; and a
  two-parameter model with the covariance step.
- `r_eff_i` sets the MCSE and `n_eff` under both values.
- The rule changes the reported values of every fold where MM runs.
  The sweep manifest records it per method (`method_settings`), and a
  resume of a sweep directory with another rule stops
  (`USER_GUIDE.md` section 9).

MM runs on a fold only when `k_psis > k_threshold` (the loo rule).  A
failed MM run is a passthrough: the method reports the plain PSIS
value with the applied flag `FALSE`.

An MM transformation can move a draw onto a constraint boundary (for
example a zero on the diagonal of a `cholesky_factor_corr`).
`log_prob()` then throws a Stan domain exception.  The log density
maps this exception to `−Inf`, so the draw gets zero weight and the MM
run continues.  The fold log-likelihood is not evaluated at such a
draw.  `k_F` and the Jensen term use the draws with a finite post-MM
weight.  Any other error in the log density or the log-likelihood
makes the fold a failed MM, also when loo rejects only the step with
the error.  `psis_mm` writes the count of log-density evaluations
mapped to `−Inf` to the log; `psis_mm_int_<m>` writes it to
`n_lp_inf_<id>` (§8.13).

Post-MM diagnostics (§10.1):

- `k_w`: the Pareto k̂ of the post-MM importance weights, from the
  output of the MM run (`.lb_loo_moment_match()`).
- `k_F`: the functional k̂, the Pareto k̂ of `a_s = w_s p(y_fold | θ_s)`
  on the post-MM smoothed weights.  The code evaluates `p(y_fold | θ_s)`
  at the draws behind these weights: with `split = TRUE`, the
  transformed draws in rows 1..S/2 and the original draws in rows
  S/2+1..S.  These are the draws of loo's moment-matched elpd.  The
  code selects the log-likelihood vector that satisfies
  `logSumExp(lw_post + log_lik) = elpd_mm` (tolerance 1e-8).  If no
  vector satisfies it, `k_F` is `NA`.  When the Pareto fit fails, the
  shape of the truncated-GPD fit of the same summand replaces it.
  When the top tail of `a_s` is constant, both fits fail and `k_F` is
  `NA`.  This occurs when MM ran but accepted no transformation.  The
  weights are then the PSIS weights of `1 / p(y_fold | θ_s)`, and
  `a_s` is constant outside the smoothed tail.  It also occurs with
  split MM on original draws far from the transformed proposal.  `k_F` is a
  supporting diagnostic: no PSIS + MM rule reads it.
- `k_<id>` is `max(k_w, k_F)` on a fold where MM ran, and `k_psis` on
  the other folds.  The reported diagnostic is always the one of the
  estimator that produced the reported value.

### 4.1 `psis_mm`

- Computes: the MM value on every fold where MM ran, the plain
  PSIS value on the other folds.
- Fit: full fit with its sampler object.  Valid on LOO and LOGO.
- MCSE: where MM ran, the delta form of §1.4 on the post-MM weights
  and the log-likelihood at the same draws (the draws behind the
  post-MM weights; with `split = TRUE` half of them are transformed).
  It is NA when no recorded log-likelihood pairs with the weights.
  Where MM did not run, `mcse_psis`.  Cell total: the root sum of
  squares (RSS) of the per-fold values.
- MCSE variant: `mcse_psis_mm_loopkg` is the pointwise loo MCSE of the
  moment-matched object, as loo returns it (loo has already corrected
  it with the fold's `r_eff`), and `mcse_psis_loopkg` where MM did not
  run.
- Diagnostics: `k_psis_mm`, `k_w_psis_mm`, `k_F_psis_mm`.  The
  audit flag reads `k_w_psis_mm` on the folds where MM ran
  (`mm_psis_mm_applied`) and `k_psis_mm` (that is, `k_psis`) on the
  other folds; threshold `> 0.7`.  `k_F` is not part of the flag.
- Cell-level override: if at least 8 % of all (rep, fold) records
  of the arm have `k_psis > 0.7`, the flag rate is the larger of the
  per-fold rate and that share (AUDIT.md §3.3).  The override applies
  on LOO and LOGO cells.  It reads `k_psis`, so it needs the `psis`
  columns in the same arm.  On such a cell the full-data posterior is
  a poor proposal for the cell as a whole.  An MM rescue of single
  folds then does not make the cell total reliable.
- Bias predictor: 0 on folds with `k_psis > 0.7`, the PSIS
  predictor `bias_jensen_truncgpd_psis` on the other folds.  The
  audit needs the `psis` columns in the same arm.  The predictor of
  §10.2 is not valid for the MM summand `w_s p(y | θ_s)`, because that
  summand has no upper bound.
  `bias_jensen_truncgpd_psis_mm` holds the Jensen term of the
  truncated-GPD fit of that summand at the paired draws
  (`p_max = Inf`).  It has values on the folds where MM ran and NA
  elsewhere.  It uses the sign convention of §10.4:
  `+ mcse_tg² / (2 r_eff)`.  `r_eff` is the influence r_eff of the
  post-MM weighted estimate (§1.4): `ESS_basic(L) / S` by chains of
  `L_s = w_s (g_s / p̂ − 1)` with the post-MM weights and the paired
  log-likelihood, clipped to `[1e-3, 1]`; after the split step, the
  `r_eff = c2 / v` of the halves (§1.4).  It uses all draws, also the
  draws with zero weight (zero influence), so that the chains and the
  halves stay in place.  It is `NA` when no
  log-likelihood pairs with the post-MM weights.  The variant
  `bias_jensen_truncgpd_psis_mm_wlik` divides by
  `ESS_mean(w_s p(y | θ_s)) / S` instead.
  The same fit gives the truncated-GPD `k_F`.  The column is not a
  bias predictor, and the audit does not read it.  It shows how such a
  term grows as `k_F` approaches 1.
- Config: `k_threshold = 0.7`, `tail_reff = "one"` (§4).
- Columns: `elpd_psis_mm`, `mcse_psis_mm`, `mcse_psis_mm_loopkg`,
  `k_psis_mm`, `k_w_psis_mm`, `k_F_psis_mm`,
  `bias_jensen_truncgpd_psis_mm`, `bias_jensen_truncgpd_psis_mm_wlik`,
  `mm_psis_mm_applied`.
- No post-MM check: the method reports the MM value on every fold
  where MM ran.  `psis_mm_int_<m>` (§8.13) is the same method on the
  integrated log-likelihood.

## 5. Mixture importance sampling

Mixture importance sampling (MixIS; Silva and Zanella 2024) runs one
extra MCMC fit per rep on the mixture proposal

    q_mix(θ) ∝ p(θ | y) Σ_j α_j / p(y_j | θ)

with `j` over the folds.  For a LOGO fold, `p(y_j | θ)` is the joint
conditional likelihood of the group.  The mixture fit uses the full
data.  From the fold matrix `ll` of the mixture draws, the whole cell
has a closed form:

    l_common[s] = logSumExp_j(log α_j − ll[s, j])          # log m_s
    log_w[s, i] = log α_i − ll[s, i] − l_common[s]         # log v_{s,i}
    elpd_i      = log α_i + logSumExp_s(−l_common) − logSumExp_s(log_w[, i])

The estimate is the self-normalized ratio `log mean(u) − log mean(v_i)`
plus `log α_i`, with the common weights `u_s = 1 / m_s` and the
per-fold weights `v_{s,i}`.  The two terms are large and cancel almost
exactly, because `Σ_i v_{s,i} = 1` for each draw.  Do not estimate the
normalizing constant separately: that breaks the cancellation and
makes the cell-total MCSE 15 to 20 times larger.

- The method applies no PSIS smoothing.  The `v` weights are bounded
  on the simplex.
- Degenerate mixture: the mixture target rewards draws at which
  one likelihood vanishes.  If `max |l_common| > 1e10`, the closed form
  has lost its precision.  The method then sets every column of every
  fold of that rep to `NA`.
- Per-fold MCSE: the delta method on the per-draw influence
  `H[s, i] = (u_s − ū)/ū − (v_{s,i} − v̄_i)/v̄_i`, with
  `mcse_i = sqrt(var(H_i) / ESS(H_i))`.  The ESS correction uses the
  chains of the mixture fit.  Without it the MCSE is 3 to 7 times too
  small on a measured cell.
- Cell-total MCSE: the joint total of §10.6.
- Diagnostics: §10.6 defines `k_<id>` (per fold, the `v` weights)
  and `k_<id>_common` (per rep, the `u` weights).  Flag:
  `max(k_<id>, k_<id>_common) > 0.7`.  The flag also counts a fold
  where both are `NA`.  §10.6 defines the bias predictor
  `bias_jensen_<id>`.

### 5.1 `mixis`

- Computes: the closed form with `α_j = 1`.
- Fit: the mixture fit.  Valid on LOO and LOGO.
- Config: `balanced = FALSE`.  The value defines the method; it is
  not a switch.
- Columns: `elpd_mixis`, `mcse_mixis`, `k_mixis`,
  `k_mixis_common`, `mcse_mixis_total`, `bias_jensen_mixis`.

### 5.2 `mixis_bal`

- Computes: the closed form with balanced weights
  `α_j = exp(e_j − max_k e_k)`.  `e_j` is the PSIS elpd of fold `j`
  from the full fit, so the weights need no extra sampling.  Balancing
  makes the contributions of the mixture components more equal.
- Fit: the balanced mixture fit.  `α` enters the Stan target, so
  this is a second MCMC fit, not a reweighting of the `mixis` draws.
- Diagnostics: the same quantities as `mixis`, computed on the
  balanced fit.  `k_mixis_bal_common` is the k̂ of the realized common
  weights of the balanced fit.
- Config: `balanced = TRUE`.
- Columns: `elpd_mixis_bal`, `mcse_mixis_bal`, `k_mixis_bal`,
  `k_mixis_bal_common`, `mcse_mixis_bal_total`,
  `bias_jensen_mixis_bal`.

## 6. CV bridge sampling

The CV bridge estimates the ratio of the normalizing constants of the
fold posterior and the full posterior (Meng and Wong 1996; Gronau et
al. 2017).  It bridges two real posteriors: the target is the fold
refit and the proposal is the full fit.  It evaluates the log density
(with Jacobian) of each fit at the unconstrained draws of the other:

    q22 = log_prob_full(u_full)    q21 = log_prob_fold(u_full)
    q12 = log_prob_full(u_fold)    q11 = log_prob_fold(u_fold)
    l1  = q11 − q12   (at fold draws)
    l2  = q21 − q22   (at full draws)

**Iteration.**  Set `l* = median(l1)`.  The mixing weights `s1`, `s2`
are the ESS shares of `l1` and `l2`, not the raw draw counts.  Start
at `r = 1` and repeat

    numi = exp(l2 − l*) / (s1 exp(l2 − l*) + s2 r)
    deni = 1 / (s1 exp(l1 − l*) + s2 r)
    r    = mean(numi) / mean(deni)

until `|Δ log r| < tol`.  The method computes these on the log scale:
`log numi` and `log deni` with a log-sum-exp of the two terms of the
denominator, and `log r` as the difference of the two log means.  No
term overflows or underflows, at any gap.  `l2 = −Inf` is permitted
(the term is 0); any other non-finite log-ratio is an error.  The
estimate is `elpd = −(log r + l*)`, that is `log Z_full − log Z_fold`.

**MCSE.**  The infinitesimal jackknife (IJ) of the computed estimate,
with an ESS correction on each side, in the delta form of §1.4.  The
estimate solves `F(r) = mean(numi) − r mean(deni) = 0`.  The sample
derivative of `F` is

    d = −b̄ − s2 mean(numi² / e2) + s2 r mean(deni²),   e2 = exp(l2 − l*)

and its expected value is `−b̄` when the two draw sets come from the
two densities of the bridge ratio.  With `ρ = d / (−b̄)`
(`dcheck_ratio_<id>`), the fold variance is

    var_meand = (ā² / b̄²) (var(numi) / (ESS(numi) ā²)
                           + var(deni) / (ESS(deni) b̄²))
    mcse      = sqrt(var_meand / r²) / ρ

The expected-derivative form `sqrt(var_meand / r²)` (`ρ = 1`) is the
form of the bridgesampling error measure.  The two forms agree
when the draw sets come from the densities of the ratio.  They differ
when a side has other draws: moment-matched draws (`cvbridge_mmall`),
or an approximate marginal (`cvbridge_int_la`).  `s2 r deni ≤ 1` on
every draw, so `ρ > 0` in exact arithmetic.  A `ρ` that is not finite
or not positive (a numerical failure) gives an NA MCSE; the bridge
trust rule flags such a fold (§10.5).  The RSS cell total leaves out
such a fold and counts it in `n_mcse_dropped_reps` (AUDIT.md §2.4).
The relative variance of each side is divided by its own draw count.

The ESS of each side is `ess_mean()` of the vector as one chain.  The
variant `mcse_<id>_ijfold` (`cvbridge`, `cvbridge_mmall`) is the same
fold variance from the IJ influences with the `r_eff` of each side by
chains (`ess_basic()`): the IJ total of a cell with this fold only
(§10.7).

The variant `mcse_<id>_lognormal` is the log-normal map of the same
relative variance, `sqrt(log(1 + mcse²))`.  So
`mcse² = exp(mcse_lognormal²) − 1`.  The bridge trust rule reads the
delta form.  `mlbridge_marg` (§8) keeps the expected-derivative form.

**Cross-density gap.**  `gap = |median(l1) − median(l2)|`, in nats.
It is not a Pareto k̂.  Above 50 nats ("wide") the bridge can be
biased at a small MCSE (§10.5).  Above 500 nats ("disjoint") the two
posteriors have almost no overlap.  The iteration then usually does
not converge.  A run that does not converge within `maxiter`
iterations gives `NA`, at any gap.

Both bridge methods run in one pass per fold.  `q22` and `q11` do not
depend on the transform, so the pass needs 6 log-density evaluations,
not 8.

### 6.1 `cvbridge`

- Computes: the plain CV bridge.
- Fit: full fit and fold refit, both with their sampler objects.
  Valid on LOO and LOGO.
- MCSE: `mcse_cvbridge` as above.  Cell total: the bridge IJ total
  when `ij_mcse = TRUE` (§10.7), else the RSS.
- Diagnostics: `mcse_cvbridge`, `gap_cvbridge` and
  `dcheck_ratio_cvbridge`.  Flag: the plain value is not finite, OR
  its MCSE is not finite (this includes a fold without a `d_check`
  MCSE: `dcheck_ratio_cvbridge` NA or not positive), OR
  `mcse_cvbridge ≥ 0.3`, OR `gap_cvbridge > 50`.  No bias predictor.
- Config: `ij_mcse = FALSE`, `ij_draws = FALSE`, `mcse_gate = 0.3`,
  `gap_wide = 50`.  Fixed: `tol = 1e-7`, `maxiter = 1000`,
  `gap_disjoint = 500`, `iter_drop_t_max = 3`.  `ij_mcse = TRUE` makes
  the master run every fold of a rep in one task.  `ij_draws = TRUE`
  needs `ij_mcse = TRUE`; it writes the per-draw IJ sidecar
  `<cell>_rep<NNN>_ijdraws.rds` with the bridge inputs of `cvbridge`
  and `cvbridge_mmall` (`AUDIT.md`).  For the MM inputs with one shift
  per block of draws (4 and 8 blocks), it adds four `log_density()`
  passes per fold.
- Columns: `elpd_cvbridge`, `mcse_cvbridge`, `mcse_cvbridge_lognormal`,
  `gap_cvbridge`, `dcheck_ratio_cvbridge`, `mcse_cvbridge_ijfold`.

### 6.2 `cvbridge_mmall`

- Computes: the same bridge after a mean moment-matching
  transform.  `δ = mean(u_fold) − mean(u_full)`, per coordinate.  The
  proposal draws move by `+δ` and the target draws by `−δ`:
  `q21 = log_prob_fold(u_full + δ)`, `q12 = log_prob_full(u_fold − δ)`.
  A translation has Jacobian 1, so the ratio of normalizing constants
  does not change.
- Fit: as `cvbridge`.
- MCSE: as `cvbridge`, on the shifted draws.  Cell total: the
  bridge IJ total when `cvbridge` runs with `ij_mcse = TRUE`, else the
  RSS.
- Diagnostics: `gap_cvbridge_mmall`.  Flag: the rule of
  `cvbridge`, applied to the columns of this method.
- Applied flag: `mm_cvbridge_mmall_applied` is the rescue decision
  of §11.1, evaluated on the plain component (`cvbridge`).  The column
  `elpd_cvbridge_mmall` holds the shifted value on every fold.
- Use: the rescue component of the composite `cvbridge_mm` (§9.1).
  As a method of its own, it is the reference of the `phase2a` cell
  (REFERENCES.md).
- Config: `mcse_gate = 0.3`, `gap_wide = 50`.
- Columns: `elpd_cvbridge_mmall`, `mcse_cvbridge_mmall`,
  `mcse_cvbridge_mmall_lognormal`, `gap_cvbridge_mmall`,
  `dcheck_ratio_cvbridge_mmall`, `mcse_cvbridge_mmall_ijfold`,
  `mm_cvbridge_mmall_applied`.

## 7. Brute force

Brute force refits the model without the fold and averages the
held-out likelihood over the refit draws:

    elpd = log mean_s exp(ll_fold[s])

For a LOGO fold, `ll_fold` is the joint log-likelihood of the group.
The method uses no importance sampling.  At finite S the estimate has
a downward Jensen bias (§10.2), so brute force is a scored method, not
an exact value.

### 7.1 `brute`

- Fit: fold refit.  Valid on LOO and LOGO.
- MCSE: `mcse_brute` is the delta form of §1.4 with uniform weights
  `w_s = 1/S`: `mcse = sqrt(c2 / r_eff)` with
  `c2 = Σ_s (lik_s − Ē)² / (S Ē)²`, `lik_s = exp(ll_fold[s])`,
  `Ē = mean(lik)` and `r_eff = ESS_basic(lik) / S` clamped to
  `[1e-3, 1]`.  The variant `mcse_brute_lognormal` is the loo MCSE:
  `var = Σ_s (lik_s − Ē)² / (S² r_eff)`,
  `mcse = sqrt(log(1 + var / Ē²))`, with `r_eff = ESS_mean(ll_fold) / S`.
  `mcse_truncgpd_brute` and `mcse_truncgpd_brute_hybrid` are the
  truncated-GPD MCSEs at the physical and the hybrid bound (§10.2).
  They divide the variance by `S relESS`; the `_sdiv` columns divide
  by `S` (§10.2).  The cell total is the RSS of
  `mcse_truncgpd_brute_hybrid`.
- Diagnostics:
  - `k_brute`: the Pareto k̂ of the raw per-draw likelihood
    `exp(ll_fold − max ll_fold)`.
  - `k_truncgpd_brute`: the shape of the truncated-GPD fit.
  - `bias_jensen_truncgpd_brute_hybrid`: the bias predictor.
  - Flag (the dangerous-fold rule): `k_truncgpd_brute > 0.7` AND
    `|bias_jensen_truncgpd_brute_hybrid| > 1`, over the folds where
    both are finite.
- Config: none.
- Columns: `elpd_brute`, `mcse_brute`, `mcse_brute_lognormal`,
  `k_brute`, `bias_jensen_truncgpd_brute`,
  `bias_jensen_truncgpd_brute_sdiv`, `mcse_truncgpd_brute`,
  `mcse_truncgpd_brute_sdiv`, `bias_jensen_truncgpd_brute_hybrid`,
  `bias_jensen_truncgpd_brute_hybrid_sdiv`,
  `mcse_truncgpd_brute_hybrid`, `mcse_truncgpd_brute_hybrid_sdiv`,
  `k_truncgpd_brute`, `rel_ess_truncgpd_brute`.

### 7.2 `brute_mm`

- Computes: `brute`, plus importance-weighted moment matching
  (IWMM; Paananen et al. 2021) of the fold-refit draws on the folds
  where the moment-matching trigger fires.  The method calls `iwmm::moment_match()` with the
  fold posterior as the proposal and the held-out log-likelihood as the
  expectation function (`log_expectation_fun = TRUE`).  The other
  arguments are `k_threshold = 0.5`, `cov_transform = TRUE` and
  `split = TRUE`.  If the first call gives no finite positive
  expectation, a second call uses `split = FALSE`.  The MM estimate is
  `log(expectation)`.  If both calls fail, MM did not run on the fold.
- The moment-matching trigger selects the folds for MM:

      fire  ⇔  |bias_jensen_truncgpd_brute_hybrid| > bias_gate
               OR  k_brute > k_gate

  with `bias_gate = 1` (nat) and `k_gate = 1`.  Both inputs are the
  values that the `brute` columns report; the bias input is the default
  column, which divides by `S relESS` (§10.2), not the `_sdiv` column.
  A non-finite input counts as "not fired" on its own side.  If both
  inputs are `NA`, the trigger does not fire.
  - The `k > 1` condition sends the extreme-tail folds to MM.  On
    these folds the bias predictor is reliable only as a rank.
  - The bias condition does not fire on the moderate-k folds that the
    truncated-GPD correction shows to be safe.  A trigger on
    `k_brute > 0.7` alone fires too often.  On 7 brms LOO cells ×
    100 reps, the trigger fires 17 times per rep against 26 (35 %
    fewer),
    with no material loss of accuracy.
- Post-MM check: the estimator keeps the MM value only if the
  transform reduced the tail:

      mm_brute_mm_applied  ⇔  the trigger fires
                              AND MM returned a finite estimate
                              AND k_F ≤ loo_kf   (loo_kf = 0.7)

  `k_F` is the functional k̂ of the IWMM run.  If `k_F` is `NA`, the
  check refuses.  Without the check, MM overcorrects: on one measured
  cell by about −13 nat, with `k_F` from 1.31 to 3.81 on the triggered
  folds.  The derived row `brute_mmraw` (§7.3) keeps the value without
  the check.
- Reported value: `elpd_brute_mm` is the MM value on the folds
  where `mm_brute_mm_applied` is `TRUE`, and the `brute` value on the
  other folds.  The rule runs inside the estimator, not at assembly.
- Fit: fold refit with its sampler object.  A missing `iwmm`
  package stops the task.
- MCSE: where the estimator keeps the MM value, the delta form of
  §1.4 on the post-MM draws with the IWMM weights, PSIS-smoothed
  first: `L_s = w_s (g_s / Ē − 1)`, `mcse = sqrt(Σ_s L_s² / r_eff)`,
  with `g_s` the post-MM likelihood, `Ē = Σ_s w_s g_s` and
  `r_eff = ESS_basic(L) / S` clamped to `[1e-3, 1]`.  The variant
  `mcse_brute_mm_lognormal` is the loo MCSE:
  `var = Σ_s w_s² (g_s − Ē)² / r_eff`, `mcse = sqrt(log(1 + var/Ē²))`,
  with `r_eff = ESS_mean(log g) / S`.
  On the other folds, `mcse_brute` (and `mcse_brute_lognormal`).  The
  audit cell total is the RSS
  of `mcse_truncgpd_brute_mmraw` on the folds where the MM value is
  kept and of `mcse_truncgpd_brute_hybrid` on the other folds.
- Diagnostics:
  - `k_brute_mm`: `max(k_w, k_F)` of the IWMM run where the MM value
    is kept, `k_brute` elsewhere.
  - `mm_brute_mm_applied`: the decision above.
  - Flag (audit): the rate of the moment-matching trigger, from
    `k_brute` and `bias_jensen_truncgpd_brute_hybrid`.  The trigger
    rate can be higher than the rate of `mm_brute_mm_applied`.  A frame
    without the trigger inputs uses `mm_brute_mm_applied`.
  - Bias predictor: `bias_jensen_truncgpd_brute_mmraw` where the MM
    value is kept, `bias_jensen_truncgpd_brute_hybrid` elsewhere.
- Config: `bias_gate = 1`, `k_gate = 1` (the trigger).  Fixed:
  `loo_kf = 0.7` (post-MM check), `k_threshold = 0.5`.
  `bias_gate = −1` forces MM on every fold; `bias_gate = Inf`,
  `k_gate = Inf` turns MM off.  Both gate constants are operational
  choices.
- Columns: the checked result `elpd_brute_mm`, `mcse_brute_mm`,
  `mcse_brute_mm_lognormal`, `k_brute_mm`, `mm_brute_mm_applied`; the
  unchecked MM value `elpd_brute_mmraw`, `mcse_brute_mmraw`,
  `mcse_brute_mmraw_lognormal`, `k_brute_mmraw`; and the
  truncated-GPD fit of the post-MM summand
  `bias_jensen_truncgpd_brute_mmraw`,
  `bias_jensen_truncgpd_brute_mmraw_sdiv`, `mcse_truncgpd_brute_mmraw`,
  `mcse_truncgpd_brute_mmraw_sdiv`, `k_truncgpd_brute_mmraw`,
  `rel_ess_truncgpd_brute_mmraw`.  The relESS of the post-MM pair is
  that of the influence series of the weighted (post-MM) estimate, by
  halves after the iwmm split step (§1.4).  The audit reads the `brute` columns of
  the same arm for the folds without MM.

### 7.3 `brute_mmraw` (derived audit row)

- What it is: the MM value of `brute_mm` without the post-MM
  check.  `brute_mm` writes its columns.  The audit scores it as a
  row of its own, so that the effect of the post-MM check is visible.
- Not a method: `run_sweep()` refuses the id as "a derived audit
  row" and names `brute_mm`, which writes its columns.  The keyword
  `headline` does not include it.
- Value: `elpd_brute_mmraw` is the MM value on every fold where
  the moment-matching trigger fired and MM ran, and the `brute` value on the other folds.
- MCSE: `mcse_brute_mmraw` is the loo MCSE of that value.  The
  audit cell total is the RSS of `mcse_truncgpd_brute_mmraw` where it
  is finite and of `mcse_truncgpd_brute_hybrid` elsewhere.
- Diagnostics:
  - `k_brute_mmraw`: `max(k_w, k_F)` of the IWMM run where MM ran,
    `k_brute` elsewhere.  Flag: `k_brute_mmraw > 0.7`.
  - `bias_jensen_truncgpd_brute_mmraw`, `mcse_truncgpd_brute_mmraw`,
    `k_truncgpd_brute_mmraw`: the truncated-GPD fit of the post-MM
    summand `w_s p(y | θ'_s)`, with no upper bound.  `NA` where MM did
    not run.
  - Bias predictor: the post-MM column where it is finite, the
    `brute` hybrid column elsewhere.

## 8. Integrated methods

### 8.1 Integration and the Stan programs

An integrated method integrates the group-level parameter `b_g` of
the held-out group out of the held-out score:

    log M_g(θ) = log ∫ p(y_g | θ, b_g) p(b_g | θ) db_g

The global parameters `θ` stay draws.  PSIS, MixIS or brute force
handles them as in the conditional methods.  For LOO with groups, the integrated score of
observation `i` is `log p(y_i | y_{g(i)∖i}, θ)`.  Integration removes
the failure of PSIS-LOO when a held-out observation is the only one of
its group.

A cell-specific Stan program computes `log M_g` in its generated
quantities.  Three integration modes exist:

| mode | integration |
|---|---|
| `an` | analytic (for example a normal data model) |
| `qu` | numerical quadrature: adaptive `integrate_1d`, or a Gauss-Hermite rule |
| `la` | embedded Laplace approximation |

A cell supports only the modes that its program emits.  The field
`integration` of the cell lists them.  A LOGO cell and a LOO cell with
an `int` program must declare `integration`; `check_cell()` fails such
a cell otherwise.  On a LOO cell the program emits one mode.

The cell declares its extra Stan programs in the field `programs`,
named by role:

| role | program | methods |
|---|---|---|
| `mixis` | mixture program | `mixis`, `mixis_bal`; their fits also serve `mixis_*int_*` |
| `int` | integrate-loo (GQ only) | `psis_int_*`, `psis_mm_int_*`, `brute_int_*`, `mixis_*int_*` (not `*_la_isc`) |
| `isc` | ISC shell of the cell | `psis_int_la_isc`, `psis_mm_int_la_isc`, `brute_int_la_isc`, `mixis_*int_la_isc` |
| `marg` | fitted marginal model | `psis_marg` (LOO); `brute_marg`, `*bridge_marg` (LOGO) |

- `mixis`: when the role exists, `adapter_opts$mixis_mode` defaults to
  `"separate_stan"`.  A cell with `mixis_mode = "none"` has no MixIS
  method.
- `marg`: on a LOO cell the program gives a per-observation marginal
  log-likelihood (`psis_marg`, with the data of
  `adapter_opts$marg_data`).  On a LOGO cell it gives a per-group
  marginal log-likelihood (`brute_marg`, `mlbridge_marg`,
  `cvbridge_marg`).
- A request for a method on a cell without its program is an error.
  The keyword `headline` leaves such methods out.

The integrate-loo program has the same model and parameters as the
conditional model of the cell.  A GQ pass on existing draws therefore
gives the integrated log-likelihood without a new MCMC fit.  The
Gauss-Hermite weights come from the closed-form Hermite recurrence,
not from eigenvectors; the eigenvector weights are rounding noise at
a large node count.

The PSIS-based integrated methods use the PSIS recipe of §3.1:
`r_eff = 1` for the smoothing, then the influence MCSE `mcse_<id>`
and the loo variant `mcse_<id>_loopkg`.  Without an `r_eff` correction
the MCSE of integrated PSIS is about 2 times too small.

### 8.2 Integrated PSIS: `psis_int_<m>`

`psis_int_an`, `psis_int_la` and `psis_int_qu` share one recipe.
`<m>` is the integration mode.

- Computes: PSIS on the integrated fold log-likelihood from a GQ
  pass of the integrate-loo program on the full-fit draws.
  - LOGO cell: the integrated group log-likelihood `log M_g(θ)` of
    mode `<m>`.
  - LOO cell: the integrated per-observation log-likelihood
    `log p(y_i | y_{g(i)∖i}, θ)`, Stan variable `log_lik`.  The
    program emits one mode, the mode of the cell.  Only the id of
    that mode is valid: `psis_int_an` on `sleep`, `psis_int_qu` on
    `sleep_t` and `nabiximols`.
- Fit: full fit plus a GQ pass of the integrate-loo program.
  Valid on LOO and LOGO cells whose program emits mode `<m>`.
- MCSE: as `psis`.  Cell total: `mcse_psis_int_<m>_ij` (§10.7).
- Diagnostics: `k_psis_int_<m>`; flag `> 0.7`.  Bias predictor
  `bias_jensen_truncgpd_psis_int_<m>` (§10.4).
- Config: `mode = "<m>"`.
- Columns: `elpd_psis_int_<m>`, `mcse_psis_int_<m>`,
  `mcse_psis_int_<m>_loopkg`, `k_psis_int_<m>`, `mcse_psis_int_<m>_ij`,
  `bias_jensen_truncgpd_psis_int_<m>`.

### 8.3 `psis_int_an`

- Computes: the recipe of §8.2 with mode `an` (analytic; on a
  LOGO cell, Stan variable `log_lik_g`).
- Fit: full fit plus a GQ pass of the integrate-loo program.
  Valid on LOO and LOGO cells whose program emits mode `an`.
- MCSE: as `psis`.  Cell total: `mcse_psis_int_an_ij`.
- Diagnostics: `k_psis_int_an`; flag `> 0.7`.  Bias predictor
  `bias_jensen_truncgpd_psis_int_an`.
- Config: `mode = "an"`.
- Columns: `elpd_psis_int_an`, `mcse_psis_int_an`,
  `mcse_psis_int_an_loopkg`, `k_psis_int_an`, `mcse_psis_int_an_ij`,
  `bias_jensen_truncgpd_psis_int_an`.

### 8.4 `psis_int_la`

- Computes: as `psis_int_an`, with mode `la` (embedded Laplace;
  on a LOGO cell, Stan variable `log_lik_g_la`).
- Laplace bias: the Laplace approximation has a bias that no outer
  diagnostic detects.  `psis_int_la_isc` (§8.6) corrects it.
- Config: `mode = "la"`.
- Columns: `elpd_psis_int_la`, `mcse_psis_int_la`,
  `mcse_psis_int_la_loopkg`, `k_psis_int_la`, `mcse_psis_int_la_ij`,
  `bias_jensen_truncgpd_psis_int_la`.

### 8.5 `psis_int_qu`

- Computes: as `psis_int_an`, with mode `qu` (quadrature; on a
  LOGO cell, Stan variable `log_lik_g_qu`, or `log_lik_g` when the
  program emits only one variant).
- Config: `mode = "qu"`.
- Columns: `elpd_psis_int_qu`, `mcse_psis_int_qu`,
  `mcse_psis_int_qu_loopkg`, `k_psis_int_qu`, `mcse_psis_int_qu_ij`,
  `bias_jensen_truncgpd_psis_int_qu`.

### 8.6 `psis_int_la_isc`

- Computes: `psis_int_la` with an importance-sampling correction
  of the Laplace marginal for every (draw, group) pair.  For each
  full-fit draw and group, the ISC shell estimates `M_g(θ)` by
  importance sampling against the Laplace normal.  The proposal is
  split.  The points are randomized quasi-Monte Carlo (RQMC) points: a
  rank-1 lattice with a tent transform and a random Cranley-Patterson
  shift (Cranley and Patterson 1976).  The method then runs PSIS-LOGO
  on the corrected S × G matrix.
- Why per draw: a constant shift per fold does not change the PSIS
  weights, so it cannot move the outer diagnostic.  On one measured
  cell the outer `k̂` stays at 1.14 under a shift and falls to 0.79
  under the per-draw correction.
- Debias of the replicates: with `r ≥ 2` independent random
  shifts, the shell averages the replicates on the natural scale and
  adds `s² / (2r)` on the log scale.  `s²` is the sample variance of
  the `r` log estimates.
- Fit: full fit plus a GQ pass of the cell's ISC shell.  The shell
  needs `laplace_latent_solve_tol`, which CmdStan 2.40.0 and later
  provide.  The only engine is Stan; there is no fallback.
- MCSE: the PSIS MCSE of §3.1 on the corrected matrix.  Cell total:
  `mcse_psis_int_la_isc_ij`.  At 100 reps, the IJ / realized-SD ratio
  is 0.95 to 1.01, against 0.67 to 0.78 for the RSS.
- Diagnostics: `k_psis_int_la_isc`; flag `> 0.7`.  Bias
  predictor `bias_jensen_truncgpd_psis_int_la_isc`: the PSIS predictor
  of §10.4 on the corrected column, as for `psis_int_la`.
  `la_isc_engine_used` is always `"stan"`.
- Config: `mode = "la"`, `mis = 64` (points per estimate),
  `qmc = 2` (lattice plus tent), `nu = 0`, `chains = 1`, `r = 2`
  (replicates), `split = 1`, `splitvar = 2` (two-piece split),
  `split_r = 3` (probe radius in SD), `engine = "stan"`.  Fixed: no
  smoothing of the inner weights, no tuning of `nu`, embedded-Laplace
  `tolerance = 1e-6`, `solver = 1`.
- Columns: `elpd_psis_int_la_isc`, `mcse_psis_int_la_isc`,
  `mcse_psis_int_la_isc_loopkg`, `k_psis_int_la_isc`,
  `mcse_psis_int_la_isc_ij`,
  `bias_jensen_truncgpd_psis_int_la_isc`, `la_isc_engine_used`.

**The same correction on other draws.**  Three further methods apply
the per-draw correction of this section, with the same shell and the
same configuration, to other draws:

| id | draws | columns and diagnostics as |
|---|---|---|
| `mixis_int_la_isc` | the mixture fit of `mixis` | `mixis_int_la` (§8.10.3) |
| `mixis_bal_int_la_isc` | the balanced mixture fit of `mixis_bal` | `mixis_bal_int_la` (§8.10.6) |
| `brute_int_la_isc` | the fold refit | `brute_int_la` (§8.8.3) |

The two MixIS methods correct every group: the MixIS closed form reads
every column of the fold matrix.  On a fold refit the shell corrects
the held-out group only.  The data variable `isc_group` names that
group, and the other entries of the shell output stay NaN.  So one
refit pass costs one group and not `N_1` groups.  The three methods
need `programs$isc` and not `programs$int`.

The replicate combination differs between them.  The MixIS weight of a
fold is the reciprocal of the marginal, `1 / M_g(θ)`, and the
log-scale term `s² / (2r)` removes about half of the second-order bias
of that reciprocal, so the two MixIS methods keep the debias of this
section, as `psis_int_la_isc` does.  The remaining half keeps its sign:
`1 / M_g` is convex, so the estimate of the reciprocal is too large on
average.  `brute_int_la_isc` reports
`log mean_s M_g(θ_s)`, so the quantity that must be unbiased is
`M_g(θ_s)` on the natural scale; it combines the replicates by their
plain mean and the log-scale term would be an overcorrection.

### 8.7 `psis_marg`

- Computes: PSIS-LOO on the per-observation log-likelihood of a
  fitted marginal model (the `marg` program of a LOO cell).  The
  program integrates an observation-level latent with `integrate_1d`.
  It has its own parameters and data source
  (`adapter_opts$marg_data`), so it needs its own MCMC fit; a GQ pass
  is not sufficient.  Only cells that declare this program have the
  method.
- Fit: the marginal full fit, one per rep.  Valid on LOO cells.
- MCSE: as `psis`.  Cell total: RSS (no IJ column).
- Diagnostics: `k_psis_marg`; flag `> 0.7`.  Bias predictor
  `bias_jensen_truncgpd_psis_marg`.
- Config: `mode = "an"`, `reltol = 1e-4` (the `integrate_1d`
  relative tolerance).  At `1e-6`, 4 % to 10 % of reps fail when
  `integrate_1d` reaches its iteration limit.  At `1e-3`, `k̂` rises on
  about 30 % of reps.
- Columns: `elpd_psis_marg`, `mcse_psis_marg`, `mcse_psis_marg_loopkg`,
  `k_psis_marg`, `bias_jensen_truncgpd_psis_marg`.

### 8.8 Integrated brute force: `brute_int_<m>`

`brute_int_{an,qu,la}` run the integrate-loo program as a GQ pass on
the draws of the conditional fold refit and read column `g`:

    elpd_g = log mean_s M_g(θ_s)

The vector statistics are those of `brute` (§7.1).  The bounds of the
truncated-GPD fit are the conditional bounds of `brute`:
the physical bound of the held-out group under the refit draws, and
the full-data bound of the conditional log-likelihood.  The physical
bound stays valid: `M_g(θ)` is at most the supremum of the conditional
likelihood.  The full-data bound is a heuristic, as for `brute`: it is
the largest conditional likelihood at the full-fit draws, not a
supremum.  Valid on LOGO cells, and on LOO cells with an integrate-loo
program (sleep, sleep_t, nabiximols, roaches).  On a LOO cell the GQ
pass uses the full-data Stan data, so column `i` at the draws of the
refit without observation `i` is `log p(y_i | y_{g(i)\i}, θ)`, the
held-out score of `psis_int_<m>`:
`elpd_i = log mean_s p(y_i | y_{g(i)\i}, θ_s)`.  In roaches each level
holds one observation, so `y_{g(i)\i}` is empty and the score is
`log p(y_i | θ)` with the observation's intercept integrated out.  The
bounds are those of `brute` on the same fold.  Cost: slow; one fold
refit and one GQ pass per fold.  The pass computes every group of the
program unless the program declares `int_group` (sleep_t), which limits
it to the group of the fold.

For all three:

- MCSE: `mcse_<id>` as `mcse_brute`.  Cell total: RSS of
  `mcse_<id>`.
- Diagnostics: `k_<id>` (raw likelihood k̂), the physical and the
  hybrid truncated-GPD pairs, and `k_truncgpd_<id>` (the shape of the
  truncated-GPD fit).  Bias predictor:
  `bias_jensen_truncgpd_<id>_hybrid`.
  - Flag: the rule of `brute` (§7.1) on the columns of the
    method: `k_truncgpd_<id> > 0.7` AND
    `|bias_jensen_truncgpd_<id>_hybrid| > 1`, over the folds where
    both are finite.
- Columns: `elpd_<id>`, `mcse_<id>`, `mcse_<id>_lognormal`, `k_<id>`,
  `bias_jensen_truncgpd_<id>`, `bias_jensen_truncgpd_<id>_sdiv`,
  `mcse_truncgpd_<id>`, `mcse_truncgpd_<id>_sdiv`,
  `bias_jensen_truncgpd_<id>_hybrid`,
  `bias_jensen_truncgpd_<id>_hybrid_sdiv`,
  `mcse_truncgpd_<id>_hybrid`, `mcse_truncgpd_<id>_hybrid_sdiv`,
  `k_truncgpd_<id>`, `rel_ess_truncgpd_<id>`.  The truncated-GPD MCSE
  divides by `S relESS`; `_sdiv` divides by `S` (§10.2).

#### 8.8.1 `brute_int_an`

Mode `an`.  Config: `mode = "an"`.  Columns as above with
`<id> = brute_int_an`.

#### 8.8.2 `brute_int_qu`

Mode `qu`.  Config: `mode = "qu"`.  Columns as above with
`<id> = brute_int_qu`.

#### 8.8.3 `brute_int_la`

Mode `la`.  Config: `mode = "la"`.  Columns as above with
`<id> = brute_int_la`.

### 8.9 `brute_marg`

- Computes: integrated brute force on the marginal model.  The
  method refits the fitted marginal model (`marg` program) without
  group `g` and reads the marginal log-likelihood of the group from it:
  `elpd_g = log mean_s exp(log_lik_g[s, g])`.  The likelihood of the
  marginal model already integrates out the group-level parameters.
- Fit: the marginal fold refit.  `mlbridge_marg` and `cvbridge_marg`
  use the same refit when one of them runs in the same task.  Valid
  on LOGO cells, class `brms`, only where the cell has a `marg`
  program.
- MCSE, diagnostics: as §8.8.  The method passes no bound to the
  truncated-GPD fit, so the physical pair uses only the `τ_M` cap and
  the hybrid pair is `NA`.  The adapter bound reads the conditional
  model, not the marginal fit.  The full-data bound needs the full
  marginal fit, and this method does not make that fit.
- Bias predictor: `bias_jensen_truncgpd_brute_marg`, the physical
  column with `p_max = Inf`.  At k̂ > 1 it depends on S (§10.3).
- Flag: the rule of `brute` (§7.1) with this bias column:
  `k_truncgpd_brute_marg > 0.7` AND
  `|bias_jensen_truncgpd_brute_marg| > 1`, over the folds where both
  are finite.
- Config: none.
- Columns: `elpd_brute_marg`, `mcse_brute_marg`,
  `mcse_brute_marg_lognormal`, `k_brute_marg`,
  `bias_jensen_truncgpd_brute_marg`,
  `bias_jensen_truncgpd_brute_marg_sdiv`, `mcse_truncgpd_brute_marg`,
  `mcse_truncgpd_brute_marg_sdiv`,
  `bias_jensen_truncgpd_brute_marg_hybrid`,
  `bias_jensen_truncgpd_brute_marg_hybrid_sdiv`,
  `mcse_truncgpd_brute_marg_hybrid`,
  `mcse_truncgpd_brute_marg_hybrid_sdiv`, `k_truncgpd_brute_marg`,
  `rel_ess_truncgpd_brute_marg`.

### 8.10 Integrated MixIS

`mixis_int_*` and `mixis_bal_int_*` apply the MixIS closed form of §5
to the fold matrix of the integrate-loo program.  On a LOGO cell it is
the S × G matrix of `log M_g(θ_s)`.  On a LOO cell it is the S × N
matrix of `log p(y_n | y_{g∖n}, θ_s)`, with g the group of
observation n.  A GQ pass evaluates the matrix on the draws of the
mixture fit of `mixis` (or of `mixis_bal` for `mixis_bal_int_*`).
Integration of the group effects out of the conditional mixture target
gives the integrated mixture target, so the methods need no extra MCMC
fit.  For LOO, with `b` the group effects, integrating `b` out of
`p(θ, b | y) / p(y_n | b_g, θ)` gives `p(θ | y) / p(y_n | y_{g∖n}, θ)`.
The identity needs two conditions: `y_g` is conditionally independent
given `(b_g, θ)`, and the integrate-loo program integrates every group
effect.  With `qu` and `la` it holds up to the integration error.
Valid on LOO and LOGO cells.  Cost: fast.

For all six:

- MCSE, diagnostics: as §5.  Cell total: `mcse_<id>_total`.  Bias
  predictor: `bias_jensen_<id>`.  Flag: the rule of `mixis` on the
  columns of the method: `max(k_<id>, k_<id>_common) > 0.7`, or both
  `NA`.
- Columns: `elpd_<id>`, `mcse_<id>`, `k_<id>`, `k_<id>_common`,
  `mcse_<id>_total`, `bias_jensen_<id>`.

#### 8.10.1 `mixis_int_an`

Mixture fit, mode `an`.  Config: `mode = "an"`.

#### 8.10.2 `mixis_int_qu`

Mixture fit, mode `qu`.  Config: `mode = "qu"`.

#### 8.10.3 `mixis_int_la`

Mixture fit, mode `la`.  Config: `mode = "la"`.

#### 8.10.4 `mixis_bal_int_an`

Balanced mixture fit, mode `an`.  Config: `mode = "an"`.

#### 8.10.5 `mixis_bal_int_qu`

Balanced mixture fit, mode `qu`.  Config: `mode = "qu"`.

#### 8.10.6 `mixis_bal_int_la`

Balanced mixture fit, mode `la`.  Config: `mode = "la"`.

### 8.11 `mlbridge_marg`

- Computes: integrated bridge sampling on the marginal model.  The
  method estimates the log marginal likelihood of the marginal full fit
  and of the marginal fold refit.  Each estimate bridges the posterior
  against a fitted normal proposal (Gronau et al. 2017): the first half
  of the chains gives the mean and covariance of the proposal, the
  other half are the posterior draws of the bridge, and as many
  proposal draws come from a seeded RNG.  The iteration and its MCSE
  are those of §6, with the chain-aware ESS of the posterior draws and
  independent proposal draws.  Then `elpd_g = logml_full − logml_fold`.
  Each fold bridges the full fit with its own proposal seed, so the
  proposal errors of `logml_full` are independent across the folds of
  a rep.  One shared estimate would enter the cell total with the same
  error `G` times.
- Fit: both marginal fits, shared with `cvbridge_marg` and
  `brute_marg`.  A fit with a non-finite unconstrained draw is refitted
  with a new seed: 3 attempts for the marginal full fit, 2 for a
  marginal fold refit.  A bridge run that is not finite is repeated
  with the next proposal seed, as many times.  Valid on LOGO cells,
  class `brms`, only where the cell has a `marg` program.
- MCSE: `sqrt(mcse_full² + mcse_fold²)` of the two log marginal
  likelihoods, each the delta-form bridge MCSE of §6; the two fits are
  independent.  `NA` when either is not finite.  Cell total: RSS.
  `mcse_mlbridge_marg_lognormal` is the same sum of the two log-normal
  forms.
- Diagnostics: flag: the value is not finite, OR
  `mcse_mlbridge_marg ≥ 0.3`.  No bias predictor.
- Config: `proposal_fit = "sample"` (default, the sample covariance)
  or `"hybrid"`: the proposal covariance is then the matrix geometric
  mean of the sample covariance and the score-matching covariance (the
  inverse covariance of the centred posterior gradients at the
  proposal-fit draws; Seyboldt, Carlson and Carpenter 2026).  It
  helps when the number of parameters is not small relative to the
  number of proposal-fit draws.  Without gradients it falls back to
  the sample covariance.
- Columns: `elpd_mlbridge_marg`, `mcse_mlbridge_marg`,
  `mcse_mlbridge_marg_lognormal`.

### 8.12 `cvbridge_marg`

- Computes: the CV bridge of §6 between the full and the
  leave-group-out marginal posteriors, with no proposal distribution.
- Fit: both marginal fits (shared with `mlbridge_marg`).  Valid on
  LOGO cells, only where the cell has a `marg` program.
- MCSE: the bridge MCSE of §6.  Cell total: RSS.
- Rescue: the method can compute the mean-MM bridge of §6.2 and
  use it on a suspect fold.  The default config sets both thresholds
  to `Inf`, which turns the rescue off.  `mm_cvbridge_marg_applied` is
  then `FALSE` on every fold, also on a fold whose plain bridge failed.
  On one measured cell the rescue increases the cross-rep SD from 0.83
  to 10.7 nat.
- Diagnostics: `gap_cvbridge_marg`, the cross-density gap (§10.5)
  of the bridge (plain or mean-MM) that gave the reported value.
  Flag: the bridge trust rule of `cvbridge` (§10.5) on the columns of
  the method, with the constants of `cvbridge`: the value is not
  finite, OR `mcse_cvbridge_marg ≥ 0.3`, OR `gap_cvbridge_marg > 50`.
  The `Inf` thresholds of the config turn the rescue off; they are not
  flag thresholds.  No bias predictor.
- Config: `mm_modes = "mean"`, `mcse_gate = Inf`, `gap_wide = Inf`.
- Columns: `elpd_cvbridge_marg`, `mcse_cvbridge_marg`,
  `mcse_cvbridge_marg_lognormal`, `gap_cvbridge_marg`,
  `dcheck_ratio_cvbridge_marg`, `mm_cvbridge_marg_applied`.

### 8.13 Integrated PSIS with moment matching: `psis_mm_int_<m>`

- Computes: `psis_mm` (§4.1) on the integrated fold
  log-likelihood of `psis_int_<m>` (§8.2): on a LOGO cell the group
  log-likelihood `log_lik_g[_qu|_la]`, on a LOO cell the
  per-observation `log_lik` of the mode of the cell.  MM fires when
  the plain integrated `k̂ > k_threshold`.  On the other folds the
  method reports the plain integrated PSIS values, which are the
  values of `psis_int_<m>`.
- Log-likelihood at transformed draws: the integrate-loo program
  runs as generated quantities on the constrained transformed draws
  (`integrated_log_lik_upars()`).  At the original draws this is the
  value of the GQ pass of §8.1.  The method uses no R copy of the
  marginal.
- Boundary draws: an MM transformation can move a draw onto a
  constraint boundary (for example a zero in a
  `cholesky_factor_corr`).  Stan's `log_prob()` then throws a domain
  exception.  The method maps that exception to a log density of
  `−Inf`; any other error stops the MM run.  The draw gets zero
  weight in loo.  The log-likelihood closure does not send such a draw
  to the generated quantities and returns 0 for it.
  `n_lp_inf_<id>` counts the draws mapped to `−Inf` in all log-density
  calls of the fold.  loo rejects an MM step that throws, but its
  split step has no such protection.  The split step is the only call
  that evaluates the inverse-transformed draws.
- Fit: full fit with its sampler object, plus the GQ pass of the
  integrate-loo program.  Valid on LOO and LOGO cells whose program
  emits mode `<m>`.
- MCSE: as `psis_mm`: the post-MM delta form where MM ran, the plain
  integrated MCSE elsewhere; `mcse_<id>_loopkg` is loo's MCSE as returned
  where MM ran and `mcse_psis_int_<m>_loopkg` elsewhere.  Cell total:
  RSS.
- Diagnostics: `k_<id>`, `k_w_<id>`, `k_F_<id>` as in §4.  The
  method fits `k_F` and the Jensen term on the draws with a nonzero
  post-MM weight.  The audit flag reads `k_w_<id>` where MM is applied
  and `k_<id>` elsewhere; threshold `> 0.7`.
- Bias predictor: 0 on the folds where MM is applied, the plain
  predictor `bias_jensen_truncgpd_psis_int_<m>` on the other folds.
  It needs the plain method `psis_int_<m>` in the same arm.
  `bias_jensen_truncgpd_<id>` is the post-MM Jensen term of §4.1,
  which the audit does not read.
- Failure: a failed MM run is a passthrough to the plain
  integrated PSIS value with `mm_<id>_applied = FALSE`.  The other
  folds of the rep keep their values.
- Config: `mode = "<m>"`, `k_threshold = 0.7`,
  `max_iters = 30`, `split = TRUE`, `cov = TRUE`,
  `tail_reff = "one"`.  The tail rule is the one of §4, on the PSIS
  steps of the integrated MM run.  There is no variant with a post-MM
  check.
- Columns: `elpd_<id>`, `mcse_<id>`, `mcse_<id>_loopkg`, `k_<id>`,
  `k_w_<id>`, `k_F_<id>`, `bias_jensen_truncgpd_<id>`,
  `bias_jensen_truncgpd_<id>_wlik`, `mm_<id>_applied`, `n_lp_inf_<id>`.
- ISC variant `psis_mm_int_la_isc`: the same method on the corrected
  Laplace marginal of `psis_int_la_isc` (§8.6).  The MM decision
  (`k̂ > k_threshold`) and the values of the folds without MM are those
  of `psis_int_la_isc` on the same fit (the same GQ pass and seed),
  unless the sweep overrides the ISC configuration of
  `psis_int_la_isc`.  At the transformed draws, the cell's ISC shell
  runs as generated quantities on the constrained draws
  (`isc_log_lik_upars()`).  The shell takes the per-group latents
  `r_1_*` from the constrained draws as the warm start.  A call
  corrects the held-out group only (`isc_group`), with the seed of the
  full fit, so its inner random numbers differ from those of the full
  pass.  MM therefore starts from this call at the original draws:
  all k comparisons inside MM use one random-number stream.  When the
  start k is at or below the threshold, MM makes no step and reports
  the PSIS values of the start call with `mm_<id>_applied = TRUE`.
  The audit then reads such a fold as an MM fold: bias predictor 0
  and the flag on `k_w_<id>`, which is the start k.
  The replicate debias is the log-scale debias of `psis_int_la_isc`.
  The bias predictor uses `bias_jensen_truncgpd_psis_int_la_isc`, so
  it needs `psis_int_la_isc` in the same arm.  `config` holds the MM
  fields only; the ISC configuration is the registry configuration of
  `psis_int_la_isc`.  LOGO cells whose ISC shell declares `isc_group`
  only.

### 8.14 Integrated CV bridge: `cvbridge_int_<m>`

- Computes: the CV bridge of §6 between the full and the leave-fold-out
  posteriors of the marginal model, from the draws of the conditional
  fits.  The θ-marginal of the conditional posterior is the posterior
  of the marginal model, so the two marginal posteriors differ by the
  factor `M_g(θ)`: `p(θ | y_{−g}) / p(θ | y) ∝ 1 / M_g(θ)`.  The bridge
  with target = fold and proposal = full takes `l1 = −log M_g(θ)` at
  the fold-refit draws and `l2 = −log M_g(θ)` at the full-fit draws,
  and gives `elpd_g = −log r`.  On a LOO cell `M_g` is the integrated
  score `p(y_n | y_{g∖n}, θ)` of §8.2.  No marginal model is fitted, and
  no log density is evaluated at the draws of the other fit.
- Fit: the fold refit and the full fit, with a GQ pass of the
  integrate-loo program on each.  The two GQ matrices are those of
  `brute_int_<m>` (§8.8) and `psis_int_<m>` (§8.2); a task that runs
  these methods too makes no extra pass.  Valid on LOO and LOGO cells
  with the mode in `integration`.
- Non-finite draws: a draw whose marginal is not finite (a failed
  quadrature or Laplace evaluation, or `M_g = 0`) is left out of its
  side before the bridge.  `n_lp_inf_<id>` counts these draws on both
  sides.  A side with no finite draw gives `NA`.
- MCSE: the bridge MCSE of §6.  Cell total: the IJ total of the CV
  bridge (§10.7) when the method runs with `ij_mcse = TRUE`, else the
  RSS.  The RSS ignores the covariance between folds that comes from
  the shared full-fit draws.  A draw left out of a side does not enter
  the estimate, so its IJ term is 0; the other terms keep the scale of
  the finite draws, and the full-fit terms keep the index of the
  full-fit draws.  No rescue: the draws of both sides are draws of the
  two marginal posteriors.
- Laplace: `cvbridge_int_la` has the error of the Laplace marginal
  (§8.6).  There is no `_la_isc` variant.
- Diagnostics: `gap_<id>`, the cross-density gap (§10.5).  Flag: the
  bridge trust rule of `cvbridge` on the columns of the method: the
  value or its MCSE is not finite (§10.5), OR `mcse_<id> ≥ 0.3`, OR
  `gap_<id> > 50`.  No bias predictor.
- Draws sidecar: the full-fit matrix is kept with `--keep-draws` (as for
  `psis_int_<m>`); the fold-refit column is kept only when
  `brute_int_<m>` runs in the same arm.
- Config: `mode` (the mode of the id), `ij_mcse = FALSE`.
  `ij_mcse = TRUE` makes the master run every fold of the rep in one
  task.  Not in `headline`: a sweep runs it only when it names it.
- Columns: `elpd_<id>`, `mcse_<id>`, `mcse_<id>_lognormal`, `gap_<id>`,
  `dcheck_ratio_<id>`, `n_lp_inf_<id>`.

## 9. Composites

A composite has no estimator and no fit.  The assembly step fills its
column from the columns of its two components (§11).  The worker
never writes a composite column.  The assembly step skips a composite
whose components are absent.  The composition adds two columns:
`elpd_<id>` and `mm_<id>_applied` (`TRUE` where the fold took the
rescue component).

### 9.1 `cvbridge_mm`

- Components: `cvbridge` (plain component), `cvbridge_mmall`
  (rescue component).
- Value: `elpd_cvbridge_mmall` where the bridge trust rule calls
  the fold suspect (§11.1), else `elpd_cvbridge`.
- MCSE: per fold the MCSE of the chosen component; cell total RSS.
- Flag: the rescue rate.  No bias predictor.
- Valid on: LOO and LOGO.
- Use: the reference of most cells (REFERENCES.md).
- Columns: `elpd_cvbridge_mm`, `mm_cvbridge_mm_applied`.

`brute_mm` (§7.2) is not a composite: its rule runs inside the
estimator.

## 10. Diagnostics

All thresholds below are operational choices.  They are not derived
bounds.

### 10.1 Pareto k̂

**Convention.**  Every k̂ comes from one function, `pareto_k()`.  It
calls `posterior::pareto_khat()` with `r_eff = 1` and the right tail,
on the raw summand (or on log weights).  It returns `NA` for a
non-finite or all-zero input.  The alternative (both tails, `r_eff`
from the ESS) mixes the left tail of zeros with a shorter tail length.
Its values are not comparable across methods.

**Thresholds.**  The audit flags a fold at `k̂ > 0.7` for every
method.  `0.7` is the loo and brms threshold for PSIS-smoothed
weights (Vehtari et al. 2024).  For un-smoothed weights the
theoretical threshold is `k̂ ≥ 0.5`; the audit uses `0.7` there too.

| diagnostic | summand | methods |
|---|---|---|
| `k_psis` and PSIS k̂ | raw ratios `1/p(y_fold \| θ_s)` | §3, §8.2-8.7 |
| `k_w` | post-MM weights `w_s` | §4, §7.2, §8.13 |
| `k_F` | functional `w_s p(y_fold \| θ_s)` | §4, §7.2, §8.13 |
| `k_brute` | raw likelihood `p(y_fold \| θ_s)` | §7.1, §8.8 |
| `k_truncgpd_*` | GPD shape of the truncated-GPD fit | §7, §10.2 |
| `k_mixis`, `k_mixis_common` | `v` weights; `u` weights | §5, §10.6 |

**PSIS k̂.**  `k_psis > 0.7` means that the PSIS estimate of the fold
is not reliable.  It is the trigger of moment matching.

**`k_w` and `k_F`.**  `k_w` is the k̂ of the importance weights.  It
detects a weight tail that smoothing cannot fix.  `k_F` is the k̂ of
the integrand `w_s p(y | θ_s)`.  It detects a heavy integrand tail
when the weights look clean.  The likelihood is bounded (discrete
families) or nearly bounded (continuous families), so `k_w` sets the
variance of the MM estimate.  `k_F` can be above 0.7 without a larger
error.  In loobench:

- the `psis_mm` flag reads `k_w` on the folds where MM ran;
- no PSIS + MM rule reads `k_F`; it is a supporting diagnostic;
- the post-MM check of `brute_mm` reads `k_F` (`≤ 0.7`, §7.2);
- `k_<id>` of an MM method is `max(k_w, k_F)` where MM ran.

**`k_brute`.**  The k̂ of the raw held-out likelihood.  It is one
input of the moment-matching trigger (§7.2).  The likelihood is bounded, so a large
`k_brute` alone does not mean infinite variance.  The
truncated-GPD fit of §10.2 uses the bound.  On a conditional LOGO fold
the per-draw group likelihood has a very wide spread, because every
observation of the group shares the group-effect draws.  `k_brute` then
grows in proportion to the spread of the group log-likelihood over the
draws, and it can be far above 1.  Read such a value as "above 1", not
as a number.

`k_brute` is fitted on `exp(ll − max ll)` minus its value at the tail
threshold, computed from the log values with `expm1`.  The GPD fit uses
only the exceedances, so the shift does not change k̂.  A held-out
likelihood near its bound 1 (log-likelihood above about −1e−16, for
example a Bernoulli observation with a linear predictor above 37 in
absolute value) is 1 in double precision.  The plain values then have
ties in the tail, and the fit gives `NA` or a wrong k̂.  The shifted
values keep the differences.

### 10.2 Truncated-GPD MCSE and Jensen bias of brute force

The estimand `log mean_s exp(ll_s)` has a downward Jensen bias at
finite S.  When the summand `x_s = exp(ll_s)` has a heavy right tail,
the sample variance underestimates the true variance.  The
truncated-GPD construction replaces the tail of the sample by a fitted
generalized Pareto distribution (GPD), truncated at a finite point
(Vehtari et al. 2024).

**Algorithm** (`truncgpd_mcse()`; fewer than 50 finite draws give
`NA`):

1. Stabilize: `x = exp(ll − max ll)`.  Every difference from the
   threshold `u` (the exceedances, `T` and the bulk deviations of step
   4) comes from the log values with `expm1` (§10.1, `k_brute`), so
   that ties of `x` at 1 do not remove it.
2. Tail size `M = max(5, min(⌊0.2 S⌋, ⌊3 √S⌋))`.  Threshold `u` = the
   `(S − M)`-th order statistic.  Fit a GPD (`loo::gpdfit()`, with its
   weakly informative prior) to the `M` exceedances: shape `k̂`, scale
   `σ`.
3. Truncate in the standardized Pareto coordinate
   `τ = 1 + k̂ Y / σ` at `τ_eff = min(τ_phys, τ_M)`, with
   `τ_phys = 1 + k̂ T / σ` and `T = p_max / scale − u`.  `τ_M` is the
   finite-sample bound: the 0.95 quantile of the largest of the `M`
   tail draws on the standardized Pareto scale,
   `τ_M = (1 − 0.95^(1/M))^(−k̂) ≈ (19.5 M)^k̂` (`3685^k̂` at
   `S = 4000`, `M = 189`).  Special cases: `k̂ < 0`
   (bounded tail) uses the untruncated GPD moments; `|k̂| < 1e-3` uses
   the exponential limit.
4. Combine the empirical bulk (the `S − M` smallest values) and the
   truncated tail into a mixture mean `μ` and variance `v`.
5. `mcse = sqrt(v / (S relESS)) / μ` and `bias = −mcse² / 2`.

**relESS.**  The relative effective sample size of the summand:
`relESS = ESS_basic(L) / S`, clipped to `[1e-3, 1]`, with `L` the
influence series of the estimate (§1.4) as an iterations × chains
matrix.  For a plain mean `L` is linear in the likelihood values, so
relESS is their relative by-chain ESS.  For the post-MM summand of
`brute_mm` `L` is the influence series of the weighted estimate; after
the iwmm split step, relESS is the `c2 / v` of the halves (§1.4).  A
chain count that does not divide `S` gives one chain.  relESS divides
the draw count only in the variance: `M`, `τ_M` and the higher-order
Jensen fields use `S`.  The argument `r_eff` of `truncgpd_mcse()`
applies it (default 1).  The column `rel_ess_truncgpd_<id>` holds
relESS, so `rel_ess = (mcse_sdiv / mcse)²`; it is `NA` in the post-MM
column of a fold where MM did not run.

**`_sdiv` columns.**  Every brute-force truncated-GPD MCSE and bias
column has an `_sdiv` variant with the divisor `S`:
`mcse_sdiv = mcse · sqrt(relESS)`, `bias_sdiv = bias · relESS`
(`mcse_truncgpd_brute_hybrid_sdiv`, `bias_jensen_truncgpd_brute_sdiv`,
..., for `brute`, `brute_mmraw`, `brute_int_<m>`, `brute_int_la_isc`
and `brute_marg`).  The estimator fits the GPD once at `relESS = 1`
and rescales, so the `_sdiv` values are those of a fit with the
divisor `S`.  The PSIS predictor (§10.4) is not affected.

Where `τ_eff²` is above the largest double (`k̂` above about 43 at
`S = 4000`), the tail moments are computed on the log scale, in units
of `c = (σ / k̂) τ_eff`.  `mcse` and `bias` are ratios of one degree in
the summand, so the unit divides out and both stay finite where their
own value is representable; the reported `τ_eff` is `Inf` where `τ_M` is above the
largest double (`k̂` above about 86.4 at `S = 4000`).  `truncation_source`
names the bound that sets `τ_eff`: `physical (p_max informative)`,
`tau_M (p_max too loose)`, `tau_M (no physical bound)`,
`tau_M (tau_phys not usable)`, `exponential_limit` or
`none (bounded tail)`.  A bound below the largest draw changes the
source; see "A bound below the largest fold draw" below.

**Other cap rules.**  The argument `caps` of `truncgpd_mcse()` adds
the outputs for other finite-sample caps, from the same GPD fit and
the same bounds.  A rule `q<digits>` caps `τ` at the quantile
`q = 0.<digits>` of the largest of the `M` tail draws,
`(1 − q^(1/M))^(−k̂)`; `q95` is the cap `τ_M` of the main fields.  The
rule `s_pow_k` caps at `S^k̂`.  `S^k̂` is the quantile `(1 − 1/S)^M` (about `1 − M/S`) of the same
largest value, so its level changes with `S` (91 % at `S = 1000`,
95.4 % at 4000, 97.7 % at 16000).  Each rule adds eight fields with
the suffix `_<rule>` (`mcse_truncgpd_q95`,
`bias_jensen_truncgpd_hybrid_q95`, ...), and its `truncation_source`
names the rule (`S^k (...)`, `q90 (...)`).

The GPD fit must run on the raw summand.  Pareto smoothing replaces
the top order statistics by their expected values and biases `k̂`
down.

**Upper bound `p_max`.**  Two bounds share one GPD fit:

- *Physical bound* (`*_truncgpd_brute`): the family-specific
  upper bound of `p(y_i | θ)`, multiplied over the fold's observations.

  | family | bound of one observation |
  |---|---|
  | bernoulli, binomial, beta_binomial, cumulative | 1 |
  | poisson, negbinomial | `dpois(y_i, y_i)`; 1 at `y_i = 0` |
  | gaussian, student | `(σ_min √(2π))^−1`; `σ_min` = 5 % quantile of the residual SD draws |
  | other | `Inf` (only the `τ_M` cap applies) |

  A cell with the field `p_max` (a function of one response value)
  uses `prod_i p_max(y_i)` instead of the table.  A brms cell on the
  generated-quantities log-likelihood path without `p_max` has no
  physical bound (`Inf`).

- *Hybrid bound* (`*_truncgpd_brute_hybrid`):
  `min(physical bound, max_s exp(ll_full[s]))`.  `ll_full` is the
  held-out log-likelihood at the full-fit draws (LOGO: the group sum).
  The full posterior includes `y_i`, so its draws place more density
  at `y_i` than the fold posterior on high-leverage folds.  The hybrid
  bound is therefore tighter and still an upper bound in that regime.
  The audit and the moment-matching trigger use the hybrid pair.

**A bound below the largest fold draw.**  The rules below apply when
the log gap between the largest draw `l_max` and the bound is above
`1e-12 max(1, |l_max|)`; a smaller gap is the bound itself in double
precision.  `truncgpd_mcse()` uses these rules:

| bound | the branch uses | reason in `truncation_source` |
|---|---|---|
| hard physical | the largest draw | `hard bound below draw` |
| soft physical | no bound: the cap `τ_M` | `soft bound below draw` |
| hybrid | the bound of the physical branch | `hybrid bound below draw` |

- Hard bounds are the family table and the cell's own `p_max`.  Near
  the bound, rounding of the log-likelihood can put a draw above a hard
  bound.  `LB_HARD_BOUND_TOL_LOG` (1e-8 nat) separates the two reasons:
  up to it, `hard bound below draw`; above it, `hard bound violated`.
  A violated bound points to a wrong bound or a wrong log-likelihood;
  `.lb_bf_vector_stats()` writes a log line for it.
- Soft bounds are the gaussian and student bounds, which the adapter
  marks (`p_max_soft`).  A soft bound below the draw is also left out
  of the hybrid bound, which is then the full-data bound alone.
- The reason replaces `p_max informative` (`largest draw (<reason>)`)
  or `no physical bound` (`tau_M (<reason>)`), and is appended after
  `; ` to the other sources.  The cap `τ_M` applies in every case, so
  `τ_eff` can be below the largest draw.

**What the predictor is good for.**  The hybrid bias predictor has the
correct sign and ranks the folds correctly.  Its magnitude is too
small at extreme `k̂`.  The bound argument can fail when `k̂` is large
and the model is rigid.  The full posterior then places almost no
density near an outlying `y_i`, and the fold posterior places more.
Do not use the predictor as a validated magnitude when `k̂` exceeds
about 1.  The dangerous-fold rule of §7.1 and the moment-matching
trigger still flag such
folds.

**Post-MM summand.**  `brute_mm` applies the same fit to the
post-MM summand `w_s p(y | θ'_s)` with no upper bound (`p_max = Inf`),
because the weight has no bound.

### 10.3 Bias as a function of S

The bias of `log mean_s p(y | θ_s)` is a Jensen bias.  Its decay with
S depends on the tail of the summand:

| regime | bias scales as | ratio of bias for 4 × S |
|---|---|---|
| finite variance (`k < 0.5`) | `1/S` | 0.25 |
| GPD tail, `0.5 < k < 1` | `S^(1 − 1/k)` | `4^(1 − 1/k)` |
| `k ≥ 1` | no decay under the GPD model | 1 |
| bias not resolved (noise only) | `1/√S` | 0.5 |

A ratio near 0.5 for a mean error therefore means that the bias is
not resolved, not that it decays.  The brute-force summand is bounded,
so every fold returns to `1/S` decay at a sufficiently large S.  The
practical question is the rate at the S that a user can afford.

Measured on nine LOO cells, 100 reps at S = 4000 and at S = 16000,
against a reference at S = 16000:

- Folds with truncated-GPD `k̂ ≥ ~1.4` keep 50 % to 93 % of their bias
  when the draws increase 4 times (median 67 %).  More draws do not fix
  such a fold at an affordable S.  Use moment matching or a refit
  method instead.
- Folds with `0.7 ≤ k̂ < 1` lose 46 % to 87 % of their bias.  This is
  faster than the GPD rate `4^(1 − 1/k)`.
- Light-tail cells follow `1/S` at the cell total (ratios 0.24 and
  0.20).
- `k̂` alone is not sufficient.  A fold with a large `k̂` and a small
  bias decays as `1/S`.  Read `k̂` together with the hybrid bias
  predictor.

**Property of the predictor.**  At `k̂ > 1` the truncated-GPD bias
predictor depends on the truncation points, and both grow with S.
The cap `τ_M ≈ (19.5 M)^k̂` grows with the tail length `M`
(`M = ⌊3 √S⌋` above `S = 225`), so more slowly than `S^k̂`.  `τ_M` is
above `S^k̂` for S below about 3400 and below it for a larger S.  The
hybrid `p_max` is a maximum over S full-fit draws, so it grows too.
For `k̂ > 0.5` the truncated-GPD variance grows with the truncation
point.  roaches_p, brute force, 100 reps at S = 1000, 4000 and 16000:
the realized bias is −22.7, −17.1 and −13.4 nat.  The cell-total
prediction with `τ_M` is −24.9, −20.2 and −16.5 nat, so it falls with
S as the realized bias does.  With `S^k̂` it is −13.8, −21.9 and −35.6
nat.  At `k̂ > 1`, use the predictor as a flag for the S at which the
method computed it.  Do not extrapolate it to another S.

### 10.4 Truncated-GPD bias predictor of PSIS

`bias_jensen_truncgpd_<id>` of `psis`, `psis_int_{an,la,qu}`,
`psis_int_la_isc` and `psis_marg` applies §10.2 to the raw importance
ratios `r_s = exp(−ll_fold[s])`, with `p_max = Inf` (only the `τ_M`
cap).  The PSIS estimate is `−log mean(r)`, so its Jensen bias is
upward:

    bias = + mcse_tg² / (2 r_eff)

`mcse_tg` is the truncated-GPD MCSE of the ratios.  `r_eff` is the
per-fold influence `r_eff` of `mcse_<id>` (§3.1, §1.4): the
`ESS_basic / S` of the influence series of the PSIS weights, clamped
to `[1e-3, 1]`.  The variant `reff = "lik"` of
`psis_truncgpd_bias()` uses `ESS_mean(exp(ll − max ll)) / S` instead;
no column holds it.  The cell-total predictor is the sum over folds.  On cells with many
`k_psis > 0.7` folds the predictor is much too small, so the flag
`k_psis > 0.7` stays necessary.

### 10.5 Bridge diagnostics

- `mcse_cvbridge` (§6): the main check of a bridge estimate.
  Below 0.3 the MCSE is calibrated.  Above about 0.3 the variance
  estimate saturates, and the formula underestimates the error.
- `gap_cvbridge`: the cross-density gap in nats.  It measures the
  overlap of the two posteriors.  Above 50 the plain bridge can be
  biased even at a small MCSE.  Above 500 the method returns `NA`.
- `dcheck_ratio_<id>`: the ratio of the sample derivative of the
  fixed-point equation to its expected value (§6).  Near 1 when the
  two draw sets come from the two densities of the bridge ratio.  The
  fold MCSE is the expected-derivative MCSE divided by it.  NA or a
  value that is not positive gives an NA fold MCSE.
- Bridge trust rule: a fold is suspect when the plain value is
  not finite, OR its MCSE is not finite (this includes a fold without a
  `d_check` MCSE), OR `mcse_cvbridge ≥ 0.3`, OR `gap_cvbridge > 50`.
  The audit also flags a fold whose `dcheck_ratio_cvbridge` is NA or
  not positive; per-rep files without the column skip that term.  The rule is the
  flag of `cvbridge` and the rescue rule of `cvbridge_mm` (§11.1).
  Pareto k̂ values of the bridge terms are not part of the rule.
- Limit: the rule cannot detect an MCMC fit that stays in a wrong
  minor mode.  Both diagnostics can then look normal.

### 10.6 MixIS diagnostics

- `k_<id>_common` (per rep): the k̂ of the common weights
  `u_s = exp(−(l_common_s − min l_common))`.  The shift does not change
  `k̂`.  A value above 0.7 warns that the common-term weights have a
  heavy tail.
- `k_<id>` (per fold): the k̂ of `v[, i]`.  The `v` weights lie on
  the simplex, so their variance is always finite.  This k̂ measures
  the position of the fold relative to saturation, not a tail index.
  It is a supporting diagnostic.  It stays in the flag
  `max(k_<id>, k_<id>_common) > 0.7`.
- `mcse_<id>_total` (per rep): the joint cell-total MCSE.  The
  cell total is `Σ_i elpd_i = N log mean(u) − Σ_i log mean(v_i)` (plus
  the constant `Σ_i log α_i`), with N the number of folds.  Its
  per-draw influence is

      φ[s] = N (u_s − ū)/ū − Σ_i (v_{s,i} − v̄_i)/v̄_i

  and `mcse_total = sqrt(var(φ) / ESS(φ))`.  The RSS of the per-fold
  MCSEs drops the positive covariance from the shared `u` term.  It
  understates the cross-rep SD by up to 3 times (3.4 against 9.7 nat
  on one measured cell).
- `bias_jensen_<id>` (per fold): the plug-in term of `v[, i]` plus
  the common term:

      plug_in_i = mc_i² / 2,   mc_i = sd(v_i) / (√ESS(v_i) mean(v_i))
      common    = −mc_u² / 2,  mc_u = sd(u) / (√ESS(u) mean(u))
      bias_i    = plug_in_i + common

  The cell-total predictor is the sum over folds, so it contains
  `n_folds × common`.
- Degenerate mixture: a rep with `max |l_common| > 1e10` has
  `NA` in every column.  The flag counts a fold with both k̂ values
  `NA` as flagged.
- ESS of the mixture fit: the MixIS diagnostics do not replace
  the MCMC diagnostics of the mixture fit.  Check them separately.

### 10.7 Cell-total MCSE

Each fold has its own MCSE.  The RSS `sqrt(Σ_i mcse_i²)` is the
cell-total MCSE only when the per-fold errors are independent.  They
are not independent when the folds share one set of draws.

**IJ total of the PSIS family** (`mcse_<id>_ij`; Giordano et al.
2019).  `psis`, `psis_int_{an,la,qu}` and `psis_int_la_isc` reweight
one full fit for all folds, so their per-fold errors are positively
correlated.  With normalized PSIS
weights `w_{i,s}`, the influence of draw `s` on fold `i` is

    L[i, s] = w_{i,s} (exp(ll[s, i] − elpd_i) − 1),   Σ_s L[i, s] = 0
    ψ_s     = Σ_i L[i, s]
    mcse_ij = sqrt(Σ_s ψ_s² / r_eff_ψ),   r_eff_ψ = ESS_basic(ψ) / S

The influences add per draw before squaring, so the covariance between
folds stays in the total.  `ESS_basic(ψ)` uses the chains: `ψ` is an
iterations × chains matrix of the chain-major draws, and the bridge
terms `r_eff_ψ` and `r_eff_i` below use the same ESS.  A chain count
that does not divide `S` makes the ESS not available.  If the ESS is not
available, the result is
`sqrt(Σ_s ψ_s²)`; on any failure it is `NA`.  The RSS understates the
realized cross-rep SD by 1.4 to 2 times (median `mcse/sd` 0.65,
against 0.93 for the IJ).  The IJ is a variance estimate only.  The
Jensen bias predictor is additive over folds and keeps its per-fold
sum.

**IJ total of the CV bridge** (`cvbridge`, `cvbridge_mmall`,
`cvbridge_int_<m>`, with `ij_mcse = TRUE`).  For `cvbridge_int_<m>`, a
draw left out of a side (§8.14) has the term 0 at its index in `L1` or
`L2`.  The implicit-function theorem at the fixed point of
the bridge iteration gives a per-draw influence on each side: `L2` on
the full-fit draws (shared by all folds) and `L1` on the fold-refit
draws.  Then

    ψ_s     = Σ_i L2[i, s]
    mcse_ij = sqrt(Σ_s ψ_s² / r_eff_ψ + Σ_i Σ_s L1[i, s]² / r_eff_i)

The fold refits have independent chains, so the refit side adds no
covariance.  A fold contributes a length-S vector, not a scalar.  The
worker therefore runs every fold of the rep in one task and writes the
total to the IJ sidecar of the rep.  It refuses a partial total: if a
fold is missing, the total is `NA`.

The variant column `mcse_<id>_ijfold` is the IJ total of a cell with
fold `i` only:

    mcse_ijfold_i = sqrt(Σ_s L2[i, s]² / r_eff(L2_i) + Σ_s L1[i, s]² / r_eff_i)

It is computed on every fold, also with `ij_mcse = FALSE`.  It is `NA`
when the influence is not available (a side underflows on the linear
scale).  The RSS of this column over folds is not `mcse_ij`: it leaves
out the cross-fold covariance of the shared side.

**IJ total of PSIS with moment matching** (`psis_mm` and
`psis_mm_int_{an,la,qu,la_isc}`, with `ij_mcse = TRUE`).  The folds
share the full fit as in the PSIS family, so the form is that of
`mcse_ij` above.  The integrated methods use the integrated fold
log-likelihood in place of `ll`.  For `psis_mm_int_la_isc`, `ll` is
the ISC-corrected fold log-likelihood.  A fold where MM ran uses the
per-group ISC pass from which MM starts; the other folds use the full
ISC pass.  Row `s` stays draw `s` in both passes.  The influence
`L[i, s]` of a fold where MM did not run is the PSIS influence.  On a
fold where MM ran, it is the same form with the post-MM weights and
the fold log-likelihood at the draws behind these weights.  Row `s`
stays with draw `s` of the full fit: after the split step, rows
`1..S/2` are the transformed draws `T(θ_s)` and the other rows are
`θ_s`.  The influence treats the transformation as fixed, although MM
fits it on the same draws.

- No fold of the rep ends with the split step: `mcse_ij = sqrt(Σ_s ψ_s²
  / r_eff_ψ)`.
- At least one fold ends with the split step: the variance of `ψ` is
  the sum over the two halves of the draws, each with its own relESS,
  as for the fold MCSE after the split step (§1.4).  The relESS of a
  half is clipped to `[1e-3, 1]`; the first form does not clip.  A
  chain count that does not divide `S` gives one chain.  A variance
  that is not finite or not positive gives no total.

The worker writes the total to the IJ sidecar of the rep, as for the
CV bridge.  The audit reads it there (AUDIT.md §2.4).  A rep without
a complete record of the method takes the RSS.

**Joint total of MixIS** (`mcse_<id>_total`): §10.6.

**Other methods.**  The cell total is the RSS of the per-fold MCSEs.
For the brute-force family the per-fold value is the truncated-GPD
MCSE (§7).

**Rule.**  Read a per-rep scalar column (`*_ij`, `*_total`) once per
rep.  A quadrature sum over folds inflates it by `sqrt(n_folds)`.

## 11. Composite rules

Each rule prefers the applied flag that the worker wrote.  If the
frame has no flag, the assembly step derives the decision from the
stored diagnostics with the registry thresholds.

### 11.1 `cvbridge_mm`

- Rule: the bridge trust rule of §10.5, evaluated on the plain
  component: the plain value or its MCSE is not finite, OR
  `mcse_cvbridge ≥ mcse_gate`, OR `gap_cvbridge > gap_wide`, with
  `mcse_gate = 0.3` and
  `gap_wide = 50` (the `cvbridge` config).
- The worker writes the decision as `mm_cvbridge_mmall_applied`.
- `NA` flag: rescue component.  A non-finite plain value always takes
  the rescue component.
- Fallback without the flag: the same rule on `elpd_cvbridge`,
  `mcse_cvbridge`, `gap_cvbridge` and, when present,
  `dcheck_ratio_cvbridge`.
- `compose_hybrids()` writes `elpd_cvbridge_mm` and
  `mm_cvbridge_mm_applied`.

### 11.2 Rescue inside an estimator

Two estimators apply a rescue rule inside the estimator, not at
assembly:

- `brute_mm` (§7.2) applies the moment-matching trigger and the
  post-MM check on each fold
  and writes the decision as `mm_brute_mm_applied`.
- `cvbridge_marg` (§8.12) uses the bridge trust rule with its own
  config.  Its default config turns the rescue off.

## 12. References

- Cranley, R. and Patterson, T. N. L. (1976).  Randomization of number
  theoretic methods for multiple integration.  *SIAM Journal on
  Numerical Analysis*, 13(6), 904–914.
- Giordano, R., Stephenson, W., Liu, R., Jordan, M. I. and
  Broderick, T. (2019).  A Swiss army infinitesimal jackknife.
  *Proceedings of the 22nd International Conference on Artificial
  Intelligence and Statistics (AISTATS)*, PMLR 89, 1139–1147.
- Gronau, Q. F., Sarafoglou, A., Matzke, D., Ly, A., Boehm, U.,
  Marsman, M., Leslie, D. S., Forster, J. J., Wagenmakers, E.-J. and
  Steingroever, H. (2017).  A tutorial on bridge sampling.  *Journal
  of Mathematical Psychology*, 81, 80–97.
- Meng, X.-L. and Wong, W. H. (1996).  Simulating ratios of
  normalizing constants via a simple identity: a theoretical
  exploration.  *Statistica Sinica*, 6, 831–860.
- Paananen, T., Piironen, J., Bürkner, P.-C. and Vehtari, A. (2021).
  Implicitly adaptive importance sampling.  *Statistics and
  Computing*, 31, 16.
- Seyboldt, A., Carlson, C. and Carpenter, B. (2026).
  Preconditioning Hamiltonian Monte Carlo by minimizing Fisher
  divergence.  arXiv:2603.18845.
- Silva, L. A. and Zanella, G. (2024).  Robust leave-one-out
  cross-validation for high-dimensional Bayesian models.  *Journal of
  the American Statistical Association*, 119(547), 2369–2381.
- Vehtari, A., Gelman, A. and Gabry, J. (2017).  Practical Bayesian
  model evaluation using leave-one-out cross-validation and WAIC.
  *Statistics and Computing*, 27(5), 1413–1432.
- Vehtari, A., Simpson, D., Gelman, A., Yao, Y. and Gabry, J. (2024).
  Pareto smoothed importance sampling.  *Journal of Machine Learning
  Research*, 25(72), 1–58.
