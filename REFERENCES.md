# loobench references

Last updated: 2026-11-30

This document says which estimator is the reference of each cell, at
which number of posterior draws S, and how accurate each reference is.
The code defines the policy: the `reference` field
of each entry in `MODEL_REGISTRY` (`R/registry_models.R`), the method
entries in `METHOD_REGISTRY` (`R/registry_methods.R`), and
`reference_per_fold()` and `reference_drift()` in `R/audit.R`.  The
numbers in §6 come from the current audit table and drift table.

## TL;DR

1. A reference is a slow, accurate estimator of the elpd of each fold.
   The audit scores every method against it.  A reference is never
   the brute-force estimator.  → §1
2. The default reference is `cvbridge_mm`.  Per fold, it is the plain
   CV bridge.  The mean-moment-matched bridge replaces it when the
   plain bridge fails, has MCSE ≥ 0.3, or has a cross-density gap
   above 50 nat.  → §2
3. 18 cells use `cvbridge_mm`.  Six cells have a different reference,
   and the three `verbagg_m*_group` cells have none.  → §3
4. The exceptions are `roaches` (PSIS-LOO on a marginal model),
   `roaches_p` and `phase3` (plain bridge), `phase2a`
   (moment-matched bridge on every fold) and the two pupil cells
   (bridges on the marginal model).
   → §4
5. References run at S = 16000; methods run at S = 4000.  → §5
6. At S = 16000, the standard error of every cell-total reference is
   at most 0.062 nat.  No cell shows a finite-S bias in the drift
   check.  → §6
7. Score each cell on 100 reps.  Every S = 16000 reference has 100
   reps; the S = 4000 drift arms of `verbagg_group` and
   `lsat_data-lsat_model` have 20.  → §7

## Contents

1. What a reference is
2. The composite bridge reference `cvbridge_mm`
3. Reference per cell
4. Per-cell exceptions
5. Canonical S
6. Reference accuracy
7. Rep-set rule
8. Literature

## 1. What a reference is

A cell is one model with one data set.  A fold leaves out one
observation (LOO) or one group (LOGO).  The target of each fold is
the log predictive density of the held-out data,
`elpd_f = log p(y_f | y_-f)`.  The cell total is the sum over folds.

The true `elpd_f` is not known.  Each cell therefore has one
reference estimator.  It is slower than the methods under test, but
its error is small and measurable.  The audit measures the error of
each method as the difference from the reference.

The audit forms the reference as follows (`?reference_per_fold`):

1. For a composite reference (`cvbridge_mm`), compose the value per fold
   and per rep first.
2. Per fold, take the mean of the finite reference values over the
   reps: `elpd_ref_bar[f]`.
3. The reference cell total is the sum of `elpd_ref_bar[f]` over the
   folds.  It is NA when a fold has no finite value in any rep.
4. Per rep, sum the reference over the folds.  Keep only the reps
   where every fold is finite.
5. `ref_sd` is the cross-rep sd of these per-rep totals.
   `ref_n_reps` is their count.  The reference standard error is
   `SE = ref_sd / sqrt(ref_n_reps)`.

The audit compares each method with the mean over reps (step 2), not
with the reference of the same rep.  The `ref` column of the audit
table names the reference as `<method id>@S<S>`.

Brute force is never a reference.  The method `brute`
refits the model without the fold and computes
`log mean_s p(y_f | theta_s)` over the refit draws.  The log of a
Monte Carlo mean is biased low at finite S.  On a high-leverage fold,
the per-draw likelihood has a heavy right tail (Pareto k̂ > 0.7;
Vehtari et al. 2024), and the bias becomes large.  Example from the
audit table at S = 4000: `brute` is 47.3 nat below the
reference on `pupil_group` and 48.1 nat below it on
`pupil_sigma_group`.  The audit scores `brute` only as a method.

## 2. The composite bridge reference `cvbridge_mm`

### 2.1 The plain CV bridge, `cvbridge`

`cvbridge` estimates `elpd_f` with bridge sampling between two real
posteriors (Meng and Wong 1996; Gronau et al. 2017).  The proposal is
the full-data posterior.  The target is the fold posterior, from a
fold refit.  The ratio of their normalizing constants is
`p(y_f | y_-f)`, so `elpd_f` is the log of that ratio.

The method evaluates the log density of both models at both draw
sets.  It then solves the Meng-Wong fixed-point equation for the
ratio.  The weights of the two sides are their effective sample size
(ESS) shares.  The MCSE uses the ESS of both sides.

The method also reports the cross-density gap,
`gap = |median(l1) - median(l2)|`.  Here `l1` is the log density
ratio (fold over full) at the fold draws, and `l2` is the same ratio
at the full-data draws.  A large gap means that the two posteriors
overlap little.  The gap is in nat; it is not a Pareto k̂.

| gap (nat)  | tier       | effect                                         |
|------------|------------|------------------------------------------------|
| ≤ 50       | `ok`       | none                                           |
| > 50       | `wide`     | possible bias at low MCSE; the fold is suspect |
| > 500      | `disjoint` | almost no overlap; the fold is suspect         |

The iteration is on the log scale, so no term overflows at any gap.
At a disjoint gap the iteration usually does not converge, and a run
that does not converge gives NA.  A value at a gap above 50 nat is not
trusted: the selector rule of §2.3 treats the fold as suspect.

### 2.2 The rescue component, `cvbridge_mmall`

`cvbridge_mmall` is the same bridge after a mean shift of the
draws, on every fold.  Let `delta` be the fold-posterior mean minus
the full-data posterior mean, in the unconstrained space.  The method
moves the full-data draws by `+delta` and the fold draws by `-delta`.  A
translation has a unit Jacobian, so no correction is necessary.  The
shift is the first-moment case of moment matching (Paananen et al.
2021).  It increases the overlap when the fold posterior has moved
away from the full-data posterior.

### 2.3 The selector rule

`cvbridge_mm` is a composite.  The audit forms it per fold and per rep
from the two components:

```
suspect = !is.finite(elpd_cvbridge) OR !is.finite(mcse_cvbridge)
          OR mcse_cvbridge >= 0.3 OR gap_cvbridge > 50
          OR NOT (is.finite(dcheck_ratio_cvbridge)
                  AND dcheck_ratio_cvbridge > 0)   [when the column exists]
cvbridge_mm = if (suspect) elpd_cvbridge_mmall else elpd_cvbridge
```

- The rule reads only the plain component.  It says whether the plain
  bridge is trustworthy on that fold.
- A plain bridge with a wide or disjoint gap (> 50) is suspect, so
  the rescue component replaces it.
- The fold is NA only when the rescue component also fails, for
  example when its iteration does not converge or a log-ratio is not
  finite.
- The rule does not use a Pareto k̂ diagnostic of the bridge tails.
- The column `mm_cvbridge_mmall_applied` records the decision for
  each fold.  The audit can therefore apply other thresholds without
  a new sweep.

The plain bridge is the default because it is the simpler estimator
and its diagnostics detect most failures.  The composite uses the
rescue component only on folds where those diagnostics fail.  §4
lists the cells where this rule is not suitable.

## 3. Reference per cell

The registry sets each reference with `ref_entry(method, S = 16000)`.
`reference = NULL` means that the cell has no reference.

| cell                   | class | fold | reference        | S     |
|------------------------|-------|------|------------------|-------|
| `sleep`                | brms  | loo  | `cvbridge_mm`    | 16000 |
| `sleep_t`              | brms  | loo  | `cvbridge_mm`    | 16000 |
| `nabiximols`           | brms  | loo  | `cvbridge_mm`    | 16000 |
| `voice`                | brms  | loo  | `cvbridge_mm`    | 16000 |
| `roaches`              | brms  | loo  | `psis_marg`      | 16000 |
| `roaches_nb`           | brms  | loo  | `cvbridge_mm`    | 16000 |
| `roaches_p`            | brms  | loo  | `cvbridge`       | 16000 |
| `student_r2d2`         | brms  | loo  | `cvbridge_mm`    | 16000 |
| `sleep_group`          | brms  | logo | `cvbridge_mm`    | 16000 |
| `sleep_t_group`        | brms  | logo | `cvbridge_mm`    | 16000 |
| `nabiximols_group`     | brms  | logo | `cvbridge_mm`    | 16000 |
| `verbagg_group`        | brms  | logo | `cvbridge_mm`    | 16000 |
| `verbagg_m1_group`     | brms  | logo | none             | -     |
| `verbagg_m2_group`     | brms  | logo | none             | -     |
| `verbagg_m3_group`     | brms  | logo | none             | -     |
| `gcse_n_group`         | brms  | logo | `cvbridge_mm`    | 16000 |
| `gcse_bb_group`        | brms  | logo | `cvbridge_mm`    | 16000 |
| `bangladesh_group`     | brms  | logo | `cvbridge_mm`    | 16000 |
| `pupil_group`          | brms  | logo | `mlbridge_marg`  | 16000 |
| `pupil_sigma_group`    | brms  | logo | `cvbridge_marg`  | 16000 |
| `Mh_data-Mh_model`     | stan  | loo  | `cvbridge_mm`    | 16000 |
| `Mtbh_data-Mtbh_model` | stan  | loo  | `cvbridge_mm`    | 16000 |
| `Mth_data-Mth_model`   | stan  | loo  | `cvbridge_mm`    | 16000 |
| `lsat_data-lsat_model` | stan  | loo  | `cvbridge_mm`    | 16000 |
| `mcycle_gp-accel_gp`   | stan  | loo  | `cvbridge_mm`    | 16000 |
| `phase2a`              | stan  | loo  | `cvbridge_mmall` | 16000 |
| `phase3`               | stan  | loo  | `cvbridge`       | 16000 |

Counts: 27 cells; 18 `cvbridge_mm`; 2 `cvbridge`; 1 each of
`cvbridge_mmall`, `psis_marg`, `mlbridge_marg` and `cvbridge_marg`; 3
without a reference.

## 4. Per-cell exceptions

The numbers in this section come from the audit table at method
S = 4000, scored against the S = 16000 reference, 100 reps, unless
the text says otherwise.

### 4.1 `roaches`: PSIS-LOO on a marginal model (`psis_marg`)

The `roaches` model is a Poisson regression with one varying
intercept per observation.  For a LOO fold, the held-out
observation's own intercept has a much different distribution in the
full-data posterior than in the fold posterior.  The conditional
bridge has a known offset in its log-likelihood on this cell.  The
`cvbridge_mm` value is 1.74 nat below the `psis_marg` reference (sd 0.97).

`psis_marg` removes the per-observation intercept by integration.  The
cell's `marg` program is a marginal model.  It computes the integrated
log-likelihood of each observation with one-dimensional numerical
integration (`integrate_1d`, relative tolerance 1e-4).  It uses the
same design as the cell model: `sqrt(roach1)`, `treatment`, `senior`
and the log exposure offset.  PSIS-LOO on that log-likelihood gives
the fold values (Vehtari et al. 2017; Vehtari et al. 2024).  PSIS uses
`r_eff = 1`, and the method then corrects the MCSE for the ESS.

### 4.2 `roaches_p` and `phase3`: plain bridge (`cvbridge`)

On these two cells the rescue is not necessary, so the reference is
the plain component without the selector.

- `roaches_p`: the rescue fires on 0.09 % of folds.  It moves the
  reference by 0.005 nat.  At S = 4000 the plain component and the
  composite have almost the same mean: −0.078 and −0.080 nat from the
  reference.
- `phase3`: the selector fires on 0 of 6000 fold-reps (100 reps × 60
  folds).  At S = 4000 `cvbridge_mm` and `cvbridge` have the same audit
  row: both are −0.005 nat from the reference, with sd 0.129.

A plain reference also lets the drift check (§6.2) compare one
estimator at both S.  The cross-rep sd of a composite with rescues is
not comparable with the sd of the plain bridge.

### 4.3 `phase2a`: moment-matched bridge on every fold

`phase2a` is a Poisson regression on the roach data with a rescaled
`roach1` covariate (Paananen et al. 2021, experiment 2).  The cell is
designed to make brute force fail.  The plain bridge also fails: at
S = 4000 `cvbridge` is 52.1 nat below the reference (sd 6.67).  The
selector does not detect all failed folds.
`cvbridge_mm` has a small mean error (−0.04 nat) but a cross-rep sd of
0.55, against 0.13 for `cvbridge_mmall`.  The reference is therefore
`cvbridge_mmall` on every fold.  This is the only cell with that
reference.

### 4.4 `pupil_group`: marginal-likelihood bridge (`mlbridge_marg`)

`pupil_group` is a gaussian LOGO cell with 20 subjects, about 111
observations per subject, and the varying effect `(load | subj)`.
Each subject is a high-leverage group.  The conditional bridge is
cross-density disjoint on this cell: it is finite on only 1 or 2 of
the 20 folds.

`mlbridge_marg` works on the marginal model, where the subject-level
effects are integrated out analytically.  The method fits the
marginal model to all data and to the data without group g.  For each
fit, a bridge against a fitted normal proposal estimates the log
marginal likelihood (Gronau et al. 2017; Gronau et al. 2020); the
iteration is that of §2.1 (METHODS §8.11).  Each fold bridges the full
fit with its own proposal draws, so their errors do not add up over the
folds of a rep.  The fold value is the difference of the two log
marginal likelihoods.  The MCSE combines the MCSEs of the two
estimates in quadrature, because the two fits are independent.
The method does not need overlap between the full-data and the
leave-group-out posteriors: each posterior has its own proposal.

### 4.5 `pupil_sigma_group`: marginal bridge without rescue (`cvbridge_marg`)

`pupil_sigma_group` adds a varying effect on the residual scale,
`sigma ~ (1 | subj)`.  The marginal model integrates the mean effects
analytically, given log-sigma.  It integrates the log-sigma effect
with a mode-centered Gauss-Hermite rule with 15 nodes.

`cvbridge_marg` runs the Meng-Wong bridge of §2.1 directly between the
draws of the full-data and leave-group-out marginal posteriors.  It
has no fitted proposal.  The rescue of §2.3 is off on this cell: both
thresholds are `Inf`, so `mm_cvbridge_marg_applied` is FALSE on every
fold.  The mean-shift rescue on the marginal posterior is harmful
here: cross-rep sd 10.7 with the rescue, against 0.83 without it.

Two facts support this reference:

- It has the smallest cross-rep sd of the reference candidates on this
  cell (§6.1).  `mlbridge_marg`, with a fitted normal proposal, is
  about four times noisier on this cell.
- The independent brute-force method on the marginal model,
  `brute_marg`, agrees with it: +0.002 nat from the reference (sd 0.074).

### 4.6 `verbagg_m1_group`, `verbagg_m2_group`, `verbagg_m3_group`: none

These three cells form a nesting sequence of group-level structures
with uncorrelated varying effects (`M_1 = 3, 5, 12`).  Their purpose
is to measure the size of the importance-sampling correction of the
Laplace approximation: `psis_int_la` against `psis_int_la_isc`.  They
support only `psis`, `psis_int_la` and `psis_int_la_isc`.  The
audit skips them and prints the reason.

## 5. Canonical S

References run at S = 16000 post-warmup draws (4 chains × 4000).
Methods run at S = 4000 (4 chains × 1000).  The warmup is 1000 draws
per chain in both cases.  Each audit row is therefore "method at
S = 4000 against reference at S = 16000".

Reasons:

- Every method error contains the reference error.  The reference
  must therefore be the most accurate quantity in the audit.  Four
  times more draws halve the Monte Carlo sd (`sqrt(4) = 2`).
- One reference sweep per cell serves every method.  A method sweep
  at S = 4000 costs about one quarter of the same sweep at S = 16000.
- The drift check (§6.2) needs the reference estimator at two S.  The
  S = 4000 arm of the reference method supplies the second S.

The audit reads the S = 16000 arm of the reference.  When that arm is
absent, it uses the method arm and records `@S4000` in the `ref`
column.  A same-S reference is therefore always visible.

At method S = 4000, the audit scores the reference method itself (and
the components of a composite reference) against the S = 16000
reference.  These rows show the finite-S error of the reference
estimator.  At S = 16000 the audit omits them, because at that S it
would score the reference against itself.

## 6. Reference accuracy

### 6.1 Standard error of the cell-total reference

`sd` is `ref_sd` of §1, the cross-rep sd of the per-rep cell-total
reference at S = 16000.  `n` is the number of complete reps.
`SE = sd / sqrt(n)` is the precision of the reference cell total.
All values in nat.

| cell                   | reference        | S     | sd    | n   | SE     |
|------------------------|------------------|-------|-------|-----|--------|
| `sleep`                | `cvbridge_mm`    | 16000 | 0.061 | 100 | 0.0061 |
| `sleep_t`              | `cvbridge_mm`    | 16000 | 0.055 | 100 | 0.0055 |
| `nabiximols`           | `cvbridge_mm`    | 16000 | 0.089 | 100 | 0.0089 |
| `voice`                | `cvbridge_mm`    | 16000 | 0.089 | 100 | 0.0089 |
| `roaches`              | `psis_marg`      | 16000 | 0.131 | 100 | 0.0131 |
| `roaches_nb`           | `cvbridge_mm`    | 16000 | 0.023 | 100 | 0.0023 |
| `roaches_p`            | `cvbridge`       | 16000 | 0.508 | 100 | 0.0508 |
| `student_r2d2`         | `cvbridge_mm`    | 16000 | 0.025 | 100 | 0.0025 |
| `sleep_group`          | `cvbridge_mm`    | 16000 | 0.138 | 100 | 0.0138 |
| `sleep_t_group`        | `cvbridge_mm`    | 16000 | 0.168 | 100 | 0.0168 |
| `nabiximols_group`     | `cvbridge_mm`    | 16000 | 0.168 | 100 | 0.0168 |
| `verbagg_group`        | `cvbridge_mm`    | 16000 | 0.611 | 100 | 0.0611 |
| `gcse_n_group`         | `cvbridge_mm`    | 16000 | 0.168 | 100 | 0.0168 |
| `gcse_bb_group`        | `cvbridge_mm`    | 16000 | 0.129 | 100 | 0.0129 |
| `bangladesh_group`     | `cvbridge_mm`    | 16000 | 0.082 | 100 | 0.0082 |
| `pupil_group`          | `mlbridge_marg`  | 16000 | 0.061 | 100 | 0.0061 |
| `pupil_sigma_group`    | `cvbridge_marg`  | 16000 | 0.021 | 100 | 0.0021 |
| `Mh_data-Mh_model`     | `cvbridge_mm`    | 16000 | 0.346 | 100 | 0.0346 |
| `Mtbh_data-Mtbh_model` | `cvbridge_mm`    | 16000 | 0.047 | 100 | 0.0047 |
| `Mth_data-Mth_model`   | `cvbridge_mm`    | 16000 | 0.134 | 100 | 0.0134 |
| `lsat_data-lsat_model` | `cvbridge_mm`    | 16000 | 0.252 | 100 | 0.0252 |
| `mcycle_gp-accel_gp`   | `cvbridge_mm`    | 16000 | 0.045 | 100 | 0.0045 |
| `phase2a`              | `cvbridge_mmall` | 16000 | 0.037 | 100 | 0.0037 |
| `phase3`               | `cvbridge`       | 16000 | 0.066 | 100 | 0.0066 |

- SE ≤ 0.062 nat on every cell.  The largest are `verbagg_group`
  (0.0611), `roaches_p` (0.0508) and `Mh_data-Mh_model` (0.0346).
  To decide if a method on these cells is "within reference
  accuracy", include this SE.
- The audit verdict on a method uses bias thresholds of 1 and 2 nat
  (`?verdict`).  Every SE in the table is less than one eighth of the
  1 nat threshold.

### 6.2 Drift check: S = 4000 against S = 16000

`reference_drift()` runs the reference method of the cell at both S
and compares the per-rep cell totals.  It uses the same method on
both arms, so it never compares a composite with rescues with a
plain bridge.

```
ratio = sd(S = 4000) / sd(S = 16000)        expected value: sqrt(4) = 2
delta = mean(S = 16000) - mean(S = 4000)
se    = sqrt(sd_4000^2 / n_4000 + sd_16000^2 / n_16000)
z     = delta / se
```

The verdict uses the raw ratio and z:

| condition                        | verdict                |
|----------------------------------|------------------------|
| no S = 16000 arm                 | `no S=16000 arm`       |
| ratio ≥ 1.8 and abs(z) < 2       | `sqrt(S) OK`           |
| ratio < 1.8 and abs(z) ≥ 2       | `FINITE-S BIAS`        |
| ratio < 1.8 and abs(z) < 2       | `sub-sqrt(S) scaling`  |
| ratio ≥ 1.8 and abs(z) ≥ 2       | `shifted mean (check)` |

The drift table has one row per cell with a reference and an S = 4000
arm of the reference method.  The S = 16000 arm has the `n` of §6.1.
The S = 4000 arm has 100 reps, except `verbagg_group` and
`lsat_data-lsat_model` (20 reps).  Δ is in nat.

| cell                   | sd 4000 | sd 16000 | ratio | Δ       | z     | verdict                |
|------------------------|---------|----------|-------|---------|-------|------------------------|
| `sleep`                | 0.116   | 0.061    | 1.90  | −0.003  | −0.26 | `sqrt(S) OK`           |
| `sleep_t`              | 0.112   | 0.055    | 2.04  | −0.012  | −0.94 | `sqrt(S) OK`           |
| `nabiximols`           | 0.205   | 0.089    | 2.31  | −0.012  | −0.55 | `sqrt(S) OK`           |
| `voice`                | 0.181   | 0.089    | 2.04  | −0.011  | −0.52 | `sqrt(S) OK`           |
| `roaches`              | 0.375   | 0.131    | 2.87  | +0.013  | +0.33 | `sqrt(S) OK`           |
| `roaches_nb`           | 0.041   | 0.023    | 1.83  | +0.004  | +0.86 | `sqrt(S) OK`           |
| `roaches_p`            | 0.939   | 0.508    | 1.85  | +0.078  | +0.73 | `sqrt(S) OK`           |
| `student_r2d2`         | 0.057   | 0.025    | 2.26  | +0.004  | +0.62 | `sqrt(S) OK`           |
| `sleep_group`          | 0.229   | 0.138    | 1.65  | +0.024  | +0.91 | `sub-sqrt(S) scaling`  |
| `sleep_t_group`        | 0.328   | 0.168    | 1.96  | +0.069  | +1.86 | `sqrt(S) OK`           |
| `nabiximols_group`     | 0.279   | 0.168    | 1.66  | −0.022  | −0.67 | `sub-sqrt(S) scaling`  |
| `verbagg_group`        | 1.427   | 0.611    | 2.33  | +0.397  | +1.22 | `sqrt(S) OK`           |
| `gcse_n_group`         | 0.347   | 0.168    | 2.06  | +0.083  | +2.16 | `shifted mean (check)` |
| `gcse_bb_group`        | 0.286   | 0.129    | 2.21  | +0.005  | +0.17 | `sqrt(S) OK`           |
| `bangladesh_group`     | 0.168   | 0.082    | 2.04  | +0.013  | +0.68 | `sqrt(S) OK`           |
| `pupil_group`          | 0.109   | 0.061    | 1.78  | +0.003  | +0.23 | `sub-sqrt(S) scaling`  |
| `pupil_sigma_group`    | 0.042   | 0.021    | 1.96  | +0.002  | +0.49 | `sqrt(S) OK`           |
| `Mh_data-Mh_model`     | 0.746   | 0.346    | 2.16  | −0.029  | −0.35 | `sqrt(S) OK`           |
| `Mtbh_data-Mtbh_model` | 0.123   | 0.047    | 2.61  | +0.003  | +0.21 | `sqrt(S) OK`           |
| `Mth_data-Mth_model`   | 0.258   | 0.134    | 1.93  | −0.018  | −0.62 | `sqrt(S) OK`           |
| `lsat_data-lsat_model` | 0.545   | 0.252    | 2.16  | −0.067  | −0.54 | `sqrt(S) OK`           |
| `mcycle_gp-accel_gp`   | 0.080   | 0.045    | 1.77  | +0.010  | +1.10 | `sub-sqrt(S) scaling`  |
| `phase2a`              | 0.131   | 0.037    | 3.58  | −0.004  | −0.29 | `sqrt(S) OK`           |
| `phase3`               | 0.129   | 0.066    | 1.96  | +0.005  | +0.35 | `sqrt(S) OK`           |

Every cell with a reference has a row (24 cells).

### 6.3 How to read a drift verdict

- Ratio near 2, no significant shift (`sqrt(S) OK`): Monte Carlo
  noise is the only visible error.  The sd falls as `1 / sqrt(S)`.
  19 of 24 cells.
- Ratio near 1 with a significant shift (`FINITE-S BIAS`): the
  sd does not fall with S, and the mean moves.  This shows a bias
  that depends on S.  A reference with this verdict is not
  acceptable.  No cell has this verdict.
- Ratio below 1.8, no significant shift (`sub-sqrt(S) scaling`):
  the sd falls less than `1 / sqrt(S)` predicts, but the mean does not
  move.  4 cells: `sleep_group` (1.65), `nabiximols_group` (1.66),
  `pupil_group` (1.78), `mcycle_gp-accel_gp` (1.77).  All have
  abs(z) ≤ 1.10.  The sd is itself an estimate, so a ratio of 1.6 to
  1.8 from 100 reps per arm is not by itself a sign of bias.
- Ratio near 2 with a significant shift (`shifted mean (check)`):
  the noise scales correctly, but the two means differ.  1 cell:
  `gcse_n_group`, Δ +0.083 nat, z 2.16.  The shift is one quarter of
  the S = 4000 sd.  The audit scores methods against the S = 16000
  value, so the shift does not enter any method error.  With 24 cells,
  about one abs(z) ≥ 2 is expected by chance at the 5 % level.
- Ratio above 2: the S = 4000 arm has an extra source of
  variance that decreases faster than `1 / sqrt(S)`.  `phase2a` has
  the largest ratio, 3.58, with no significant shift (z −0.29).

The drift table also gives trimmed columns (`sd_*_trim`,
`ratio_trim`, `n_out_*`).  The trim removes per-rep totals more than
5 MAD from the median.  It removes reps on two cells:
`roaches` (1 rep at S = 4000, 2 at S = 16000; trimmed ratio 2.14)
and `roaches_nb` (1 rep at S = 16000; trimmed ratio 2.02).  The
verdict uses the raw ratio.

## 7. Rep-set rule

A rep is one independent replication of the whole cell: new MCMC
seeds for every fit.  The seed of each fit is a deterministic function
of the cell id, the rep id and the fit target (`?seed_for`).  Reps
with different ids are therefore independent.  A sweep can compute a
rep again with the same seed.  The sweeps of the audit ran on SLURM
clusters, with SLURM daemons (`README.md` mode 1) or in one allocation
(mode 2).

Rules:

- Score each cell on exactly 100 reps, rep ids 1 to 100.  Equal rep
  counts make the audit numbers comparable across cells.
- 100 reps is the minimum and the maximum.  A cell with fewer reps is
  not complete.  Add the missing rep ids with `reps_from`
  (`--reps-from`); do not report the cell as final until it has 100.
- `run_sweep()` and `exec/run_sweep.R` use 100 reps by default.  They
  refuse fewer reps unless you also give `allow_reduced_reps = TRUE`
  (`--allow-reduced-reps`).
- The audit uses every rep that it finds and does not trim the set.
  Check `ref_n_reps` and `n_reps` in the audit table.
- A per-rep reference total counts only when every fold of that rep
  is finite (§1).  `ref_n_reps` can therefore be smaller than the
  number of per-rep files.

Every S = 16000 reference has 100 reps.  The S = 4000 arms of the
reference method of `verbagg_group` and
`lsat_data-lsat_model` have 20 reps.  The audit does not score
against these arms; only the drift check (§6.2) reads them.

## 8. Literature

- Gronau, Q. F., Sarafoglou, A., Matzke, D., Ly, A., Boehm, U.,
  Marsman, M., Leslie, D. S., Forster, J. J., Wagenmakers, E.-J. and
  Steingroever, H. (2017).  A tutorial on bridge sampling.  *Journal
  of Mathematical Psychology* 81, 80–97.
- Gronau, Q. F., Singmann, H. and Wagenmakers, E.-J. (2020).
  bridgesampling: An R package for estimating normalizing constants.
  *Journal of Statistical Software* 92(10).
- Meng, X.-L. and Wong, W. H. (1996).  Simulating ratios of
  normalizing constants via a simple identity: a theoretical
  exploration.  *Statistica Sinica* 6, 831–860.
- Paananen, T., Piironen, J., Bürkner, P.-C. and Vehtari, A. (2021).
  Implicitly adaptive importance sampling.  *Statistics and
  Computing* 31, 16.
- Vehtari, A., Gelman, A. and Gabry, J. (2017).  Practical Bayesian
  model evaluation using leave-one-out cross-validation and WAIC.
  *Statistics and Computing* 27, 1413–1432.
- Vehtari, A., Simpson, D., Gelman, A., Yao, Y. and Gabry, J. (2024).
  Pareto smoothed importance sampling.  *Journal of Machine Learning
  Research* 25(72), 1–58.
