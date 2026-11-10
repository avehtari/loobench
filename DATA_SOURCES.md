# loobench data sources

Last updated: 2026-11-09

This document gives the first publication or origin of the data set of
each cell.  An integrated cell uses the data of its base cell.  Each
heading names the base cells that use one data set.  The files are in
`inst/extdata/`.  The model-specific files are prepared versions of the
original data.

Fields:

- Files: the files in `inst/extdata/`, and the R object or file that
  they come from.
- Size: the number of rows or units after the preparation.
- Original: the first publication of the data.  If there is none, the
  origin of the data.
- Via: the intermediate sources (package, book, database) and other
  uses of the data.

A field that does not apply is omitted.

## Mh, Mth

- Files: `Mh_data-Mh_model_data.rds`, `Mth_data-Mth_model_data.rds`,
  from posteriordb `Mh_data` and `Mth_data`.
- Size: Mh has 385 rows (85 detected individuals; the other rows are
  data augmentation).  Mth has 387 rows (87 detected).  Both have 5
  occasions.
- Original: simulated data.  Kéry, M. and Schaub, M. (2012).  *Bayesian
  Population Analysis using WinBUGS*.  Academic Press.  Sections 6.2.4
  (Mh) and 6.2.5 (Mth).
- Via: stan-dev/example-models `BPA/Ch.06`; posteriordb.

## Mtbh

- Files: `Mtbh_data-Mtbh_model_data.rds`, from posteriordb `Mtbh_data`.
- Size: 146 species with 5 counts each, reduced to detection (1) or no
  detection (0).  31 species have at least one detection.
- Original: Kéry and Schaub (2012), Section 6.3, data file `p610.txt`:
  https://www.vogelwarte.ch/wp-content/uploads/2024/05/p610.txt.
  The book code and the data file do not name the place or the study
  of the counts.
- Via: stan-dev/example-models `BPA/Ch.06`; posteriordb.

## lsat

- Files: `lsat_data-lsat_model_data.rds`, from posteriordb `lsat_data`.
- Size: 1000 students and 5 items, given as 32 response patterns with
  frequencies.
- Original: Bock, R. D. and Lieberman, M. (1970).  Fitting a response
  model for n dichotomously scored items.  *Psychometrika* 35(2),
  179–197.  doi:10.1007/BF02291262.  Section 6 of the Law School
  Admission Test.
- Via: WinBUGS Examples Volume 1; stan-dev/example-models
  `bugs_examples/vol1/lsat`; posteriordb.

## mcycle_gp

- Files: `mcycle_gp-accel_gp_data.rds`, from posteriordb `mcycle_gp`
  (`MASS::mcycle`).
- Size: 133 observations.
- Original: Silverman, B. W. (1985).  Some aspects of the spline
  smoothing approach to non-parametric regression curve fitting.
  *Journal of the Royal Statistical Society B* 47(1), 1–21.
  doi:10.1111/j.2517-6161.1985.tb01327.x.
- Via: MASS (Venables and Ripley 2002); posteriordb.

## roaches, roaches_nb, roaches_p, phase2a

- Files: `roachdata.csv`, `roaches_brms.rds`, `roaches_nb_brms.rds`,
  `roaches_p_brms.rds`, `roaches_intpsis.rds`, `phase2a.rds`.  The
  values are those of `rstanarm::roaches`.
- Size: 262 apartments.
- Original: Gelman, A. and Hill, J. (2007).  *Data Analysis Using
  Regression and Multilevel/Hierarchical Models*.  Cambridge University
  Press.  Section 8.3.  The data come from a study of integrated pest
  management in urban apartments.
- Via: Gelman, Hill and Vehtari (2020), *Regression and Other Stories*,
  chapter 15; rstanarm; Paananen et al. (2021).

## phase3

- Files: `phase3.rds`, `exp3_fixed_data.rds`.
- Size: 60 observations and 30 predictors with equal correlation 0.8.
- Original: simulated data, as in the linear regression experiment of
  Paananen, T., Piironen, J., Bürkner, P.-C. and Vehtari, A. (2021).
  Implicitly adaptive importance sampling.  *Statistics and Computing*
  31, 16.

## voice

- Files: `voice_brms.rds`, from `loo::voice` (UCI LSVT Voice
  Rehabilitation, CC BY 4.0).
- Size: 126 observations and 312 predictors.
- Original: Tsanas, A., Little, M. A., Fox, C. and Ramig, L. O. (2014).
  Objective automatic assessment of rehabilitative speech treatment in
  Parkinson's disease.  *IEEE Transactions on Neural Systems and
  Rehabilitation Engineering* 22(1), 181–190.
  doi:10.1109/TNSRE.2013.2293575.
- Via: loo; Silva and Zanella (2024).

## nabiximols, nabiximols_group

- Files: `nabiximols_brms.rds`.  The authors of the trial shared the
  data with permission.
- Size: 128 participants.  The response is the number of days with
  cannabis use in the last 28 days.  Week 0 is a predictor.  The 257
  observations at weeks 4, 8 and 12 are the folds.
- Original: the trial is Lintzeris, N. et al. (2019).  Nabiximols for
  the treatment of cannabis dependence: a randomized clinical trial.
  *JAMA Internal Medicine* 179(9), 1242–1253.
  doi:10.1001/jamainternmed.2019.1993.  Cite the follow-up paper for
  the data: Lintzeris, N. et al. (2020).  Cannabis use in patients 3
  months after ceasing nabiximols for the treatment of cannabis
  dependence.  *Drug and Alcohol Dependence* 215, 108220.
  doi:10.1016/j.drugalcdep.2020.108220.
- Via: Gelman et al. (2026), *Bayesian Workflow*.

## sleep, sleep_t, sleep_group, sleep_t_group

- Files: `sleep_brms.rds`, `sleep_t_brms.rds`, from `lme4::sleepstudy`
  with `Days >= 2`.
- Size: 144 observations of 18 subjects, 8 days each.
- Original: Belenky, G. et al. (2003).  Patterns of performance
  degradation and restoration during sleep restriction and subsequent
  recovery: a sleep dose-response study.  *Journal of Sleep Research*
  12(1), 1–12.  doi:10.1046/j.1365-2869.2003.00337.x.
- Via: lme4 (Bates et al. 2015).

## student_r2d2

- Files: `student_r2d2_brms.rds`, from `student-merged-all.csv` of
  ROS-Examples (UCI Student Performance, CC BY 4.0).
- Size: 407 students and 26 standardized predictors.  The response is
  the median mathematics grade.
- Original: Cortez, P. and Silva, A. (2008).  Using data mining to
  predict secondary school student performance.  *Proceedings of the
  5th Future Business Technology Conference (FUBUTEC 2008)*, 5–12.
- Via: Gelman, Hill and Vehtari (2020), chapter 12; Gelman et al.
  (2026).

## bangladesh_group

- Files: `bangladesh_brms.rds`, from `rethinking::bangladesh`.
- Size: 1934 women in 60 districts.
- Original: Huq, N. M. and Cleland, J. (1990).  *Bangladesh Fertility
  Survey 1989 (Main Report)*.  Dhaka: National Institute of Population
  Research and Training.
- Via: rethinking (McElreath 2020).

## gcse_n_group, gcse_bb_group

- Files: `gcse_n_brms.rds`, `gcse_bb_brms.rds`, from `mlmRev::Gcsemv`
  (coursework score, rows with a missing score removed).
- Size: 1725 students in 73 schools.
- Original: Creswell, M. (1991).  A multilevel bivariate model.  In
  Prosser, R., Rasbash, J. and Goldstein, H. (eds), *Data Analysis with
  ML3*, 76–108.  Institute of Education, London.  The R packages hmi
  and HRW cite this chapter as the source of the data.
- Via: Rasbash, J. et al. (2000), *A User's Guide to MLwiN*; mlmRev;
  Lee, Sim, Ji and Rabe-Hesketh (2018).

## pupil_group, pupil_sigma_group

- Files: `pupil_brms.rds`, `pupil_sigma_brms.rds`, from
  `bcogsci::df_pupil_complete` with the pupil size standardized.
- Size: 2228 trials of 20 subjects.
- Original: the control experiment of Wahn, B., Ferris, D. P.,
  Hairston, W. D. and König, P. (2016).  Pupil sizes scale with
  attentional load and task experience in a multiple object tracking
  task.  *PLOS ONE* 11(12), e0168087.
  doi:10.1371/journal.pone.0168087.  Raw data: https://osf.io/qtzjb/.
- Via: bcogsci; Nicenboim, Schad and Vasishth (2025).

## verbagg_group

- Files: `verbagg_brms.rds`, `verbagg_m1_brms.rds`,
  `verbagg_m2_brms.rds`, `verbagg_m3_brms.rds`, from `lme4::VerbAgg`.
- Size: 316 persons with 24 items each, 7584 responses.
- Original: Vansteelandt, K. (2000).  *Formal models for
  contextualized personality psychology*.  Unpublished doctoral
  dissertation, K.U. Leuven, Belgium.
- Via: De Boeck, P. and Wilson, M. (eds) (2004), *Explanatory Item
  Response Models*, Springer; lme4.
