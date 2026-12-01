# Specification of the divergence-screen sensitivity analysis

Implementation specification for `divergence-sensitivity-human.md`. Read that first, then
`CLAUDE.md` in this repository and `C:/Rworking/CLAUDE.md`. Decisions recorded here were made
by RF on 2026-11-20 (scope, rules, anonymisation, HPC first) or by the coordinating session
(the numerical design of Part 2 and the normalisation); change them only with a recorded reason.

## Fixed inputs

- `bayesnec` at commit `bd160b834d6f` of the local `release-3.0.0` branch in
  `/mnt/c/Rworking/bayesnec-release-3.0.0` (version 3.0.0). Not on GitHub. Build a source
  tarball with `git -C /mnt/c/Rworking/bayesnec-release-3.0.0 archive --prefix=bayesnec/ bd160b83`
  and install it with `R CMD INSTALL --library=<lib>` (never `devtools::install(lib=)`, which
  ignores `lib`). Locally it is installed in `~/R/lib-divsens-bd160b83`. It was checked on
  2026-11-20 that this version reads the existing fits (made at `873277eb`): `amend()`, `ecx()`
  and `check_sampling()` ran on `R15` and reproduced its divergence counts.
- Fit snapshot on the HPC: `/export/scratch/rfisher/divsens/fits/Rxx/{primary,refit,refit2}.rds`
  (51 primary, 51 refit, 24 refit2; 126 files, 1.8 GB). Every file was verified against
  `private/snapshot.sha256`. Verify again with `sha256sum -c` at the start of each Part 1 task
  for the files it reads.
- The key: `private/record_key.csv` locally and `/export/scratch/rfisher/divsens/private/` on
  the HPC (mode 700). Columns: `anon_id`, `record`, source paths, SHA-256 of each stage, the
  Hg_DGVs commit. Code may read it only to add `conc_scale` (Estimates and the model average). No output written to
  the repository may contain a value of `record` or a source path.
- The motivating record is `R15`: Gaussian family with the identity link (verified), five
  tested concentrations and a control, with two observations at each (12 in all; normalised
  concentrations 0, 0.125, 0.25, 0.625, 0.75 and 1). Its primary fit used
  `crf(conc, model = "decline")` (15 equations, all successful), `prior_type = "regularizing"`
  (the reanalysis rule for a design with fewer than three observations at some
  concentration) and the sampler defaults of `bnec()`.
- HPC: login node and image settings as in `/mnt/c/Rworking/Hg_DGVs/hpc/local.conf` and
  `hpc/README.md` there (SLURM, singularity image with R, cmdstan, tidyverse and quarto).
  Reuse that image (`SIF`); copy and adapt its scripts into `hpc/` here rather than calling
  them. `ssh` inside a `while read` loop must use `-n`. `jq` is not installed; `sacct` over
  `ssh` needs `bash -lc`.

## The rules

A rule decides, for one equation fit, pass or fail from four stored quantities: `max_rhat`,
`min_ess`, `n_div` (divergent transitions among retained draws) and `ndraws`.

| `rule` | divergence criterion: fail when `n_div / ndraws >` |
|---|---|
| `none` | `Inf` |
| `p0250` | 0.0025 |
| `p0125` | 0.00125 |
| `p0100` | 0.001 |
| `zero` | 0 |

Every rule also fails an equation with `max_rhat > 1.01` or `min_ess < 400`. Obtain all four
quantities from `bayesnec::check_sampling(x, divergence_cutoff = 1e9)` (at `bd160b83` the cutoff
is still a count, so `1e9` switches the divergence criterion off and the table still gives
`n_divergent`; `ndraws` from `brms::ndraws()` on each equation). Using `check_sampling()`
ensures that Rhat and ESS are reduced over the same parameters as in the package.

## Estimates and the model average

For each equation fit `eq` (obtained with `bayesnec::pull_equation()` or the internal route
`ecx.bayesmanecfit` uses), compute posterior draws, with package defaults otherwise
(`type = "absolute"`, `resolution = 500`, `sig_val = 0.01`, `extrapolate = FALSE`):

- `ec10 = ecx(eq, ecx_val = 10, posterior = TRUE)`, `ec50` likewise;
- `nsec = nsec(eq, posterior = TRUE)`;
- `ne`: the no-effect draw that `nec.bayesmanecfit` uses for that equation (the `nec` parameter
  of a monotone threshold equation, the NSEC of a smooth or hormesis threshold equation).
  Read `R/nec.R` to reproduce it exactly.

Keep censored draws as returned (`Inf`/`-Inf` in 3.0.0) and record the share censored.

The model average under a rule, over the passing set `M`, must reproduce what
`ecx(amend(x, drop = failed))` and `nec(amend(...))` would give, without recomputing
predictions for each rule:

1. Weights over `M`: computed as `amend()` computes them (read `R/amend.R` and the weight
   helper it calls; the stored `loo_controls` is `NULL` on these objects, which means the
   package default pseudo-BMA). If the method draws a Bayesian bootstrap, set the seed before
   computing weights and measure the variation over 10 seeds for the unscreened set of every
   record (the noise floor; `pseudobma` with BB varied in the second decimal in earlier work).
2. Draws: `bayesnec:::weighted_draw_index(M, sample_size, mod_stats, seed)` with a fixed seed
   per record and rule, then concatenate each equation's draws at those indices, as
   `ecx.bayesmanecfit` does (`R/ecx.R` from line 417).
3. Equivalence check, run once and saved as `notes/equivalence.md` with its numbers: for three
   records and two rules, the fast route matches `ecx()`, `nsec()` and `nec()` on
   `amend(x, drop = failed)` (with `set.seed()` before `amend()`, because `amend()` draws a new
   `w_draw_seed` from the global RNG) to the last printed figure, and the weights to 1e-8.
   Proceed only once this passes.

A rule under which no equation passes gives `status = "all_failed"` and no estimate. A rule
that drops nothing reuses the unscreened estimate.

Normalisation: divide every concentration-scale quantity by `conc_scale`, the
record's highest tested concentration on the reporting scale. Write `conc_scale` into the
private key on the HPC and locally, never into `data/`.

Reporting scale (changed by the Part 1 session on 2026-11-20): 32 of the 51 records are
fitted on a column `log_conc = log1p(conc / offset)`, which is their recorded scale, and a
ratio of two estimates on that scale is not a ratio of concentrations. Their estimates are
taken on the concentration scale with `xform = function(z) offset * expm1(z)`, as the
reanalysis reported them, the offset being recovered from `conc` in the set's
`retained_data` (`reporting_scale()` in `R/average.R`); `conc_scale` is then the highest
tested `conc`. The other 19 records are fitted on `conc` and use the default. The `xform` is
passed to every estimator, in the fast route and in the equivalence check alike.

Weighting (found by the Part 1 session): `loo_controls` is `NULL` on every set, and
`expand_manec()` then calls `loo::pseudobma_weights()` with no arguments, so the Bayesian
bootstrap is on (`BB = TRUE`, `BB_n = 1000`, `alpha = 1`) and the weights depend on the
global RNG. All 51 primary sets store weights of class `pseudobma_bb_weights`, computed by
leaving out each observation; no record has a group-level term. After the weights,
`expand_manec()` draws the seed of the draw index with `sample.int(.Machine$integer.max,
1)`. The fast route (`reweighted_index()`) does the same in the same order, so with the
same `set.seed()` before `amend()` both give the same weights and draw index. A rule that
drops nothing uses the weights and draw index stored on the set, so it returns what
`ecx(x)`, `nsec(x)` and `nec(x)` return.

## Part 1, the existing fits

Routes: `primary` reads `primary.rds`; `refit` reads `refit2.rds` where it exists, else
`refit.rds`. In a refit set, each equation keeps its own sampler settings: record `iter`,
`warmup`, `thin` and `adapt_delta` per equation from `fit$fit@stan_args`.

Outputs, one file per record, `data/part1/Rxx.rds`, a list of four data frames:

- `eq`: `anon_id, route, model, adapt_delta, iter, warmup, thin, n_div, ndraws, div_ratio,
  max_rhat, min_ess, wi_full`, and for `ne, nsec, ec10, ec50`: `q50, q025, q975, p_cens`.
- `avg`: `anon_id, route, rule, status, n_eq, n_pass, weight_removed` (sum of the unscreened
  weights of the dropped equations), `models_dropped` (comma-separated), and for each of
  `ne, nsec, ec10, ec50`: `q50, q025, q975, p_cens`, and `ne_nsec_share` (share of the mixed
  `ne` draws that come from NSEC-type equations).
- `ladder`: for each equation whose settings differ between the stages present (primary,
  refit, refit2; read each stage file, not only the route files), one row per stage with
  `adapt_delta, n_div, div_ratio, max_rhat, min_ess` and the four estimates.
- `necbeta`: for each stage of `nec4param` and `nec3param` with any divergence:
  `cor(nec, beta)` over all draws; the mean percentile of the divergent draws' `nec` and
  `beta` within their marginal posteriors; and the share of `nec` draws between the two tested
  concentrations that bracket the posterior median of `nec`.

Also `data/part1/noise.rds`: the weight-seed variation of step 1 of Estimates and the model
average, as a list of `weights` (`anon_id, route, seed, model, wi`) and `estimates` (the
`avg` estimate columns for each seed), for both routes.

Columns added by the Part 1 session: `eq` has `fit_stage` (the stage whose file contains that
fit), `ne_type` and `x_fit` (`log1p` or `recorded`); `avg` has `x_fit`, `seed` and
`draw_seed` (`NA` where the stored index is used); `ladder` has `fit_stage`, `iter`,
`warmup` and `thin`, and the four estimates as `q50, q025, q975, p_cens`; `necbeta` has
`fit_stage, adapt_delta, n_div, ndraws, n_div_flagged`, and the bracketing concentrations
as `lo_level, hi_level` (rank among the tested concentrations, 0 for the lowest). Each
record file also contains `meta` (stages, number of distinct fits, run time, number of
warnings; the warning texts quote unscaled concentrations, so they stay in the cluster log). An
equation fit is identified across stages by its sampler settings and the sum of its
`lp__` draws, and its estimates are computed once.

HPC: one array task per record (51), 4 cores (`parallel::mclapply` over equations), 16 GB,
time limit 2 h, at most 8 tasks at once (the coordinating session's limit, lowered from 12
because the cluster is shared with RF's other jobs). Install `bayesnec` once, in a setup job, into
`/export/scratch/rfisher/divsens/lib-bd160b83`; tasks load it read-only. Outputs to
`/export/scratch/rfisher/divsens/part1/`, fetched to `data/part1/`.

Report `analysis/part1.qmd`, rendered locally from `data/part1/`: for each rule against
`p0125` and each route, the distribution across records of `log(q50 / q50_p0125)` and of the
ratio of interval widths, for `ne`, `ec10`, `ec50`; the same against `weight_removed`; counts
of `all_failed`; the ladder (change in each estimate against change in `div_ratio`, by
equation); and the `necbeta` summaries. Records are named only by `anon_id`.

## Part 2, the simulation

### Settings shared by both arms

- Fits reproduce `R15`'s own fit request rather than the defaults of `bnec()`:
  `family = gaussian()` (identity link), `prior_type = "regularizing"`, `nec4param` alone (arm A)
  or the `decline` set of 15 equations (arm B), and the sampler defaults at `bd160b83` (4 chains,
  `iter = 10000`, `warmup = 8000`, `thin = 1`, so 8,000 draws; `adapt_delta = 0.8` and
  `max_treedepth = 10` from `brms`). Backend `cmdstanr`; seed `1000 * index + replicate`, where
  `index` is the scenario's row (1 to 18 in arm A, 101 and 102 in arm B) in
  `part2_scenarios()`. The default set for a gaussian response (`all`, 24 equations) and
  `prior_type = "uninformative"` were not used: `R15` was not fitted with them, and the reanalysis
  applies the regularising set to every design of this kind (proposed 2026-11-20 by the Part 2
  session on reading `R15`'s stored fit request, and confirmed by RF on 2026-11-21; no run at
  the `bnec()` defaults is planned).
- Priors are fixed per scenario so that the Stan code is identical across replicates and the
  compiled programs are reused. Simulate replicate 0 of the scenario with a
  fixed seed, fit nothing, obtain the default priors `bnec()` would set for that dataset for
  each equation with `get_priors(formula, data = replicate 0, family = gaussian(), prior_type =
  "regularizing")`, which runs the checks and prior construction of `bnec()` without sampling,
  and pass them through `bnec(prior = ...)` for every replicate. On `R15`'s own data this route
  returns exactly the priors stored in its fit. Verify on the pilot that two replicates give identical
  `brms::stancode()` and that the second does not compile.
- Compiled-program cache: as in the Hg_DGVs HPC set-up (a `cmdstanr` cache directory keyed
  on the image digest; a separate directory per concurrent task, because `cmdstanr` does not
  lock compiled programs). One task runs all its replicates in sequence.
- Keep every fit on HPC scratch under `part2/<arm>/fits/` (never in the repository), so that
  the summaries can be recomputed without refitting. Store per replicate, in a small summary
  file: per equation `n_div, ndraws, max_rhat, min_ess, wi_full` and the four estimate
  summaries; the model average under each rule exactly as in Estimates and the model average;
  the truth; and, for `nec4param`, the `necbeta` quantities of Part 1. The fitting tasks need
  not wait for the averaging code: where it has not yet passed its equivalence check, a later
  summary job computes the averages from the stored fits.
- Truth: EC10 and EC50 of the generating curve under the definition of `type = "absolute"`
  in `R/ecx.R` (control to 0), found by root-finding on the true mean; NEC is the generating
  `nec` for a `nec4param` truth and undefined for an `ecxll4` truth. NSEC has no fixed truth
  (it depends on the posterior of the control), so it is reported but not scored. No true
  curve falls to half its control mean within the tested range: each declines to about 0.70 of
  it (`bot / top`), so every true absolute EC50 is greater than the highest concentration and
  is set to `Inf`, the value `ecx()` gives such a draw. EC50 is scored by whether `q50` is
  censored (an estimate within the range is an error) and coverage by whether `q975` is
  censored.
- A second EC50, `ec50r`, is computed under `type = "range"` (from the control towards the
  lowest mean the curve predicts over the tested range), whose truth is finite (ruling of the
  coordinating session, 2026-11-20; Part 2 only). Its truth is found by root-finding on the true
  curve over [0, 1], the normalised tested range: 0.2072 for `T1`, 0.2138 for `T2`, and 0.134 to
  0.324 in arm A. It is computed in the averaging stage from the stored fits, per equation and
  for each rule's model average, and scored like EC10.
- Scores per replicate, estimate and rule: `log(q50 / truth)`; `covered = truth in [q025,
  q975]`; whether `q50` is censored. In the averaging stage, `summarise_draws()` of
  `R/average.R` sets a quantile that falls among censored draws to the bound of the range (1 on
  the normalised scale), so a censored `q50` is one whose `p_cens` is at least 0.5.
- Averaging stage (`R/part2_average.R`, `hpc/part2-average.R`), one task per block of a fitting
  task file, after the fitting tasks. Arm B: for each replicate and route, read the stored set,
  compute each equation's draws with `equation_estimates()` plus `ec50r`, and the average under
  each rule with `rule_averages()`; the `ec50r` average is mixed at the draw index each rule
  used, rebuilt and checked against that rule's draw seed. Weights are pseudo-BMA with the
  Bayesian bootstrap, the seed of rule `j` being `5e8 + 1e5 * index + 100 * replicate + 10 *
  route + j` (route 1 primary, 2 refit), set before the weights as in Estimates and the model
  average. Where the refit task refitted nothing, the refit route takes the primary route's averages. Arm A:
  each stored fit's estimates (`equation_estimates()` plus `ec50r`) and its verdict under each
  rule (`passes_rule()`). Outputs to `part2/<arm>/average/<scenario>/rep_NNN.rds`. Run on the
  HPC in the image (loo 2.10.1), not locally, because the bootstrap weights may differ between
  `loo` versions.

### Arm A, `nec4param` alone

- Designs: `D1` is `R15`'s design (its normalised concentrations and replication). `D2` adds
  one concentration at the midpoint of the two lowest non-zero concentrations `c1` and `c2`,
  with the same replication.
- Truth: `top`, `bot` and the residual standard deviation are the posterior medians of
  `R15`'s primary `nec4param` fit (verify the identity link and Gaussian family). `nec` is
  `c1`, `(c1 + c2) / 2` or `c1 + 0.9 (c2 - c1)`. `exp(beta) = k / (c2 - c1)` with
  `k` in {1, 3, 10}; the posterior median of `R15`'s `beta` gives `k = 3.8`.
- 2 designs x 3 positions x 3 values of `k` = 18 scenarios, 100 replicates each.
- Fit `nec4param` as above. Where the fit fails rule `p0125`, refit it with `update()` and
  `adapt_delta = 0.99`, `max_treedepth = 12`, `iter = 16000`, `warmup = 8000`, `thin = 4` (the
  reanalysis refit settings, same seed) and store both, with a `stage` column.
- Tasks: scenario x block of 25 replicates (72 tasks), 4 cores, time limit 3 h.

### Arm B, the model set

- Design `D1`. Truths: `T1`, the posterior medians of `R15`'s primary `nec4param`; `T2`, the
  posterior medians of `R15`'s primary `ecxll4` (both with their residual standard deviation).
- 2 scenarios, 100 replicates each. Fit the `decline` set with fixed per-scenario priors.
- Model-average under each rule, scoring as in Settings shared by both arms. Then the refit route: refit each equation
  failing `p0125` with the settings of arm A, re-apply the rules to the refitted set and store it
  as `route = "refit"`. As in the reanalysis, each failing equation is taken out with
  `pull_out()` and refitted with `update()`, and the set is rebuilt with
  `c(amend(x, drop = refitted), refits)`. Run the refit route as a second array if time is short.
- Tasks: scenario x block of 5 replicates (40 tasks), 4 cores, time limit 1 h for the primary
  fits and 2 h for the refit route, sized from the pilot.
- Extension if time allows: a second design, the record whose `p0250` and `p0125` averages
  differ most in Part 1.

### Pilot and arrays

Pilot first, as one HPC task: two replicates of one arm A scenario and one replicate of each
arm B scenario. It must show the run time per fit and per set, a cache hit on the second
replicate, and complete outputs. Size the arrays from it, at most 8 tasks at once per array.
The arm B refit route runs as a second array, each task after the matching primary task
(`--dependency=aftercorr`). Outputs to
`/export/scratch/rfisher/divsens/part2/<arm>/`, fetched to `data/part2/`.

In the pilot (job 949635, 2026-11-20, one 4-core task) one replicate took: arm A
(`A_D1_mid_k03`) 25 s for the first fit including its one compilation and 8 s for the second
with none, then 138 to 178 s for the refit, which both replicates needed; arm B 290 to 310 s for
a set including 15 compilations, with each equation sampling in 0.1 to 3 s, and 110 s for the
per-equation estimates; the arm B refit route 440 s for the 8 failing equations of `B_T1`
(`nec4param` 204 s) and 110 s for the estimates. The Stan program of each equation was identical
across replicates and stages, and the second replicate compiled nothing. In the single replicate
of each arm B truth, 8 (`B_T1`) and 9 (`B_T2`) of the 15 equations failed `p0125`, holding most
of the model weight, as in `R15`.

Report `analysis/part2.qmd`: for each arm, scenario and rule, the median and interquartile
range of `log(q50 / truth)`, coverage, the share of fits or of weight removed, and for arm A
the error against `div_ratio` and the share of fits each rule removes. For arm B, the error of
the screened average against the unscreened one, by truth.

## Part 3, other designs

Requested by RF on 2026-11-21 ("test a few more designs to understand the generality of this
result"), after Part 2 found at `R15`'s design that each divergence rule removed about 0.99 of
the weight and the screened average overestimated the EC10 by about 30% and the range EC50 by
about 110%, whereas the average screened on Rhat and ESS alone was within 2-4% with about 99%
coverage. Mechanisms to test: (a) the bias arises because the equations that pass cannot
describe a curve that levels off above zero; (b) the divergences come from sparse replication
and the spacing of the design; (c) the divergent share does not track the error. Branch
`part3`, from `part2`.

### Step 0, the designs of the records

`R/part3_designs.R`, run on the HPC by `hpc/part3-designs.R` on the 51 primary fits of the
snapshot, writes one row per record (`data/part3/designs.rds`, keyed by `anon_id`; levels
divided by `conc_scale`, the reporting scale of `reporting_scale()`): family and link; `x_fit`;
number of observations and of concentrations (control included); minimum, median and largest
observations per concentration; median trials (binomial families); lowest non-zero level;
median, smallest and largest ratio of successive non-zero levels and the coefficient of
variation of their logs; the observed plateau (mean response at the highest level over that
at the control); `bot / top` of the highest-weight equation on the response scale where it
has both; that equation and its weight; the equation set and `prior_type`; and the weight and
number of equations failing `p0125` in the primary set. Result (2026-11-21):

- Families: 23 binomial, 11 gaussian, 8 gamma, 5 beta-binomial, 4 negative binomial.
- Concentrations including the control: 6 in 25 records (4 to 8 overall).
- Spacing: median ratio of successive levels 2.0 (quartiles 1.5 and 3.1); 19 records are
  close to geometric (CV of log ratios below 0.3), with a median ratio of 2.
- Replication: the continuous records (gaussian, gamma) have at least three observations per
  concentration in 10 of 19 and two in 3; 21 of the 23 binomial records have one observation
  per concentration (median 60 trials).
- Plateau: the observed plateau is at least 0.5 in 13 records and below 0.1 in 29.
- Weight failing `p0125` in the primary set: median 0.86 for records with a plateau of at
  least 0.5 and two or fewer observations per concentration (7 records), 0.51 with a plateau
  and three or more (6), and 0.16-0.17 for records declining below half the control (38).

### Scenarios

Decline set, gaussian, identity link, sampler defaults, and the fit, refit and averaging
workflow of arm B. Truths keep `R15`'s `top`, `beta`, `nec` (T1, `nec4param`) or `ec50` (T2,
`ecxll4`) and residual standard deviation; only the factor under test changes. Factors:
plateau, `bot` as fitted to `R15` (`bot / top` = 0.70) or 0 (full decline); replication, two
observations per concentration or three (the most common adequate replication of the
continuous records); spacing, `R15`'s levels (0, 0.125, 0.25, 0.625, 0.75, 1) or a geometric
series with ratio 2 and six levels (0, 1/16, 1/8, 1/4, 1/2, 1), the most common spacing and
number of levels. The true `nec` (0.185) and `ec50` (0.214) lie between 0.125 and 0.25 in both
spacings. Priors follow the reanalysis's rule: `prior_type = "regularizing"` where some
concentration has fewer than three observations, `"uninformative"` otherwise, fixed per scenario
from dataset 0 with `get_priors()` as in Part 2. Fifty datasets per scenario (100 if the pilot
shows that is affordable). In order of priority, each for T1 and T2:

| Group | Cell | Levels | Observations | Plateau | Priors |
|---|---|---|---|---|---|
| (Part 2) | arm B | `R15` | 2 | 0.70 | regularising |
| 1 | `R15_r2_full` | `R15` | 2 | 0 | regularising |
| 2 | `R15_r3_p70` | `R15` | 3 | 0.70 | uninformative |
| 3 | `geo_r3_p70` | geometric | 3 | 0.70 | uninformative |
| 4 | `geo_r2_p70` | geometric | 2 | 0.70 | regularising |
| 5 | `R15_r3_full`, `geo_r3_full` | both | 3 | 0 | uninformative |
| 6 | `geo_r3_p70_gam` (Gamma) | geometric | 3 | 0.70 | uninformative |

Group 6 (added on the coordinating session's request of 2026-11-21) is the Gamma counterpart of
`geo_r3_p70`, to test mechanism (a) in a second family with only the family changed. The
largest family-specific share of weight failing `p0125` in the primary sets is that of the Gamma
records with a plateau above 0.5 (median 0.88, 5 records), against a median of 0.02 for the
binomial records declining below 0.1 of the control (19 records). The levels, replication,
plateau, truths and priors are those of `geo_r3_p70`; the family is `Gamma(link = "identity")`,
passed explicitly, the link of all eight Gamma records. The response is simulated from a Gamma
distribution with the truth as its mean and shape `(top / sigma)^2` (520.7 for T1, 482.6 for
T2), which gives the control the residual CV of `R15`'s fit (0.044 and 0.046), so the noise at
the control matches the Gaussian group; the variance then falls with the mean along the curve,
which is the family effect tested. That CV is just below the range of the two Gamma records
with three observations per concentration (0.048 and 0.061). `bnec()` excludes `neclin` and
`ecxlin` for a Gamma response, so the set has 13 equations. Scenario indices 215 and 216.

A first version of group 6 (indices 213 and 214, cancelled on 2026-11-21 and its outputs
deleted) used the levels shared by most Gamma records with a plateau (0, 0.001, 0.01, 0.1,
0.5, 1) on the concentration scale. Those records were fitted on `log1p(conc / offset)`, on
which the levels are close to evenly spaced; on the concentration scale four of the six sit
near zero and the decline of the truths falls in the single interval from 0.1 to 0.5. That
design would have changed the family, the spacing and the noise at once. Simulating the
records' log-spaced Gamma design, with the fit and the truths on the `log1p` scale, is a next
step, with the binomial design.

The binomial records (45% of the 51) decline fully with one observation per concentration,
and a median of 0.17 of their weight fails `p0125` in their primary sets. A binomial design is
the next step, after the gaussian designs: it needs a trials term in the simulation, the
formula and the priors, and the reanalysis' prior rule for them (`uninformative` in all 23
binomial records) differs from the rule stated above for continuous responses. Scenario indices (seeds) are 201 onwards in the row order of
`part3_scenarios()`.

### Rules, averaging and scoring

`part3_rules()`: the five rules of Part 2, then `p0500`, `p1000`, `p2000`, `p5000`, `p10000`
and `p20000` (fail when `n_div / ndraws` exceeds 0.5%, 1%, 2%, 5%, 10% or 20%; Rhat and ESS
criteria as before). Seeds of rule `j` for dataset `i` and route `s`: `5e8 + 1e5 index + 100 i
+ 10 s + j` for `j` up to 5 (as in Part 2) and `5e8 + 1e5 index + 100 i + 10 s + 50 + (j - 5)`
for the added rules, so no seed is shared, except that where no equation of a dataset is
refitted the refit route's rows copy the primary route's, seed included. Part 2's arm B fits
are averaged again under all 11
rules (`part3_reaverage_b()`); the first five must reproduce Part 2's averages exactly.
Averaging and per-equation estimates as in Part 2 (`part2_average_fit()`, with the rules
table passed through). Scores as in Part 2 for each average, plus each equation's own error
against the truth. The absolute EC50 is finite under a full decline and is scored there as
well.

### Computing

One task fits, refits and averages each dataset in turn (`part3_run_rep()`), keeping the fits
on scratch under `/export/scratch/rfisher/divsens/part3/fits/` and the result under `out/`.
Pilot: one task per scenario, dataset 1, compiling each scenario's programs into a shared
seed cache that the production tasks link to. Production: blocks of five datasets, 4 cores,
time limit sized from the pilot, at most 8 tasks at once per array, `cpuq` only.

## Part 4, calibration and further designs

Approved by RF on 2026-11-21 ("yes add the simulation-based calibration too"), after Part 3.
Branch `part4`, from `part3` at b53247c. Outputs on the HPC under
`/export/scratch/rfisher/divsens/part4/`; jobs named `p3-` or `p4-`; at most 16 tasks at once;
tasks sized to about 1 h against a 2 h limit. The design choices below are the coordinating
session's unless a reason for a different choice is given; each implementation choice is the
Part 4 session's, with its reason.

### A. Simulation-based calibration (SBC)

Purpose: Part 3 found that the six equations with a lower asymptote (`nec4param`, `ecx4param`,
`ecxll4`, `ecxll5`, `ecxwb1`, `ecxwb2`) give accurate medians while failing every divergence
rule. SBC tests whether their posteriors are calibrated, and whether calibration fails in the
fits that diverge.

- Equations, each fitted alone (`bnec()` with `model = <eq>`): the six above and `ecxexp` as the
  reference. `ecxexp` is the equation of the decline set, other than the non-declining
  `ecxflat`, with the fewest divergences in Part 3's plateau designs: 4.0% of its default fits
  had any divergent transition and 1.3% failed the 0.125% rule (600 fits; `$eq` of
  `data/part3/part3_tables.rds`), against more than 99% for the six.
- Designs, all Gaussian: `R15_r2_p70` (regularising priors), `geo_r3_p70` and `geo_r3_full`
  (uninformative priors). 21 cells (equation x design), index 1 to 21 in the order of
  `part4_sbc_cells()`: designs in the order above, equations in the order `nec4param`,
  `ecx4param`, `ecxll4`, `ecxll5`, `ecxwb1`, `ecxwb2`, `ecxexp`.
- Fixed prior per cell: `get_priors()` for the equation on dataset 0 of the design's T1 scenario
  (as Part 3 fixes them), plus an explicit prior on `sigma`. Implementation choice:
  `sigma ~ lognormal(log(0.044), 0.5)`, centred on R15's residual SD. Without it, brms sets
  `student_t(3, 0, 2.5)` (scale `max(2.5, mad(y))`), which is data-dependent in general and, on
  this response scale, would draw residual SDs around 2 and so data dominated by noise, unlike
  the records. The prior summary of the dataset-0 fit is stored to confirm that every
  parameter, `sigma` included, has an explicit prior.
- True values: the same model refitted with `sample_prior = "only"` (`update()` of the
  dataset-0 fit; 4 chains, 2,000 iterations of which 1,000 warm-up), so the bounds of the
  `nec` and `ec50` priors are respected; every eighth of the 4,000 draws is kept (500). No draw
  is rejected. Each draw is flagged as flat (the curve changes by less than 1% of its control
  over the tested range) or rising (the curve ends above its control).
- Data: the design's concentrations and replication, `y = f(x; theta) + N(0, sigma)`, seed
  `7e8 + 1e4 cell + i`. The fit uses an independent seed, `8e8 + 1e4 cell + i`.
- Fitting: the Part 3 primary settings; where the fit fails the 0.125% rule, also the refit
  settings (the reanalysis's: `adapt_delta = 0.99`, `max_treedepth = 12`, 16,000 iterations, 8,000 warm-up,
  thinning 4) with `update()`. Both routes are kept, with the divergent share, Rhat and ESS of
  each. Fits are not stored (implementation choice: the ranks and diagnostics are all the
  analysis needs, and 10,500 fits would add about 10 GB of small files on scratch).
- Ranks: of each parameter (`top`, `bot`, `beta`, `nec` or `ec50`, `f` for `ecxll5`,
  `sigma`), the EC10 (`type = "absolute"`) and the range EC50 (`type = "range"`), among L = 99
  posterior draws spaced evenly over the 8,000 (ranks 0 to 99). The N(S)EC of `nec4param` is its
  `nec` parameter; the NSEC of the smooth equations has no truth defined by the same rule (its
  reference is a quantile of the posterior of the control) and is not ranked. The true EC10 and
  range EC50 are computed by bayesnec's own grid search (`ecx_from_posterior()` on the
  500-point grid `ecx()` uses, from 0 to 1, with the control at 0), so the truth and the
  posterior draws share one definition; checked against `ecx(posterior = TRUE)` on a fit. A
  value beyond the tested range is `Inf` (not reached) or `-Inf` (passed before the grid
  begins), for the truth and the draws alike. Ties, which occur for such values, are broken
  uniformly at random, which keeps the rank uniform when the sampler is correct.
- Tests: ECDF-difference plots of the ranks with simultaneous 95% bands (Säilynoja et al.
  2022), using `bayesplot`'s band adjustment where installed (1.11.1 locally, 1.16.0 in the
  image) and otherwise a simulated band; coverage of central 50%, 80% and 95% intervals (from
  all 8,000 draws, order-statistic quantiles).
- Strata: the fit's divergent share, in the bins 0, (0, 0.125%], (0.125%, 1%], (1%, 5%] and
  above 5%. This stratification is valid: given `y`, the true value and an exact posterior draw
  are exchangeable, and the sampler's seed is independent of both, so the rank is uniform
  conditional on any function of `y` and the sampler's output, the divergent share included. A
  non-uniform stratum therefore means that the sampler is not drawing from the posterior in
  those fits.
- Size: 500 draws per cell; the task file lists draws 1 to 200 of every cell first, plateau
  designs first and `nec4param` and `ecx4param` first within them, then draws 201 to 500.
  Block size from the pilot.
- A check from existing data: the coverage, in Part 3's `$eq`, of the correctly specified
  equation (`nec4param` for T1, `ecxll4` for T2), by the same divergence bins.

### B and C. Further designs in the Part 3 pipeline

The decline set, the 11 rules of Part 3 and both routes, 50 datasets per truth (T1 and T2),
scenario indices 217 to 222 (`part4_scenarios()`), fitted by `part3_run_rep()`.

- `binfull_r1_full`: the binomial records' full-decline design with geometric spacing and one
  observation per concentration. Of the seven such binomial records, three share the levels 0,
  1/12, 1/6, 1/3, 2/3 and 1, each with 15 trials (`data/part3/designs.rds`); that design is used.
- `geo_r3_p70_bin`: the binomial counterpart of `geo_r3_p70` (geometric levels, three
  observations, plateau 0.70), with 60 trials, the median over the 23 binomial records.
- Binomial truths: R15's curves scaled to a control of 0.95 (implementation choice: the
  `ecxll4` truth's control of 1.006 is not a probability; scaling leaves an absolute ECx
  unchanged). `binomial(link = "identity")`, the link of all 23 binomial records. Priors
  uninformative: the reanalysis applies the regularising set only to families with a free
  dispersion (`fit_plan()`), and all 23 binomial records were fitted with uninformative priors.
  `bnec()` excludes `neclin` and `ecxlin` for these data, leaving 13 equations.
- `gamlog_r3_p70`: the Gamma records' design (levels 0, 0.001, 0.01, 0.1, 0.5 and 1, three
  observations), fitted on a column `log_conc = log1p(conc / offset)` as those records were.
  Offset 1.6e-4 on the normalised scale, the two records' value rounded to two significant
  figures (the unrounded value and the unscaled offset stay in the key). Residual CV 0.0545,
  the mean of the two records' 0.048 and 0.061 (shape 336.7). Priors uninformative (three
  observations). Truths are defined on the fitted scale: the curve is `nec4param` or `ecxll4`
  in `log_conc` with R15's `top` and `bot`, the threshold or EC50 at the concentration of the
  Gaussian truth (`log1p(0.185 / offset)`, `log1p(0.214 / offset)`), and `beta` chosen so that
  the EC10 is the Gaussian truth's (0.198 and 0.192). The averaging stage reads the offset from
  the fit data (`reporting_scale()`) and returns every estimate on the concentration scale
  through `xform = offset * expm1(z)`, the route of Part 1; the truths are root-found on the
  concentration scale of the same curve.

## Part 5, the NSEC and the binomial full-decline design

Approved by RF on 2026-11-23 ("yes set up the overnight run"), after Part 4. Branch `part5`, from
`part4` at 1f93edc. Outputs on the HPC under `/export/scratch/rfisher/divsens/part5/`; jobs named
`p5-`; `cpuq` only, at most 16 tasks at once, tasks sized to about 1 h against a 2 h limit. The
design (A to E below) is the coordinating session's; the implementation choices are the Part 5
session's, each with its reason. Code: `R/part5_sbc.R`, `hpc/part5-run.R`, `hpc/part5-tasks.R`,
`analysis/part5_collate.R`.

Part 4 left two questions. (1) Is the NSEC calibrated in divergent fits? `beta` is miscalibrated
above 5% divergent, and the NSEC depends on the shape of the curve near the control; Part 4 did
not rank it. (2) Is the counter-example `binfull_r1_full` (binomial, one observation of 15
trials, full decline), where the 0.125% screen improved the EC10, a failure of the sampler or an
effect of the data and priors? The three records with that design were fitted on `log1p`, and
Part 4 fitted it on the concentration scale.

### A. Stored posterior draws

Every SBC fit and route stores its thinned draws (the L = 99 used for ranks) of every parameter,
the EC10, the range EC50 and the NSEC (`res$thin`, one data frame per route), the NSEC reference
(`res$nsec_ref`) and the NSEC check (`res$nsec_check`, below). The rest of the output is Part 4's,
so `R/part4_score.R` applies. Implementation choice: the collation writes the thinned draws to the
git-ignored `ignore/part5/part5_thin.rds` and keeps in the tracked tables only per-fit summaries
computed from them (`sbc_post`: Spearman correlations of `beta` with the EC10, range EC50 and
NSEC within each thinned posterior). Reason: about 10 KB per fit over about 16,000 fits and routes
is of the order of 100 MB, too large for the repository; the per-draw files on scratch and in
`ignore/part5/` keep them.

### B. The NSEC in the SBC

The NSEC of `nsec()` is read against a reference set from the data: the lower `sig_val` (0.01)
quantile, type 7, of the posterior of the control mean at the control concentration. It is
therefore a data-dependent test quantity f(theta, y). Such quantities are valid in SBC (Modrák et
al. 2023, Bayesian Analysis): given y, the true theta and the posterior draws are exchangeable, so
the rank of f(theta, y) among f(theta_post, y), with the same y and so the same reference, is
uniform under a correct sampler. The true NSEC is where the true curve first falls below the fit's
own reference, read with `nsec()`'s own rule.

The rule at bd160b83 (`R/nsec.R`, `nsec_from_posterior()`, `nsec_decreasing_crossing()`), with the
defaults `sig_val = 0.01`, `resolution = 500`, `x_range = NA`, `x_control = "own"`,
`extrapolate = FALSE`:
- grid: `seq(min(x), max(x), length = 500)` on the fitted predictor (`prediction_grid()`), with
  `trials = 1` for a binomial response, so that the curve is a probability;
- control: the curve at `control_x()`, the lowest observed concentration (0 here);
- NSEC of a draw: the first index j with `d[j] >= 0` and `d[j+1] < 0`, where `d` is the curve
  minus the reference with the control prepended, interpolated linearly; if there is none, the
  control at or below the reference gives the control concentration (or censored above if the
  curve first rises and later exceeds the reference); otherwise censored above (`Inf`). Censored
  below (`-Inf`) does not arise with these defaults.

Implementation choices:
- `part5_fit_ranks()` takes the posterior NSEC from `nsec(fit, posterior = TRUE)` itself, and
  rebuilds it from the parameter draws (the `pred_*` curve on the grid, the reference as the 1%
  quantile of the control column, then `bayesnec:::nsec_from_posterior()`). The rebuilt reference
  is stored and used for the truth. Every fit records the comparison of the rebuilt and `nsec()`
  draws: `n`, `mismatch` (draws differing in censoring or by more than 1e-8) and `max_diff`.
  Checked locally before submission on two fits with all 4,000 NSEC draws finite (`nec4param`,
  Gaussian, `geo_r3_full` T1 dataset 1; `ecxll4`, binomial, 15 trials, T2 dataset 1): 0
  mismatches, largest difference 0, and the thinned draws equal `nsec()` at the ranked indices.
- Ties among censored values are broken at random as in Part 4. The tie-break uses Part 4's seed
  and order with the NSEC last, so that the Part 4 quantities of a repeated fit get Part 4's ranks.
- Cells: `nec4param`, `ecx4param`, `ecxll4`, `ecxwb1` and `ecxexp` at `R15_r2_p70`, `geo_r3_p70`
  and `geo_r3_full`, draws 1 to 200. They keep Part 4's cell names and `cell_index`, so the data
  and fit seeds are Part 4's, and read Part 4's prior files (copied into `part5/sbc/priors/` on the
  HPC). Part 4's compiled programs are hard-linked into Part 5's seed cache. The data of draw 1
  of `geo_r3_p70__ecxll4` were checked identical to Part 4's.
- Reproducibility: the collation compares every rank of these cells with Part 4's for the same
  draw, route and quantity (`repro`). Agreement is expected where the task ran on the same kind of
  node, not required.

### C. SBC at the binomial full-decline design

- Design: levels 0, 1/12, 1/6, 1/3, 2/3 and 1, one observation each, `binomial(link =
  "identity")`, uninformative priors.
- Equations: `nec4param` and `ecxll4` (the truths of T1 and T2), `ecxll3` and `nec3param` (the
  most weight there in Part 4), and `ecxsigm` (no divergences there).
- Scales: the concentration scale, as Part 4's pipeline, and `log_conc = log1p(conc / offset)`,
  as the three records with this design (R11, R13, R29) were fitted. Their offsets, divided by
  their highest tested concentration (`hpc/part4-offset.R`, job 951645), agree to two significant
  figures: 0.083 (`part5_binfull_offset`). The unrounded value stays in the key. On this scale the
  levels are about 0, 0.70, 1.10, 1.61, 2.20 and 2.57.
- Trials: 15 (the records) and 60 (the binomial median). 20 cells; target 300 draws each.

Implementation choices:
- `cell_index` 101 to 120, in the order of `part5_cells()` (equation fastest, then scale with
  `log1p` first, then trials with 15 first), fixes the seeds `7e8 + 1e4 k + i` (data) and
  `8e8 + 1e4 k + i` (fit), as in Part 4; the prior draws use `9e8 + k`.
- Priors: `get_priors()` for the equation on dataset 0 of `T1_binfull_r1_full` with the cell's
  trials and scale, `prior_type = "uninformative"`. Every parameter gets an explicit prior at the
  level of its non-linear parameter (`source = "user"`); the class-level rows that `brms` adds below
  them have an empty prior and inherit it. The priors are `top ~ beta(5, 2)`, `bot ~ beta(2, 5)`,
  `beta ~ normal(0, 5)`, `d ~ normal(0, 5)` for `ecxsigm`, and a lognormal on `nec` or `ec50`
  bounded to the tested range. On the concentration scale that lognormal is (−1.10, 0.71) on
  [0, 1]; on the `log1p` scale `get_priors()` gives (0.48, 0.43) on [0, 2.57]. Both are the
  priors with which the reanalysis was fitted on each scale, so they are kept.
- True values: as Part 4 (`sample_prior = "only"`, four chains of 2,000 iterations, every eighth
  of 4,000 draws). Because `top` and `bot` have beta priors on [0, 1], every drawn curve is a
  probability.
- Data: one `rbinom()` count per concentration with the drawn curve as its probability.
- Ranks: the parameters, the EC10, the range EC50, the NSEC and, for `nec4param` and
  `nec3param`, the `nec` parameter. On the `log1p` scale the EC values and NSEC are ranked on the
  fitted scale; the back-transformation is increasing, so the ranks are the same.
- The step share of a binomial dataset reads each count as a proportion of its trials.

### D. Pilot, size and order

- Prep (job 951659): the priors and prior draws of the 20 binomial cells, compiling their programs
  into the seed cache. Pilot (job 951660, after prep): draws 1 to 3 of each binomial cell and
  draws 1 to 2 of three NSEC cells (one per design), kept.
- Block size per cell: `floor(3600 / s)` draws, between 2 and 50, where s is the mean seconds per
  draw from the pilot (binomial cells) or from Part 4 scaled by the pilot's NSEC overhead (NSEC
  cells). Written to `hpc/part5-tasks/blocks.csv` by `hpc/part5-tasks.R`.
- Order of `sbc.txt`, cycling through the cells of each step block by block: (1) the `log1p`
  15-trial cells, draws 1 to 150, with the NSEC cells at `R15_r2_p70` and `geo_r3_p70`, draws 1
  to 150; then draws 151 to 300 of the `log1p` 15-trial cells and 151 to 200 of those NSEC cells;
  (2) the concentration-scale 15-trial cells, draws 1 to 150, with the NSEC cells at
  `geo_r3_full` (1 to 200); then the 60-trial cells, draws 1 to 150; (3) draws 151 to 300 of the
  concentration-scale 15-trial cells, then of the 60-trial cells. This reads D's priority (the
  `log1p` 15-trial cells and the two plateau NSEC designs complete first) as overriding C's "first
  150 of every cell first" for those cells only. If the run would pass about 08:00 AWST on
  24 November, draws are cut from step (3) first.
- Memory: 8 GB per task (Part 4's SBC tasks peaked at 7.5 GB over 40 draws; the cluster's free
  slots on 2026-11-23 were 8 GB), with `gc()` after each draw.

### E. Collation and scoring

`analysis/part5_collate.R` writes `data/part5/part5_tables.rds` (`sbc_cells`, `sbc_draws`,
`sbc_diag`, `sbc_ranks` in Part 4's format; `sbc_nsec`, `sbc_post`, `repro`, `meta`) and
`ignore/part5/part5_thin.rds`. The report (`analysis/part5.qmd`) follows the run and scores with
Part 4's rules: rank-based coverage with the exact expectation for L; bins by divergent share of
the same draw and route; uniformity never tested on a subset chosen by the truth, while a subset
chosen by the sampler's output (e.g. all posterior EC10 draws finite) is valid.

## The concentration axis of the simulated designs

RF ruled on 2026-11-24 that every simulated design is fitted on the axis the reanalysis would
choose for it, so that the pipeline is consistent. The axis is not a factor of the study and is
not compared anywhere in the manuscript. Code: `R/logaxis.R`, `hpc/logaxis-run.R`,
`hpc/logaxis-tasks.R`, `analysis/logaxis_collate.R`, `analysis/logaxis_check.R`; outputs on the
HPC under `/export/scratch/rfisher/divsens/logaxis/`, jobs named `la-`.

- Rule (`fit_axis()`): a design is fitted on `log1p(conc / offset)` when it has at least three
  distinct positive concentrations and the coefficient of variation of the successive gaps of
  `log(conc)` is lower than that of `conc`; otherwise against `conc`. The offset is the lowest
  positive level divided by (the median ratio of successive positive levels − 1).
  Implementation choice: gaps are taken between positive levels on both scales, since `log(0)`
  is undefined; including the control in the concentration gaps changes no decision here.
- Result (`logaxis_designs()`, the `designs` table of `data/logaxis/logaxis_tables.rds`): R15's
  levels stay on concentration (CV of gaps 0.55, against 0.66 on the log scale). The geometric
  levels are assigned the log axis with offset 1/16 (0.83 against 0), `binfull` with offset 1/12
  (0.55 against 0.23), and `gamlog` was already fitted on it (rule 1.54e-4, fitted at the
  records' 1.6e-4). The rule also assigns the log axis to Part 2's arm A design `D2` (0.77
  against 0.70, offset 0.375); it is not refitted, because the work set on 2026-11-24 covered the pipeline and SBC cells only.
- Pipeline: `geo_r3_p70`, `geo_r2_p70`, `geo_r3_full`, `geo_r3_p70_gam`, `binfull_r1_full` and
  `geo_r3_p70_bin` are refitted as `<cell>_log`, scenario indices 223 to 234
  (`logaxis_scenarios()`), with everything else as before. The offset is 1/16, except 0.083 at
  `binfull_r1_full`, the value of Part 5's binomial SBC cells. Truths follow `gamlog_r3_p70`:
  the threshold or EC50 at the same concentration, and `beta` chosen so that the EC10 is the
  concentration-axis truth's. Implementation choice: for the `ecxll4` truths the EC10 has two
  roots in `beta` on these axes, because a shallow curve that already declines at the control
  also reaches it; `logaxis_beta()` takes the steepest, which keeps the control mean at `top`
  (to six decimals) and reproduces the stored `beta` of `gamlog_r3_p70`. The true NEC and EC10
  equal the concentration-axis truths, and the true range EC50 is within 0.3% of them.
- SBC: Part 4's seven equations at `geo_r3_p70` and `geo_r3_full` on the log axis, cells
  `<design>_log__<equation>`, `cell_index` 201 to 214 (data seeds `7e8 + 1e4 k + i`, fit seeds
  `8e8 + 1e4 k + i`, prior draws `9e8 + k`), 500 draws each, scored as Part 5 does (the NSEC
  included). Priors are fixed from dataset 0 of the design's log-axis T1 scenario, with Part 4's
  prior on `sigma`. Implementation choice: the EC10, range EC50, NSEC and the `nec` and `ec50`
  parameters are returned to concentration before ranking (`dd$xform` in
  `part5_fit_ranks()`); the transformation is increasing, so the ranks are those on the
  fitted axis.
- Kept without refitting: `gamlog_r3_p70` (Part 4) and the `binfull` `log1p` SBC cells
  (Part 5). Superseded: the concentration-axis runs of the refitted pipeline cells, the SBC cells
  of Part 4 and the NSEC cells of Part 5 at the two geometric designs, and the `binfull`
  concentration-scale SBC cells of Part 5.

## Working rules

- Commit each step; never commit `private/` or a fit. Commit messages short, ending with the
  `Co-Authored-By` line given in the session.
- Prompt log in `prompts/divergence-sensitivity.md` here (git-ignored, main checkout).
- This workstation is heavily loaded; run only short checks locally, with `nice -n 19`.
- Prose in the reports follows `C:/Rworking/CLAUDE.md` section 12; run the `prose-check` skill on
  each report before calling it finished.
