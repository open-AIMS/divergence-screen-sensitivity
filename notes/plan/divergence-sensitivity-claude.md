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

Reporting scale (changed by the Part 1 session on 2026-11-20): 33 of the 51 records are
fitted on a column `log_conc = log1p(conc / offset)`, which is their recorded scale, and a
ratio of two estimates on that scale is not a ratio of concentrations. Their estimates are
taken on the concentration scale with `xform = function(z) offset * expm1(z)`, as the
reanalysis reported them, the offset being recovered from `conc` in the set's
`retained_data` (`reporting_scale()` in `R/average.R`); `conc_scale` is then the highest
tested `conc`. The other 18 records are fitted on `conc` and use the default. The `xform` is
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
  session on reading `R15`'s stored fit request, and accepted by the coordinating session the
  same day; no run at the `bnec()` defaults is made this weekend).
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

## Working rules

- Commit each step; never commit `private/` or a fit. Commit messages short, ending with the
  `Co-Authored-By` line given in the session.
- Prompt log in `prompts/divergence-sensitivity.md` here (git-ignored, main checkout).
- This workstation is heavily loaded; run only short checks locally, with `nice -n 19`.
- Prose in the reports follows `C:/Rworking/CLAUDE.md` section 12; run the `prose-check` skill on
  each report before calling it finished.
