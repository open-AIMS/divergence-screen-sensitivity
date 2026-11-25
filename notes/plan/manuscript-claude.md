# Specification for the manuscript and its added analyses

Companion to `manuscript-human.md`, which states each decision for RF. This
file is written for the sessions and agents that implement the analyses and
draft the manuscript. Read `CLAUDE.md`, `hpc/README.md`,
`notes/divergence-ruling.md` and `notes/literature_review.md` first.

## 1. Fixed conventions

- Rule under study: after the refit (`adapt_delta = 0.99`,
  `max_treedepth = 12`, 8,000 retained draws) of each equation failing
  `check_sampling()`, drop an equation failing Rhat > 1.01 or ESS < 400, or
  with more than 20% of retained draws divergent. Rule code `p20000` in the
  existing tables. Every analysis also gives results under `none` (Rhat and
  ESS only) and `p0125` (the `bayesnec` default).
- Axis: every design is fitted on the axis chosen by `fit_axis()` in
  `R/logaxis.R` (the reanalysis rule: log axis `log1p(conc / offset)` when the
  coefficient of variation of the successive log gaps of the positive levels is
  below that of the linear gaps; offset = lowest positive level / (median ratio
  − 1)). Estimates are returned to concentration before scoring. No analysis
  compares axes.
- Truths: T1 is `nec4param` (threshold 0.185) and T2 `ecxll4` (EC50
  0.214), with R15's control mean and rate of decline, plateau 0.70 of the
  control or full decline. On the log axis, truths follow `logaxis_beta()`:
  the same threshold or EC50 concentration, and `beta` chosen so that the EC10
  equals the concentration-axis truth's (steepest root).
- Priors: the reanalysis rule: regularising priors where any concentration
  has fewer than three observations, uninformative otherwise, fixed per design
  from one further dataset, as Parts 3–4 do. SBC priors are fixed per cell as
  in Parts 4–5, with Part 4's `sigma` prior where a Gaussian `sigma` exists.
- Scoring: errors are medians of log(estimate / truth), reported as
  percentages; a median with `p_cens >= 0.5` is beyond the tested range. SBC
  uses L = 99 draws; covered means rank 3–96 (expected 0.94); misses below are
  rank ≤ 2 and above rank ≥ 97. Chi-square on 10 rank bins only where n ≥ 50.
  Never subset on a function of the truth.
- Seeds: every scenario and SBC cell takes a new index that no existing
  one uses (existing: pipeline 1–234, SBC `cell_index` 1–120 and 201–214).
  Reserve: dense 301–320, families 321–340, `all` set 341–360, `beta` prior
  361–380, fine design 381–390, posterior SBC 401–460. Second SBC runs use the first run's seed plus
  7e8. Record the realised seeds in each collated table.
- HPC: `cpuq` only; array route `hpc/part3-hpc.sh array` with PART_DIR,
  PFX, TASKDIR, MAX_TASKS and PART3_ARRAY; `hpc/local.conf` overrides
  MAX_TASKS (throttle with `scontrol update JobId=<id> ArrayTaskThrottle=N`).
  Short time limits and modest memory requests backfill best. Same container
  image and `bayesnec` commit as the log-axis refit. Pilot each batch first;
  stop if more than 5% of fits fail or time per fit exceeds three times the
  nearest existing cell.
- Outputs: each analysis has `R/<name>.R`, `hpc/<name>-run.R` and
  `hpc/<name>-tasks.R` where needed, `analysis/<name>_collate.R`,
  `data/<name>/<name>_tables.rds` with the table structure of Parts 3–5, and
  `analysis/<name>_check.R`, which prints every number the manuscript quotes.
  No HTML report per analysis. Names: `dense`, `sbc2`, `postsbc`, `betaprior`,
  `families`, `stacking`.
- Privacy: records appear only as R01–R51. No record name, study code,
  source path, unscaled concentration or reanalysis repository name in tracked
  files, commits, job names or output paths.
- Git: one checkout, branch `main`; commit each step with explicit paths;
  push after the coordinating session has checked the batch.

## 2. Log-axis refit (in progress)

Specified in "The concentration axis of the simulated designs" in
`divergence-sensitivity-claude.md` (to be moved here when that file is
deleted) and implemented in `R/logaxis.R` (bf4df01). Pipeline cells
`geo_r2_p70`, `geo_r3_p70`, `geo_r3_full`, `geo_r3_p70_gam`, `geo_r3_p70_bin`,
`binfull_r1_full`; SBC cells `geo_r3_p70_log__*` and `geo_r3_full_log__*`.
Collated to `data/logaxis/logaxis_tables.rds`. After it lands, rerun
`analysis/ruling_evidence.R` with the log-axis cells replacing their
concentration-axis counterparts and update `notes/divergence-ruling.md`.

## 3. Second SBC runs (`sbc2`)

Purpose: group SBC ranks by a divergent share that is independent of the
ranked draws given the data.

- For every SBC dataset in the cells the manuscript uses, fit the equation a
  second time at the default sampler settings with seed + 7e8, and record its
  divergent share, Rhat and ESS. Rank the second run as well, so that the check
  is symmetric.
- Cells: `R15_r2_p70__*` (Part 4, 7 equations × 500); `geo_r3_p70_log__*` and
  `geo_r3_full_log__*` (7 × 500 each); `binfull_t15_log1p__*` and
  `binfull_t60_log1p__*` (5 × 300 each); and the new SBC cells of sections 5, 6
  and 8. The concentration-axis cells of `geo_r3_p70`, `geo_r3_full` and the
  `binfull` concentration cells are superseded and not rerun.
- Primary summary: coverage of EC10, range EC50, NEC and NSEC, and of `beta`,
  of the first run's ranks binned by the second run's divergent share, bins
  `c(-Inf, 0, 0.00125, 0.01, 0.05, 0.10, 0.20, 0.40, Inf)`, with Clopper–Pearson
  intervals. Report the own-run binning beside it.
- Justification: given y, the second run's sampler randomness is independent
  of the first run's draws, so conditioning on its divergent share preserves
  exchangeability of the truth and the first run's draws. The existing check
  (refit ranks binned by the default run's share, coordinator 2026-11-24) gave
  EC coverage 94.1–94.6% up to 20% and 92.2% at 20–40%; `beta` 74.9% at 20–40%.
- Done when the manuscript's calibration figure can be drawn from `sbc2`.

## 4. Posterior SBC on records (`postsbc`)

Purpose: test calibration conditional on observed data (Säilynoja et al. 2026,
`sailynoja2026` in the shared library; read the journal version for the
procedure and follow it).

- Procedure as the paper defines it. In outline: from the record's refitted
  fit of equation m, take posterior draws θ̃; for each, simulate new data ỹ at
  the record's design; fit m to the observed and new data together with the
  record's priors; rank θ̃ and the derived quantities (EC10, range EC50, NEC or
  NSEC) among the posterior draws. Confirm the size of ỹ and the handling of
  data-dependent quantities against the paper before the pilot.
- Records: about six that keep equations failing only on divergent transitions
  under the 20% rule, with those equations given at least 0.3 of the weight,
  covering the Gaussian, Gamma, binomial, negative binomial and beta-binomial
  families and both axes. Select by a stated rule from the `eq` tables of
  `data/part1/`, and record the rule.
- Equations: each equation of the record between 0.125% and 20% divergent after
  the refit. About 100 posterior-SBC fits per record and equation.
- Record fits are on the HPC (`fits/Rxx/{primary,refit,refit2}.rds` under the
  compendium's scratch directory); data come from the fitted object.
- Pilot on one record and one equation; report to the coordinator before the
  full run.
- Done when coverage by record and equation is tabulated beside the
  prior-averaged SBC of section 3.

## 5. Tighter prior on `beta` (`betaprior`)

Purpose: test whether a prior that keeps the decline within what the design
can resolve removes the divergences or the miscalibration.

- Current prior: normal(0, 5) on `beta` for every equation, both prior types,
  on `predev`, `release-3.0.0` and `dev` (`R/define_prior.R` `shape_scales`);
  group-level `beta` terms student_t(3, 0, 0.5). A fixed narrower prior was
  ruled out for the package in #535 (decision comment 2026-11-03;
  `notes/regularizing_shape_prior_sensitivity.md` on `predev`): a log rate
  shifts by −log(k) when the concentration units change by k. Do not test
  normal(0, 2).
- Design-derived prior (RF, 2026-11-24), two levels. Define the 90–10% width
  W of the decline (the concentration interval over which the response falls
  from 90% to 10% of its range) on the fitted axis. For the exponential-decay
  equations (`nec3param`, `nec4param`, `ecxexp`) W = ln(9) · exp(−`beta`); for
  the logistic equations (`ecx4param`, `ecxll3`, `ecxll4`) W = ln(81) ·
  exp(−`beta`); for `ecxwb1` and `ecxwb2` derive the constant from their
  formula (about 3.08). Set the band for W from the `nec4param` e-folding band,
  W in [ln(9) · gap_min / c, ln(9) · range], with c = 3 (strict) or c = 10
  (moderate), gap_min the smallest gap between tested levels and range the
  tested range, on the fitted axis. For each equation choose the normal prior on
  `beta` whose 95% interval maps onto that W band. Equations with no width
  mapping (`ecxll5`, `ecxsigm`, `necsigm`, `neclinhorme`, and any linear
  equation) keep normal(0, 5); list them. Record every derived prior per design.
  At R15's design the `nec4param` priors are normal(1.59, 0.81) (strict) and
  normal(2.19, 1.12) (moderate); R15's T1 truth (e-folding 0.033) is outside
  the strict 95% range and inside the moderate one.
- This is a sensitivity analysis, not a proposed default. Report the NEC first:
  capping the steepness limits how late in an untested gap the threshold can
  lie, so improved sampling alone does not show the estimates are unchanged
  (#535).
- Designs: `R15_r2_p70` (concentration axis) and `geo_r3_p70` (log axis), T1
  and T2, 50 datasets each, pipeline with all 11 rules, both routes. SBC for
  `nec4param`, `ecx4param`, `ecxll4` and `ecxwb1` at `geo_r3_p70`, 300 datasets
  each, under each tighter prior (truths drawn from it), with second runs. Run
  both levels everywhere.
- Report against the existing results at the same designs: divergent shares,
  weight removed by `p0125`, errors under `none`, `p0125` and `p20000`, and
  `beta` and EC coverage by divergent share.

## 6. Families and the full model set (`families`)

- Families: negative binomial and beta-binomial, the two record families not
  simulated. Design: the `geo_r3_p70` analogue (geometric levels, three
  observations, plateau 0.70, log axis). Dispersion from the median of the
  records of that family (negative binomial shape; beta-binomial `phi` and
  trials), read from the record fits and recorded on the normalised scale.
  Pipeline T1 and T2, 50 datasets each, both routes, all rules. SBC of the
  seven equations at 200 datasets each, both routes, with second runs. Equations
  that `bnec()` does not fit to a family are noted, as for Gamma.
- Full model set: the 24-equation `all` set at `R15_r2_p70` and `geo_r3_p70`
  (log axis), T1 and T2, 50 datasets each, both routes, all rules. Hormesis
  equations are kept; report the weight they receive.
- Beta and Poisson families are not simulated: no record uses them.

## 7. Stacking (`stacking`)

- First check whether the fitted model sets of the log-axis `geo_r3_p70` and
  the Part 3 `R15_r2_p70` cells are on the HPC with their pointwise
  log-likelihoods (or `loo` objects). If not, refit those 2 × 2 × 50 datasets
  saving them.
- For each dataset and route: pseudo-BMA-BB weights (as stored) and stacking
  weights (`loo::stacking_weights()` on the same pointwise elpd); the total
  weight on the six lower-asymptote equations under each; and the model average
  under `none`, `p0125` and `p20000` with stacking weights recomputed on the
  retained equations.
- Report errors and weight removed beside the pseudo-BMA results. No rule
  depends on this analysis.

## 8. Dense design (`dense`)

- Levels: a control plus 10 concentrations in a geometric series with the
  highest at 1 and ratio 1.565 (`dense_ratio`), three observations per level,
  fitted on log1p (offset 0.0314). The ratio is the middle of those between
  1.5 and 1.7 that put the most levels inside the 10–90% declines of the truths
  re-expressed on that axis (`dense_derivation()`): one inside each T1 decline and two inside each
  T2 decline, as against one in each for R15's design.
- The original requirement of three levels inside every decline at a ratio of
  1.5–1.7 cannot be met with these truths (RF, 2026-11-25). T1 falls from 90%
  to 10% of its range between 0.188 and 0.272–0.274 (a 1.44–1.46-fold rise in
  concentration) and T2 between 0.152–0.157 and 0.288–0.297 (1.84–1.96-fold),
  so three levels need a ratio of at most 1.20 (T1) or 1.36 (T2). Computed by
  the batch 1 agent and recomputed independently by the coordinator.
- Fine design (`fine`, RF 2026-11-25): a best case, as if a range-finding test
  had located the decline. A control plus 14 concentrations in a geometric
  series with the highest at 1 and ratio 1.16225 (`fine_ratio`; lowest
  0.1416), three observations per level, fitted on log1p (offset 0.873). The
  truths are re-expressed on its axis as `dense_scenarios()` does (same
  threshold or EC50, same EC10). Each T1 decline then contains three levels
  (0.1913, 0.2223, 0.2584; T1 falls over 0.1880 to 0.2621–0.2624) and each T2
  decline four; two levels lie below T1's threshold.
- The fine ratio is the middle of the contiguous range of ratios below 1.18
  (1.1605–1.1640 on a 0.0005 grid) at which every re-expressed T1 decline
  contains three levels, the rule used for the dense ratio
  (`fine_derivation()`). The plan first gave 1.18 with three levels below the
  threshold; the coordinator had read T1's decline from the dense design's
  axis (upper edge 0.272), and at 1.18 each T1 decline contains two levels.
  A pilot at 1.164 (jobs 957176, 957177) is set aside, unused, in
  `superseded-ratio-1.164/` on the HPC and in `ignore/dense/`;
  `dense_collate.R` refuses outputs whose truth differs from the current
  scenario.
- Fine design runs: model-average arm only, T1 and T2 × plateau and full
  decline, 50 datasets each, both routes, all rules, the `decline` set,
  uninformative priors. Seed indices 381–384. Collated into the `dense`
  tables. It has no single-equation arm, because those truths are defined
  relative to each design's own gap and so cannot show the effect of a finer
  series, and no SBC.
- Arms of the dense design:
  - single equation: `nec4param` alone, nine truths built as in Part 2's D1
    (threshold at a tested level, mid-way between two levels, and at 0.9 of the
    way to the next; k = 1, 3, 10 relative to that local gap), 100 datasets
    each, both routes, all rules;
  - model average: T1 and T2 × plateau and full decline, 50 datasets each, both
    routes, all rules, the `decline` set, uninformative priors (three
    observations everywhere);
  - SBC: the seven equations, 500 datasets each, both routes, with second runs.
- Report the dense and fine designs against R15's design: divergent shares by
  equation, weight removed by `p0125`, errors under `none`, `p0125` and
  `p20000`, and the share of fits above 20%; for the dense design also coverage
  by divergent share.

## 9. The manuscript

- Target journal: *Environmental Toxicology and Chemistry* (RF, 2026-11-24).
  Original article: at most 8,000 words, 40 references, 12 figures and tables
  together; the rest in the supplement. Disclose AI use (tool and version, how
  it was used, how the authors directed and checked it) in the Methods, not
  only the acknowledgements, which go to a separate title page under
  anonymised review.
- File `analysis/manuscript.qmd`, HTML, scientific-publication format:
  title, abstract, introduction, methods, results, discussion, data and code
  availability, references from the shared library via
  `analysis/references.bib`. Supplementary material as
  `analysis/manuscript_supplement.qmd`.
- Reads only `data/*/*_tables.rds`. Numbers come from the check scripts'
  functions, never typed.
- Results order: which equations diverge; the effect of screening on the model
  average (all designs, both routes); where divergences come from (D1); the
  calibration of divergent fits (`sbc2`); the dense design; the families and
  the full set; the `beta` prior; posterior SBC on records; the records under
  the rules. Stacking and the families' detail go to the supplement unless they
  change a conclusion.
- Figures planned: the designs; weight removed and EC50 error by rule; the D1
  ridge (from `ignore/coordinator/arm_a_explainer.R`); coverage by divergent
  share; dense against sparse; the records under the rules.
- Prose: `CLAUDE.md` section 12; load the `scientific-voice` skill before
  drafting and run the `prose-check` skill before calling a section finished.
- Not in the manuscript: the concentration-axis runs of the geometric designs,
  D2, the binomial concentration-axis SBC cells, and any comparison of axes.

## 10. Rejected alternatives

- D2 (an added concentration in R15's gap): the rule fits it on the log axis,
  so its comparison with D1 mixes the added concentration with a change of
  axis. The dense design asks the broader question.
- Comparing the log and concentration axes: the axis is part of the protocol
  (RF, 2026-11-24).
- The weight test of 2026-11-23: replaced by the 20% limit alone; reasons in
  `notes/divergence-ruling.md`.
- Grouping SBC fits by their own run's divergent share: kept only as a
  secondary summary (section 3).
