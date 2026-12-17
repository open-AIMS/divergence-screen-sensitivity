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
- Priors: every simulated design is fitted under both of `bnec()`'s prior
  sets, `"uninformative"` (the default) and `"regularizing"` (RF, 2026-11-25;
  section 10). The reanalysis's rule (regularising priors where any
  concentration has fewer than three observations) chose the set of each
  existing cell and is not followed further. Priors are fixed per design and
  set from one further dataset (dataset 0), as Parts 3–4 do. SBC priors are
  fixed per cell as in Parts 4–5, with Part 4's `sigma` prior where a Gaussian
  `sigma` exists.
- Scoring: errors are medians of log(estimate / truth), reported as
  percentages; a median with `p_cens >= 0.5` is beyond the tested range. SBC
  uses L = 99 draws; covered means rank 3–96 (expected 0.94); misses below are
  rank ≤ 2 and above rank ≥ 97. Chi-square on 10 rank bins only where n ≥ 50.
  Never subset on a function of the truth.
- Seeds: every scenario and SBC cell takes a new index that no existing
  one uses (existing: pipeline 1–234, SBC `cell_index` 1–120 and 201–214).
  Reserve: dense 301–320, families 321–340, `all` set 341–360, `beta` prior
  361–380, fine design 381–390, posterior SBC 401–460, prior-set variants
  501–600 (section 10), record refits 601–720 (section 11), `D1_r3` 721–740 (section 8). The families pipeline cells take
  321–328 and the `all` set 341–348; the 28 families SBC cells take
  `cell_index` 741–768, because within 321–360 the numbers not used by the
  pipeline cells are too few (section 6). Second SBC runs use the first
  run's seed plus 7e8.
  Record the realised seeds in each collated table.
- HPC: `cpuq` only; array route `hpc/part3-hpc.sh array` with PART_DIR,
  PFX, TASKDIR, MAX_TASKS and PART3_ARRAY; `hpc/local.conf` overrides
  MAX_TASKS (throttle with `scontrol update JobId=<id> ArrayTaskThrottle=N`).
  Short time limits and modest memory requests backfill best. Production runs
  use the `bayesnec` commit that contains the fix of #600, in the same
  container image; Parts 2–5 and the log-axis refit ran at bd160b83 and are
  brought to the new commit as section 11 states. Pilot each batch first;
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
Collated to `data/logaxis/logaxis_tables.rds` (40718b9, 2026-11-26: 600
datasets and 6,000 SBC draws at bd160b83, every guard passed, checked
independently from the raw outputs). `analysis/ruling_evidence.R` reads the
log-axis cells in place of their concentration-axis counterparts.
`notes/divergence-ruling.md` was updated with provisional numbers from
`ruling_evidence.R --provisional` (bd160b83 values, before the `ecxll5`
refits), and once more from `data/recfit` and `sbc2` (RF, 2026-11-26), so
that the first batch did not wait for the refits; no run in it depends on
which limit the evidence supports. The note gives its evidence separately for
each prior set (RF, 2026-11-26). It was updated from `data/recfit` and `sbc2`
on 2026-12-01, when RF kept the 20% limit; its record numbers remain those of
Part 1 until the record refits of section 11.

## 3. Second SBC runs (`sbc2`)

Purpose: group SBC ranks by a divergent share that is independent of the
ranked draws given the data.

- For every SBC dataset in the cells the manuscript uses, fit the equation a
  second time at the default sampler settings with seed + 7e8, and record its
  divergent share, Rhat and ESS. Rank the second run as well, so that the check
  is symmetric.
- Cells: `R15_r2_p70__*` (Part 4, 7 equations × 500); `geo_r3_p70_log__*` and
  `geo_r3_full_log__*` (7 × 500 each); `binfull_t15_log1p__*` and
  `binfull_t60_log1p__*` (5 × 300 each); and the new SBC cells of sections 8
  and 10. The second runs of the SBC cells of section 6 are made and collated
  within `families` (`families_tables.rds`), and those of section 5 will be
  collated when `betaprior` is built, not in `sbc2`. The concentration-axis
  cells of `geo_r3_p70`, `geo_r3_full` and the `binfull` concentration cells
  are superseded and not rerun.
- Primary summary: coverage of EC10, range EC50, NEC and NSEC, and of `beta`,
  of the first run's ranks binned by the second run's divergent share, bins
  `c(-Inf, 0, 0.00125, 0.01, 0.05, 0.10, 0.20, 0.40, Inf)`, with Clopper–Pearson
  intervals. Report the own-run binning beside it. Every summary is given
  separately for each prior set, and pools cells only within a set.
- At `R15_r2_p70` the first runs' NSEC ranks come from Part 5, where the NSEC
  of `ecx4param`, `ecxexp`, `ecxll4`, `ecxwb1` and `nec4param` was ranked at
  draws 1–200 only, and from the `ecxll5` refits of section 11, at all 500
  draws; `ecxwb2` has none. The first runs' NSEC summaries at that cell
  therefore cover this subset, whereas the second runs have NSEC ranks for all
  seven equations at all 500 draws.
- The stored `ecxll5` cells of section 11 take their first and second runs
  from its refits; no second run is paired with a first run made at
  bd160b83. The dense and prior-set `ecxll5` cells run at the production
  commit and take second runs here.
- Justification: given y, the second run's sampler randomness is independent
  of the first run's draws, so conditioning on its divergent share preserves
  exchangeability of the truth and the first run's draws. The existing check
  (refit ranks binned by the default run's share, coordinator 2026-11-24) gave
  EC coverage 94.1–94.6% up to 20% and 92.2% at 20–40%; `beta` 74.9% at 20–40%.
- Done when the manuscript's calibration figure can be drawn from `sbc2`.

## 4. Posterior SBC on records (`postsbc`)

Not run (RF, 2026-12-14): no further fitting, as for the second-seed refit of
the 25 records (section 11). The article states the omission as a limitation.
The specification below is kept as the record of what was planned.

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
  families and both axes. Select by a stated rule from the `eq` tables of the
  record refits of section 11, and record the rule.
- Equations: each equation of the record between 0.125% and 20% divergent after
  the refit. About 100 posterior-SBC fits per record and equation.
- Fits: the record refits of section 11, under each prior set; every selected
  record and equation is run under both sets, with that set's priors. The
  refits are on the HPC; data come from the fitted object.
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
- Prior set: the default (`"uninformative"`) set only. Both sets give `beta`
  normal(0, 5), so the design-derived prior replaces the same entry in either,
  and the comparison is made against the default-set results at each design
  (at `R15_r2_p70`, its default-set variant from section 10).
- Designs: `R15_r2_p70` (concentration axis) and `geo_r3_p70` (log axis), T1
  and T2, 50 datasets each, pipeline with all 11 rules, both routes. SBC for
  `nec4param`, `ecx4param`, `ecxll4` and `ecxwb1` at `geo_r3_p70`, 300 datasets
  each, under each tighter prior (truths drawn from it), with second runs. Run
  both levels everywhere.
- Report against the existing results at the same designs: divergent shares,
  weight removed by `p0125`, errors under `none`, `p0125` and `p20000`, and
  `beta` and EC coverage by divergent share.

The implementation (2026-12-03) is `R/betaprior.R`, `hpc/betaprior-run.R`,
`hpc/betaprior-tasks.R`, `analysis/betaprior_collate.R` and
`analysis/betaprior_check.R`, with a `beta_prior` entry of the SBC design that
`part5_sbc_prior()` reads. The choices made in implementing it, each with its
reason:

- Width constants (`betaprior_width`): ln 9 for `nec3param`, `nec4param` and
  `ecxexp`; ln 81 for `ecx4param`, `ecxll3` and `ecxll4`; ln(ln 10) −
  ln(−ln 0.9) = 3.0844 for `ecxwb1` and `ecxwb2`, and also for `ecxwb1p3` and
  `ecxwb2p3`, which the list above omits: they are the same curves with the
  lower asymptote fixed at 0, so `beta` sets their width in the same way. The
  collate stops if any constant differs by more than 1e-8 from the width
  found on `bayesnec`'s `pred_<equation>()` curve at `beta` = 0
  (`betaprior_width_numeric()`). The decline set's other equations keep their
  priors: `neclin`, `ecxlin` and `ecxflat` have no `beta`, and the widths of
  `ecxsigm` and `ecxll5` also depend on `d` or `f`. `necsigm` and
  `neclinhorme` are not in the decline set.
- The prior: at a design and level every mapped equation has the same SD,
  ln(c · range / gap_min) / (2 × 1.96), and a mean that differs between
  equations by ln(K / ln 9). R15_r2_p70 (concentration axis, smallest gap
  0.125, range 1): `nec4param` normal(1.589, 0.811) strict and normal(2.190,
  1.121) moderate, as above. geo_r3_p70_log (log1p axis, smallest gap 0.405,
  range 2.833): normal(0.480, 0.776) and normal(1.082, 1.083). Every prior is
  in the table `beta_priors`. The replaced entry must be the one
  `normal(0, 5)` on `beta` (`betaprior_replace()` stops otherwise).
- Comparators and seeds: scenarios
  `T{1,2}_{R15_r2_p70,geo_r3_p70_log}_{strict,moderate}`, indices 361–368,
  which fix the averaging seeds. Each fits its comparator's datasets
  (`data_index` 101–102 and 223–224) with its comparator's fit seeds
  (`fit_index` 501–502 for `T{1,2}_R15_r2_p70_uninf`, 223–224 for the stored
  `T{1,2}_geo_r3_p70_log`), so that an equation whose prior is unchanged is
  fitted exactly as the comparator fitted it, as the `all` set's decline
  equations were (section 6). A difference from the comparator then comes from
  the prior on `beta` and from the resampling of the model average, whose
  seeds (`part3_avg_seeds()`) come from the scenario's own index. The collate checks each dataset against the comparator's stored
  dataset and the unchanged equations' diagnostics and stages on both routes
  against the comparator's output (`families_comparator_match(models = )`).
  Fixed priors are the comparator's, from the same dataset 0, with `beta`
  replaced. Each output stores every rule's weights (`families_rule_weights`),
  so the collate rebuilds them as for families. 50 datasets per scenario: the
  R15 comparator has 100, and the check reads its first 50.
- SBC: cells `geo_r3_p70_log_{strict,moderate}__<equation>`, `cell_index`
  369–376, 300 draws, with second runs (route D), fixed priors from dataset 0
  of `T1_geo_r3_p70_log` with Part 4's `sigma` prior and the derived prior on
  `beta` (put in by `part5_sbc_prior()` through `betaprior_replace()`), and
  truths drawn from that prior. The comparators are the stored
  cells `geo_r3_p70_log__<equation>` (500 draws, normal(0, 5)), read with
  their second runs from `paired` in `data/sbc2`.
- Task files (`hpc/betaprior-tasks/`): `prep.txt`; pilots `pilot_pipe1.txt`
  (dataset 1 of each scenario, compiling into the seed cache),
  `pilot_pipe2.txt` (datasets 2–3), `pilot_sbc.txt` and `pilot_sbc2.txt`
  (draws 1–10); production `pipe.txt`, `sbc.txt` and `sbc2.txt`, written from
  the pilot means. Estimates before the pilot, from the default-set R15
  variant and the regularising variants of geo_r3_p70_log
  (`hpc/priorset-tasks/blocks.csv`, `hpc/sbc2-tasks/blocks_priorset.csv`):
  pilot 9.9 task-hours, production 153 (pipeline 98, first SBC runs 45,
  second runs 11). RF's ruling (2026-12-03): the production arrays wait for
  her agreement on the size the pilot gives.
- Pilot (jobs 968501, 968502, 968511, 968512 and 968516, 2026-12-03, code of
  d68b80e): every task completed, with no fit or refit error in the 24
  pipeline datasets or the 80 first and 80 second SBC runs. The collate
  (`--partial`) passed every guard; all 24 datasets equal the comparator's,
  and in all 24 the unchanged equations have the comparator's diagnostics and
  stages on both routes. It needed `R/part2_fit.R` to rebuild the R15 priors,
  added before the pilot was collated. A pipeline dataset took 577–639 s
  (datasets 2–3), against 643–1,127 s estimated; a first SBC run 16–44 s and a
  second 16–18 s. Peak memory 17.1 GiB (pipeline) and 1.8 GiB (SBC). From the
  pilot means: `pipe.txt` 96 tasks, 64.6 task-hours, 2:30 and 22 GB a task;
  `sbc.txt` 48 tasks, 14.3 task-hours, 2:30 and 6 GB; `sbc2.txt` 48 tasks,
  11.2 task-hours, 1:30 and 6 GB, after `sbc.txt`: 90 task-hours in all.
- Production (RF agreed the 90 task-hours, 2026-12-03; jobs 968594 pipeline,
  968603 first SBC runs, gate 968604, 968605 second runs; code of 3dd0985):
  193 of 193 tasks completed, peaks 20.5 GiB (pipeline) and 5.5 GiB (SBC).
  The full collation (400 pipeline datasets, 2,400 first and 2,400 second SBC
  runs) passed every guard, with no fit or refit error; all 400 datasets equal
  the comparator's, and in all 400 the unchanged equations were fitted as the
  comparator fitted them.
- Review (2026-12-03) by an agent that had not written the code. It
  recomputed the priors from the formula and the width constants from
  `bayesnec`'s curves, and confirmed the priors stored with every output, the
  datasets and seeds, that the SBC truths follow the derived prior
  (Kolmogorov–Smirnov p 0.15–0.92, against 1e-42 or less for normal(0, 5)),
  the second-run seeds, the table counts, and every median below. It found no
  defect. After it, `part5_sbc_prior()` replaces the prior through
  `betaprior_replace()`, which also checks the entry it replaces (the
  re-collated tables are identical), and the check script prints the
  position of each true `beta` in its derived prior and the conditional SBC
  comparison below.
- Position of the truths (`betaprior_check.R`): both T1 truths (`nec4param`)
  are outside the strict 95% interval, at z = 2.26 (R15, `beta` 3.42) and
  2.02 (geo_r3_p70_log, 2.05 on the log1p axis), and inside the moderate one
  (z = 1.10 and 0.89). Both T2 truths (`ecxll4`) are inside both (z 0.43 to
  1.58).
- Pipeline result (50 datasets a scenario, primary route, median errors).
  Under rule p0125 the T1 NEC error is −12% (strict) and +11% (moderate) at
  R15, against +177% under normal(0, 5), and −24% and −28% at
  geo_r3_p70_log, against −57%; p0125 removes a median weight of 0.36 and
  0.82 (R15) and 0.20 and 0.67 (geo_r3_p70_log), against 1.00. Under rule
  none the T1 NEC error is −11% and −8% at R15, against −1%, and −23% and
  −17% at geo_r3_p70_log, against −10%. The T2 EC10 error under rule none is
  −5% and −2% at R15, against +2%, and −13% and −9% at geo_r3_p70_log,
  against −9%. Under rule p20000 the errors under each derived prior are
  within 3 points of its errors under rule none.
- SBC result (300 draws a cell, first run, default route). The share of fits
  more than 20% divergent is 0 under the strict prior for all four equations
  and, under the moderate prior, 0.020 for `nec4param` and 0 for the others,
  against 0.128 (`nec4param`), 0.206 (`ecx4param`), 0.250 (`ecxll4`) and
  0.254 (`ecxwb1`) under normal(0, 5). The derived-prior cells also draw their
  truths from the derived prior, so the check script splits the normal(0, 5)
  runs by whether their true `beta` is inside each derived prior's 95%
  interval: inside the moderate interval the share is still 0.110, 0.183,
  0.151 and 0.155, and inside the strict interval 0.068, 0.071, 0.043 and
  0.009. Most of the reduction therefore comes from the prior used in the
  fit, not from the narrower range of truths.
- Overall SBC coverage of `beta` (first run, default route, rank 3 to 96,
  0.94 expected): 0.930 to 0.960 under the derived priors (four equations,
  two levels, 300 runs each), against 0.846 (`ecx4param`), 0.824
  (`ecxll4`), 0.860 (`ecxwb1`) and 0.940 (`nec4param`) under normal(0, 5)
  (500 runs each).
- Ruling (RF, 2026-12-04): these results are reported in full in the
  manuscript, with a discussion of their possible reasons. How to present them
  is not a decision: the evidence is documented first, then the reasons it
  supports.
- Evidence for the reasons (`betaprior_check.R`, tables added 2026-12-04 from the collated tables and `data/betaprior/betaprior_beta.rds`; no new fits). Primary route, 50 datasets a scenario.
  - Lower-asymptote equations (`stacking_lower`: `nec4param`, `ecx4param`,
    `ecxll4`, `ecxll5`, `ecxwb1`, `ecxwb2`). Share of datasets in which at
    least one passes p0125 and rule none: 0.02, 0.02, 0.00 and 0.02 under
    normal(0, 5) (R15 T1, R15 T2, geo T1, geo T2); 1.00 in all four under
    strict; 0.60, 0.78, 0.64 and 0.92 under moderate. Median weight before
    screening of those that pass: 0.59 to 0.81 (strict), 0.17 to 0.59
    (moderate). Median T1 NEC error of `ecxexp` under normal(0, 5): +147%
    (R15) and −69% (geo); of `nec3param`: +34% and −50%.
  - Per-equation T1 NEC (the NSEC for an equation without a threshold),
    paired with normal(0, 5) on the same dataset. `nec4param`:
    100 * (exp(median log difference) − 1) = −21.3 and −12.8 (R15 strict,
    moderate), −17.4 and −9.3 (geo); lower in 50, 49, 50 and 50 of 50
    datasets. `ecx4param`, `ecxll4`, `ecxwb1`, `ecxwb2`: lower in 0.88 to
    1.00 of datasets, median log changes −6 to −19 (x 100). `ecxll5`:
    identical. `nec3param` (median weight below 1e-3) is higher. Median
    weight of `nec4param`: 0.19 to 0.24 under every prior.
  - Paired changes of the model average, rule none, primary (log x 100):
    strict NEC −13, EC10 −9, range EC50 −2 (R15) and −15, −6, −1 (geo);
    moderate −9, −5, −2 and −7, −2, 0.
  - Width of the true decline from 90% to 10% of the range (K exp(−beta), on
    the fitted axis) against the smallest gap: T1 0.072 against 0.125 (R15)
    and 0.283 against 0.4055 (geo); T2 0.124 and 0.467.
  - Prior mass above the true `beta`: T1 strict 0.012 (R15) and 0.022 (geo),
    moderate 0.136 and 0.187, normal(0, 5) 0.247 and 0.341; T2 strict 0.057
    and 0.084, moderate 0.271 and 0.334, normal(0, 5) 0.238 and 0.327.
- Possible reasons, for the discussion (manuscript discussion item 5).
  1. The screen changes the estimates less because a lower-asymptote
     equation survives it: under normal(0, 5) all six fail p0125 in 49 or 50
     of 50 datasets, and the weight is renormalised over equations declining
     towards zero; under strict at least one passes in every dataset, under
     moderate in 60% to 92%.
  2. Without a screen the NEC is lower because the NEC or NSEC of each equation
     fitted with the derived prior is lower (paired, 88% to 100% of datasets),
     not through a change of weights; per-equation estimates do not depend on
     the averaging seeds, so resampling does not explain it.
  3. Mechanism, tested on the posterior of `beta` (bullet below): the D1 ridge.
     The T1 decline is narrower than the smallest gap, so `beta` is bounded by
     the data from below only and the posterior above that bound follows the
     prior; with most prior mass below the truth, the fitted curves are
     shallower and their thresholds earlier. Consistent with the order NEC >
     EC10 > range EC50 of the changes, and with the order of the NEC bias
     across priors matching the prior mass above the truth (not inclusion in
     the 95% range).
  4. T2: its declines are about as wide as the smallest gap (R15) or wider
     (geo), so `beta` is bounded by the data on both sides (`ecxll4` posterior
     q95 under normal(0, 5) 6.21 and 5.49, against 10.56 and 10.23 for the
     cut-off prior). The posterior medians of `beta` are still lower under the
     derived priors (`ecxll4` lower in 0.82 to 1.00 of paired datasets).
     Possible reason for R15's T2 EC10 change under moderate (−5, prior mass
     above truth 0.271 against 0.238): with `beta` bounded on both sides, the
     posterior depends on the slope of the prior density across the allowed
     range (falling for the derived priors, nearly flat for normal(0, 5)), not
     on the mass above the truth.
  5. The bias cannot appear in SBC, because its truths are drawn from the
     fitting prior.
- Posterior of `beta` in the stored primary fits (2026-12-04; RF agreed to read
  them as no fitting is needed). `hpc/betaprior-beta.R` (task file
  `hpc/betaprior-tasks/beta.txt`, from `hpc/betaprior-beta-tasks.R`; code of
  5d1fd8c, job 968897, 12 tasks of about 60 s and 0.5 GB) read the 400
  betaprior fits and the comparators' datasets 1-50
  (`priorset/fits/T*_R15_r2_p70_uninf`, `logaxis/fits/T*_geo_r3_p70_log`), and
  wrote per fit and equation the quantiles of `beta` and `nec` on the fitted
  axis and their Spearman correlation over the draws.
  `analysis/betaprior_beta_collate.R` collated them to
  `data/betaprior/betaprior_beta.rds` (8,966 rows, 600 fits); it checks
  completeness and that every prior on `beta` equals the collated `priors`
  (normal(0, 5) for comparators). The stored log-axis comparator fits lack
  `ecxll5` in 16 and 18 datasets (fitted before the `ecxll5` fix); `ecxll5`
  does not receive the derived prior. Predictions stated before the data were
  fetched: (1) the lower tail of `nec4param`'s `beta` similar across priors and
  the upper tail following the prior; (2) posterior medians below the truth and
  below the paired normal(0, 5) median under the derived priors; (3) positive
  within-fit correlation of `beta` and `nec`; (4) paired changes in `beta` and
  `nec` positively associated; (5) `ecxll4` (T2) less prior-dependent. Results
  (`betaprior_check.R`): (1) T1 `nec4param` median q05 / q95: R15 2.34 / 10.50
  (normal(0, 5)), 2.10 / 4.40 (moderate), 1.73 / 3.49 (strict); geo 0.95 /
  9.27, 0.78 / 2.87, 0.56 / 2.08. If the posterior were the prior cut off below
  a limit, each fit's q05 gives its q95 (`q95_cut`): median 10.62 and 10.04
  under normal(0, 5), against 10.50 and 9.27 observed. (2) Median below the
  truth: strict 1.00 and 1.00, moderate 0.78 and 0.82, normal(0, 5) 0.12 and
  0.30; 90% interval includes the truth in 0.60 and 0.62 (strict), 0.98 and
  1.00 (moderate), 0.86 and 0.98 (normal(0, 5)); paired, lower under the
  derived prior in 0.90 to 1.00 of datasets for each of `nec4param`,
  `ecx4param`, `ecxll4`, `ecxwb1`, `ecxwb2` (median change −0.52 to −2.10). (3)
  Positive in 299 of 300 T1 fits, median 0.39 to 0.69. (4) Spearman 0.20 to
  0.68 (T1), 0.38 to 0.86 (T2). (5) `ecxll4` q95 under normal(0, 5) 6.21 and
  5.49 against `q95_cut` 10.56 and 10.23. Under normal(0, 5) the posterior
  median of `beta` exceeds the truth in 0.88 and 0.70 of T1 datasets, yet
  `nec4param`'s NEC error is 0% and −8%. Explanation (`betaprior_check.R`, NEC
  position table): under normal(0, 5) the posterior of `nec` spans the gap
  containing the true threshold (median q05 / q50 / q95 at −0.01 / 0.47 / 0.92
  of the gap at R15, 0.00 / 0.42 / 0.90 at geo), and the true thresholds are at
  0.48 and 0.54. Strict: 0.16 and 0.15 (median q50); moderate 0.28 and 0.27.
  Part 2 arm A (D1, `nec4param` alone, primary, 100 datasets a cell, bd160b83):
  the median NEC is 0.191 to 0.194 for k = 3 and 10 with the threshold at lo or
  mid, and for k = 10 at hi; errors lo +53%, mid +2%, hi (k = 10) −19%; hi k =
  3 gives 0.342 (+44%), its decline continuing past c2. So the small NEC error
  under normal(0, 5) depends on the threshold being near the middle of the gap.
- Not tested: each design has one T1 truth, so the dependence of the bias on
  the true steepness is not measured; nor were the derived priors run with the
  threshold elsewhere in the gap (they place it earlier, so they would be
  expected to do better than normal(0, 5) near the start of the gap and worse
  near its end). RF (2026-12-04): truths of other steepness are not run unless
  a reviewer asks. The threshold-position point was found afterwards and is
  put to RF with the same recommendation.
- Synthesis, for the discussion: the divergences under normal(0, 5) and the
  bias under the derived priors have one source: a decline between two tested
  concentrations, whose steepness is bounded by the data from below only. In
  these two designs the NEC closest to the truth was under normal(0, 5) with
  rule none or p20000: −1% and 0% (R15), −10% and −9% (geo), which depends on
  the true threshold being near the middle of the gap; within the gap the
  estimate is set by the prior.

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
- Both prior sets (section 10) for every cell of this section, pipeline and
  SBC alike.

The implementation is `R/families.R`, `hpc/families-run.R`,
`hpc/families-tasks.R`, `analysis/families_dispersion.R`,
`analysis/families_collate.R` and `analysis/families_check.R`. The choices
made in implementing it, each with its reason:

- Dispersion (`analysis/families_dispersion.R`, `data/families/dispersion.csv`).
  For each record of the family, the posterior median of `shape` or `phi` of
  the highest-weight equation of its primary fit, as Part 3 read the Gamma
  shape (`part3_record_shape()`). The four negative binomial records were
  fitted with `rate()`, under which brms gives a count of mean
  `mu * denom` the shape `shape * denom`. The simulated design has no exposure
  term, so its shape is the count-level shape at each record's median
  denominator: 3.1, 482, 7.9 and 24.1 for R01, R20, R21 and R33, median 16
  (the fitted shapes alone have median 6.8, which would give a control
  coefficient of variation of about 0.38 against 0.25; RF chose the
  count-level shape on 2026-11-26). The control mean count is the
  median of the records' observed control means, 736, taken as 740. The
  beta-binomial records (R07, R10, R14, R22, R23) give `phi` 9.7, 31.1, 110.1,
  28.0 and 8.5, median 28, and median trials 100. The beta-binomial control
  mean is `part4_binomial_top` (0.95), as in the binomial designs. Values are
  rounded to two significant figures, as the Gamma offset was; the script
  stops if `families_nb` or `families_bb` differs from the records. None of
  these depends on the concentration scale. All nine records use the
  identity link, as the designs do.
- Truths: T1 and T2 of `geo_r3_p70_log` with `top` and `bot` multiplied by
  one factor to give the family's control mean, which leaves every absolute
  ECx and the log-axis `beta` unchanged (`families_scenarios()` stops
  otherwise). The beta-binomial truths equal those of `geo_r3_p70_bin_log`.
  Data are drawn in brms's parameterisations: `rnbinom(size = shape, mu)`, and
  a beta of mean `mu` and precision `phi` followed by `rbinom(trials, p)`.
- Equations: `bnec()` fits neither `neclin` nor `ecxlin` to a negative
  binomial or beta-binomial response with the identity link, so each decline
  set has 13 equations, as Gamma's has (`get_priors()` at the production
  commit; the collated `fits` table records `not_fitted` for every dataset).
  All seven SBC equations are fitted to both families. The `all` set is fitted
  to Gaussian data only, where all 24 equations are fitted.
- Names and seeds: pipeline cells `geo_r3_p70_nb_log`, `geo_r3_p70_bb_log`,
  `R15_r2_p70_all` and `geo_r3_p70_all_log`, each with `_uninf` and `_reg`;
  indices 321–324 and 325–328 for the families under the default and
  regularising sets, 341–344 and 345–348 for the `all` set. Each `all` cell
  is fitted with its comparator's fit seeds (`fit_index`: 101–102 for
  `R15_r2_p70_all_reg`, 501–502 for `R15_r2_p70_all_uninf`, 223–224 for
  `geo_r3_p70_all_log_uninf`, 511–512 for `geo_r3_p70_all_log_reg`), and
  takes its averaging seeds from its own index, because its 24 equations are
  weighted differently from the comparator's 15 whatever the seeds (the
  review of section 12 item 7; coordinator, 2026-11-26). SBC cells
  `geo_r3_p70_{nb,bb}_log_{uninf,reg}__<equation>`, `cell_index` 741–768.
- Datasets: the regularising family cells fit the default cells' datasets
  (`data_index`), as the variants of section 10 do. Both `all` cells fit the
  stored decline cell's datasets (datasets 1–50 of `B_T1` and `B_T2`, and of
  `T1_geo_r3_p70_log` and `T2_geo_r3_p70_log`), so that each is compared with
  the decline set under the same prior set on the same datasets
  (`comparator`: the stored cell or its section 10 variant). With the
  comparator's fit seeds, priors and data, `bnec()` fits each decline
  equation of the `all` set exactly as the comparator fitted it, so the
  comparison differs only in the equation set (evidence in section 12).
- Priors: fixed per scenario from dataset 0, as Parts 3–4 fix them; the
  regularising cells share the default cells' dataset 0. The pipeline leaves
  `shape` and `phi` to brms's defaults (inv_gamma(0.4, 0.3) and
  gamma(0.01, 0.01)), as `bnec()` leaves them for a user. The SBC cells add
  lognormal(log 16, 0.5) on `shape` and lognormal(log 28, 0.5) on `phi`,
  because truths drawn from brms's defaults would give data far noisier than
  any record, the reason Part 4 set its `sigma` prior. `shape` and `phi` are
  drawn as truths and ranked.
- Weights: a rule's average reweights the retained equations, and the
  pipeline outputs kept only the unscreened weights. The families pipeline
  also stores the weight each rule's average gave each equation (`weights`),
  rebuilt from the same seeds and pointwise elpd by
  `part3_run_rep(extra = families_rule_weights)` and checked against each
  average's draw seed, so that the weight of the eight hormesis equations can
  be reported under every rule. Each output also keeps, by route, every
  equation's pointwise LOO elpd (`lpd`) and the weighting method
  (`weight_controls`), from which the collate rebuilds the weights and draw
  seed of every reweighted average.
- Second runs (section 3): made and collated within `families` (route D,
  `sbc/second/`, `sbc2_one()`), not by adding the cells to `sbc2_cells()`,
  so that the code and tables of batch 1's `sbc2` do not change.
  They are collated into `families_tables.rds` in the form of sbc2's tables
  (`sbc2_draws`, `sbc2_diag`, `sbc2_ranks`, `sbc2_nsec`, `paired`).
- Guards (`analysis/families_collate.R`): every pipeline output's stored
  scenario (including `phi`, `model_set` and `fit_index`), truth, index, fit
  and data seeds, data and averaging seeds against the definition; every
  pipeline and SBC prior file against a prior rebuilt now; within each
  output (`families_output_problems()`), every rule once on each route, every
  fitted equation on each route, `div_ratio` equal to `n_div / ndraws`, the
  equations each rule drops equal to those it fails, `n_pass`, `status` and
  `weight_removed` following from them, the weights of a rule that drops
  nothing equal to the stored ones, and those of a reweighted rule and its
  draw seed rebuilt; every SBC draw's truth, data, seeds, prior set, cell
  fields, ranks (between the thinned draws below the truth and those plus
  ties) and divergent shares, and the same for every second run, whose data
  must also equal its first run's; the production commit of every output and
  prior file; and the number of datasets (50) and draws (200) of every cell.
  Each `all` dataset's data are compared with the stored decline cell's
  (`ignore/part2/armB/`, `ignore/logaxis/`), and its decline equations'
  diagnostics and stages on both routes with the comparator's output
  (`ignore/recfit/out/`, `ignore/priorset/out/`). `--partial`, for the pilot
  only, lets incomplete cells, comparators not fetched and second runs made
  before their first pass with a message, records `partial` in the tables'
  `meta`, and without an output file writes beside the fetched outputs, not
  to `data/`; `analysis/families_check.R` refuses a partial table unless run
  with `--partial`, and requires complete prior-set comparators in
  `data/priorset`. The collate also confirms that `data/families/dispersion.csv`
  gives the values in `R/families.R`. A pipeline estimate that a rule's
  average gives cannot be rebuilt without the fits, which stay on the HPC.
- Task files (`hpc/families-tasks/`): `prep.txt`; pilots `pilot_pipe1.txt` and
  `pilot_all1.txt` (dataset 1 of each scenario, compiling into the seed
  cache), `pilot_pipe2.txt` and `pilot_all2.txt` (datasets 2–3),
  `pilot_sbc.txt` and `pilot_sbc2.txt` (draws 1–10 of each cell); production
  `pipe.txt`, `pipe_all.txt`, `sbc.txt` and `sbc2.txt`. The `all` set has
  files of its own because it fits 24 equations and needs the most memory.
  Before the pilot, blocks and requests were estimates from the nearest
  existing cells: about 28 task-hours for the pilot and 383 for production
  (pipeline 105, `all` set 156, first SBC runs 94, second runs 27). The
  pilot (jobs 958515–958521, run on 2026-11-27 at 3f2557b) took 39 task-hours.
  Its first SBC runs of the four `nec4param` cells of `geo_r3_p70` took
  13–945 s a draw, with cell means of 312–400 s against an estimate of
  128 s, and two of those tasks reached their one-hour limit and were
  completed by a rerun (960037). The blocks (`blocks.csv`) now come from the pilot means,
  without dataset 1 of a scenario, and each leaves a minute of its hour for
  compiling; the requests (`requests.csv`) come from the pilot peaks, with
  time limits 1.5 times those of the general rule (section 12, item 9). The
  production files start at dataset 4 and draw 11 and total about 587
  task-hours (pipeline 150, `all` set 250, first SBC runs 156, second runs
  31), four CPUs a task. `pilot.csv` now gives the pilot's size under the
  pilot means; the limits it was submitted with are those of 3f2557b.
- Production (jobs 963097, 963099, 963110 and 963112, 2026-11-30 to
  2026-12-01, code of 3f2557b): every task completed within its limit. The
  longest took 89 of 180 minutes (`pipe.txt`), 126 of 240 (`pipe_all.txt`),
  135 of 180 (`sbc.txt`) and 21 of 150 (`sbc2.txt`), and the four arrays
  used 624 task-hours by sacct, against 587 estimated. The rerun of
  `sbc.txt` queued in advance (963108) found every first run written and
  fitted nothing. The outputs were collated in full on 2026-12-02
  (`data/families/families_tables.rds`) and checked by an agent that wrote
  none of the code. It rebuilt every table from the raw outputs without
  `R/` (largest difference 0), rebuilt the weights of the 16,407 reweighted
  averages from `lpd` with `loo::pseudobma_weights()`, simulated the 800
  datasets again from their seeds, and reproduced all 1,347 printed rows of
  `analysis/families_check.R`.
- Low-noise negative binomial cell (RF, 2026-12-03). Under rule none the
  median NEC error of `geo_r3_p70_nb_log` was +88% (primary) and +91% (refit)
  under the regularising set and +142% and +172% under the default set,
  against −7 to −10% for the Gaussian, Gamma, binomial and beta-binomial cells
  of `geo_r3_p70_log` (T1, default route; the cell's EC10 error is 0 to +5%
  and its EC50 error −5 to −6%; `families_check.R` of 2026-12-02). Rule none
  drops no equation for its divergent transitions, only those with Rhat above
  1.01 or ESS below 400 (`R/rules.R`). On the refit route it removed no weight
  in 46 and 45 of the 50 T1 datasets (regularising, default set) and at most
  13% in the rest, and the error there was +91% and +172%, so the divergence
  screen does not produce it. The truth is correct (NEC
  0.1846), and the error comes from NSEC equations that place the NSEC late
  (coordinator's reading of the fits, 2026-12-02). The control
  coefficient of variation (`families_control_cv()`) is 0.253 at shape 16,
  against 0.044–0.046 (Gaussian, Gamma), 0.030 (binomial) and 0.048
  (beta-binomial). RF chose to add a cell identical but for its shape,
  `families_nb_low$shape` = 900 (control coefficient of variation 0.050; the
  value is set, not read from the records), to separate the family from the
  noise. Pipeline only: T1 and T2, 50 datasets, both routes, all rules, both
  prior sets. No SBC.
  - Names and seeds: `geo_r3_p70_nb900_log_{uninf,reg}`, indices 329–332
    (default T1, T2; regularising T1, T2), within the families reservation.
    Datasets of its own (`data_index` 329 and 330, shared by the two sets, as
    the families cells share theirs); fit seeds from its own index. Same
    truths (`families_scenarios()` stops otherwise) and comparators as
    `geo_r3_p70_nb_log`. Its priors are fixed from its own dataset 0 by the
    same rule, so 19 of the 43 priors of each scenario differ, all on `top`
    and `bot` (`nec4param` `top`, T1 default set: gamma(2, 0.00270) against
    gamma(2, 0.00257)); brms's default on `shape`. `families_scenarios()`
    adds the rows to the 16 families rows, which are unchanged, and orders
    all 20 by index.
  - Task files: `hpc/families-nb900-tasks.R` writes `pilot_nb900_1.txt`
    (dataset 1 of each scenario, compiling), `pilot_nb900_2.txt` (datasets
    2–3), `pipe_nb900.txt` (the rest, from the pilot means) and
    `blocks_nb900.csv`; `hpc/families-tasks.R` leaves the cell out, so that
    the files it writes are those that ran. Estimate before the pilot, from
    the production means of `geo_r3_p70_nb_log` (1,173–1,301 s a dataset):
    200 datasets, 69 task-hours. The pilot (jobs 968485–968486, 2026-12-03,
    code of 0a666a8) fitted datasets 1–3 of each scenario: all 13 equations
    in every dataset, no refit error, every collate guard passed, 747–902 s
    a dataset (datasets 2–3) and a peak of 11.8 GiB. `pipe_nb900.txt`, from
    the pilot means: 52 tasks, datasets 4–50, 43 task-hours, 3 hours and
    16 GB a task (`hpc/requests.R`, factor 1.5).
  - Collate and check: the cell is collated into `families_tables.rds` with
    the rest, under the same guards; `dispersion_used` gains the row
    `shape_nb900`, whose `records` entry names the constant
    `families_nb_low`. `analysis/families_check.R` prints the control
    coefficient of variation of each `geo_r3_p70_log` design and shows the
    cell beside the others in the pipeline tables.
  - Production (job 968540, 2026-12-03, code of 56fe936): 52 of 52 tasks
    completed. Three tasks recorded a MaxRSS of 17–21 GiB against the 16 GB
    requested and completed; a rerun should request 24 GB. The full collation
    (1,000 pipeline datasets) passed every guard, and the earlier rows of
    every table are identical to those of the tables committed at 2205a61.
    An agent that had not written the code reviewed the cell (2026-12-03). It
    confirmed the scenario rows, the seeds, the shape of the stored datasets
    (control coefficient of variation 0.0507 over the 600 control values),
    that each dataset 1–50 was fitted once, the collated tables and the
    medians below. The wording of this entry and of the human plan was
    corrected after its review.
  - Result (`families_check.R`, 50 datasets a scenario, primary route). Under
    rule none the median NEC error of T1 is −10% (regularising set) and −11%
    (default set), against −7 to −10% for the other families, and its EC10
    error −9% and −11%. Under rule p0125 the NEC error is −55% and −56% and
    the EC10 error −52%; the Gamma cell gives −54% and −55%, and −52% and
    −44%. The NEC error of `geo_r3_p70_nb_log` therefore comes from the noise
    of its data, not from the negative binomial family.

## 7. Stacking (`stacking`)

- Run after the `ecxll5` refits of section 11. Each set is the stored fits of
  the other equations (bd160b83, unchanged by #600) with the refitted
  `ecxll5` of section 11, whose refits store their pointwise log-likelihood
  for this purpose. The guards check the commit of the stacking run and of
  each `ecxll5` refit it read. For the stored fits they check the commit of
  one pipeline file per dataset: Part 2's refit summary, or the log-axis
  output file. Part 2's primary sets were written by its primary tasks, whose
  commit is not in the stacking record; Part 2's collation accepts only
  bd160b83 in the summaries those tasks wrote, and `meta$bayesnec_sha` of
  `data/part2/part2_tables.rds` is bd160b83 alone. The pseudo-BMA rows are
  compared with the averages recomputed in section 11 for the same datasets,
  and the collation stops unless the rows pair one to one with no compared
  value missing on one side only. The stacking weights depend on the
  optimiser in `loo`, and the production tasks ran `loo` 2.10.1. The version
  was read from the logs of all 32 tasks of jobs 957990 and 959818, because
  the outputs' `session` record does not include `loo`.
- First check whether the fitted model sets of the log-axis `geo_r3_p70` and
  the `R15_r2_p70` cells (Part 2 arm B) are on the HPC with their pointwise
  log-likelihoods (or `loo` objects). If not, refit those 2 × 2 × 50 datasets
  saving them.
- For each dataset and route: pseudo-BMA-BB weights (as stored) and stacking
  weights (`loo::stacking_weights()` on the same pointwise elpd); the total
  weight on the six lower-asymptote equations under each; and the model average
  under `none`, `p0125` and `p20000` with stacking weights recomputed on the
  retained equations.
- Report errors and weight removed beside the pseudo-BMA results. No rule
  depends on this analysis.
- The stored sets only, each under the prior set it was fitted with; no
  prior-set variant is added for stacking.
- Size: the pilot (job 953513, datasets 1–5 of each scenario, at bd160b83)
  took a mean of 151 s a dataset, with a largest MaxRSS of 7.07 GiB. The
  blocks of 15 datasets in `blocks.csv` and `stacking.txt` were set from its
  scenario means, and requests of 1:30:00 and 10G, for 8.4 task-hours, from
  its means and peak. Unlike the pilot's, the production runner rebuilds
  each route's set without `ecxll5` and again with its section 11 refit
  (`stacking_set()`). The 200 production datasets took 337–945 s each
  (median 557 s, mean 568 s, scenario means 501–650 s; `meta$seconds` in
  `data/stacking/stacking_tables.rds`), 31.6 task-hours in all. In job
  957990 (1:30:00, 10G), 12 of the 16 tasks reached their time limit. A task
  skips a dataset whose output exists, so all 16 lines were resubmitted at
  2:30:00 and 16G as job 959818, which completed them. The two jobs used
  21.5 and 11.7 task-hours (sacct). The largest MaxRSS recorded by sacct was
  18.48 GiB in 957990 and 16.36 GiB in 959818, yet no task of 957990 failed
  for lack of memory under its 10G request, so MaxRSS is taken as an upper
  figure on this cluster. `requests.csv` gives what the rule of section 12,
  item 9 yields from the production scenario means and the larger MaxRSS:
  5:30:00 and 24G, for 31.6 task-hours. `blocks.csv` keeps the pilot means,
  because its blocks define the `stacking.txt` that production ran.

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
  by divergent share. Every comparison is made within one prior set.
  - Model average: the comparator is `R15_r3_p70` and `R15_r3_full` (R15's
    levels with three observations, as in the dense and fine designs), with
    `R15_r2_*` (the motivating record's design) beside it.
  - Single equation: the dense cells against `D1_r3` (RF, 2026-11-25): R15's
    levels and Part 2's nine D1 truths (threshold at a tested level, mid-gap
    and at 0.9 of the gap; k = 1, 3, 10 relative to the local gap) with three
    observations per concentration, as in the dense design, so that only the
    levels differ. 100 datasets per truth, both prior sets, both routes, all
    rules, the concentration axis that `fit_axis()` chooses for R15's levels,
    priors fixed from dataset 0, new data and fit seeds (indices 721–738). D1
    (two observations) is shown beside it.
  - SBC: `dense_r3_p70` (default set) against `R15_r2_p70_uninf`, binned by
    the second run's divergent share as section 3 sets out.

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
- Reads the collated tables of each analysis in `data/` (`logaxis`, `part2`,
  `recfit`, `dense`, `priorset`, `sbc2`, `families`, `betaprior`, `stacking`
  and `records`, each `<name>_tables.rds`), R15's design
  (`data/part2/design.rds`), the records' designs (`data/part3/designs.rds`),
  the reanalysis's fits of the records summarised in `data/part1/Rxx.rds`, the
  sample check of the `ecxll5` refits (`data/recfit/sample_check.rds`), the
  example fits (`data/examples/example_fits.rds`, written by
  `analysis/example_fits.R`), the draws of two first fits for Figure 1
  (`data/examples/example_draws.rds`, written by `analysis/example_draws.R`
  from the local copies in `ignore/examples/fits/`), the citation style
  (`analysis/etc-name-year.csl`), the two `bayesnec` commits in `DESCRIPTION`, and
  the version, commit and model sets of the installed `bayesnec`. Its
  functions and constants come from the files in `R/` that its setup chunk
  sources, among them the summaries and figures of `R/results_data.R` and
  `R/results_plots.R`, and the divergent-share bins and coverage ranks of the
  SBC summaries (`R/part4_score.R`). It reads no other file and takes no value
  from a script in `analysis/`. Numbers are computed from these, never typed.
- Results order (revised after RF's review, 2026-12-14): which equations
  diverge (with the dense and fine designs); the effect of screening on the
  model average (box plots pooled by decline and curve, Table 2 of the paired
  comparisons with no limit, example fits); every limit on one axis (share off by more than 25%,
  share of intervals containing the truth, records changed by more than 10%,
  weight removed); the calibration of divergent fits (`sbc2`, with the finer
  bands and the `ecxexp` clusters of the count families, set against the weight
  `ecxexp` receives); the records. The sensitivity analyses (stacking, the
  `all` set, the negative binomial dispersion and the derived `beta` priors)
  are one paragraph at the end of the screening results (`res-sensitivity`),
  with their table in the supplement (RF, 2026-12-15). Left out of the article and the supplement (RF, 2026-12-14: report
  only what the Discussion uses): the single-equation arm (D1, D1_r3, the NEC
  error by threshold position and its draws), SBC coverage in bands between
  limits, the per-design curves against every limit, the records by family,
  the `step_share` mechanism of `ecxexp`, the chi-square and ECDF tests, and
  the SBC of the derived priors.
- Text conventions (RF, 2026-12-14): no internal codes (R15, T1, T2, rule
  codes, routes, design codes). Design names come from `results_design_labels`
  in `R/results_data.R` (layout, replicates, family where not Gaussian; the
  decline shape is a separate factor, `results_decline_of()`); curves are
  "threshold curve" and "smooth curve" (`results_curve_labels`); limits are
  "no limit", "20%" and "0.125% (default)" (`results_rule_labels`). Every
  panel is lettered with `fig_tag()`, and the text cites it as
  `Figure [-@fig-x]B`. No summary paragraph opens a section, and a number shown
  in a figure is repeated only where the argument needs it. "EC50" is the range
  EC50, defined once in the Methods.
- Citation style: `analysis/etc-name-year.csl`, the CSE name-year parent of the
  journal's dependent style, with name and given-name disambiguation turned off
  so that citations read "Fisher et al. 2024a".
- The Discussion's statement on keeping divergent equations is computed in the
  Results (`none_worse`, `def_worse` in the `res-average` chunk): no limit gave
  a median error more than 5 points further from zero than the default limit
  in 19 of 200 combinations, the default limit in 116.
- Argument and recommendation (RF, 2026-12-14): after the refit, limits from
  5% to no limit gave about the same averages, and keeping divergent equations
  gave the larger median error in far fewer combinations, and by less, than the
  default limit did (an earlier draft said it never did, which was wrong); the 20% limit is recommended as a
  precaution against fits such as `ecxexp` with count data at 25–40%
  divergent; the evidence supports about 10–25% and does not single out 20%;
  limits below 5% made the averages worse.
- Narrow single-fit EC intervals against the recommendation (RF, 2026-12-17):
  with `p_cens` < 0.5 under the default set, EC coverage is 93.5–94.9% in the
  bands to 1% (`civ(ecq, bins[1:3], FALSE)`) and 92.0–92.9% from 1% to 20%
  (`bins[4:6]`), guarded so that every band from 1% to 20% is below every band
  to 1%. The model-averaged EC10 and range EC50 intervals (`by_lim$covered`,
  refit route) cover 90.9–93.4% at 0.125% and 98.0–98.5% from 2% to no limit
  (`cov_ec0`, `cov_ec2` in `res-limits`; `ab_cov` in the abstract chunk;
  both guarded against 95%). The recommendation is kept. The abstract, the
  `res-limits` sentence on Figure 3B, the censoring paragraph of `res-sbc`,
  the Discussion's calibration and limit paragraphs and the recommendation
  paragraph (an equation used on its own above about 1% divergent) state the
  trade-off. The pooled finer-band sentence now says the decline *above 20%*
  appears gradual, because the censoring split shows a step at about 1%.
  The same changes were made to `notes/bayesnec-article-draft.md`, as typed
  numbers.
- Shortened after RF's second review (RF, 2026-12-14), to a target of about
  7,000 words before the references: Table 2 (`tbl-paired`, chunk after
  `res-average`) gives the paired comparisons with no limit; the
  agreement with the reanalysis (`results_records_agreement()`) is in S9
  with one sentence in the limitations; the pseudo-BMA multiplicity argument is
  dropped and stacking kept as evidence on the source of the bias; the abstract
  states the 86–100% per design, curve and prior set; the package is named as
  version 3.0.0. Results bearing against the conclusions stay in the text.
- Restructured after RF's third review (RF, 2026-12-15): the true curves
  (`fig_true_curves()`) are Figure S1, because Figure 1 already shows the gap
  that the decline falls in; Software and package versions, Computing and Use
  of AI tools are one Methods subsection; the sensitivity analyses are
  supplement section S8 with Table S8 (`s8-sensitivity`), and the article keeps
  the `res-sensitivity` paragraph (stacking EC50 errors, the `all` set within 3
  points, the derived priors' N(S)EC without a screen) and the noise
  explanation of the noisy negative binomial design. The dense and fine designs
  and the count families are a Methods subsection, Further designs, after True
  curves, because Figure 3 and the `ecxexp` calibration depend on them, and the
  `all` set is one sentence in Model averages. The records keep one Results
  paragraph (`res-records`: the first-fit divergent shares, the default and
  20% limits, the `ecxexp` maximum) and their figure is Figure S5; the count
  of record fits above 20% after the refit is in S9, and the limits paragraph
  no longer repeats the counts of records changed at 20% (RF, 2026-12-15).
  The records are defined in the Outline (families, source, anonymised IDs)
  before Simulated designs relies on them, and the abstract calls them measured
  datasets. The True curves subsection is gone: one paragraph of Simulated
  designs gives the two curves and the one concentration inside the threshold
  decline, Scoring defines the absolute EC10, range EC50, true NEC and NSEC, and
  S2 (`s2-data`) gives the truth values, the threshold-decline interval and the
  prior set of the source fits (RF, 2026-12-15).
  Table 1 has no fitted-axis column; the offsets of the log axis are in S2
  (`off()` in `s2-data`, guarded so that each design name has one offset). The
  shape-16 design is labelled "negative binomial (noisy)" in
  `results_design_labels`, matching the text (RF, 2026-12-15). The abstract
  counts the limits as in Divergence limits and `results_limits`: "eleven
  limits, ten on the divergent share from zero to 20% and one without a
  limit" (RF, 2026-12-15; it had read as eleven plus no limit).
- Supplement written from the code and the collated tables (RF, 2026-12-15:
  "do all the rest"), by four agents in separate worktrees (S1 and S3; S4; S2,
  S5 and S6; S9, S10 and S11), merged and renumbered by the coordinator. Every
  number is inline and guarded. Their checks of the article gave these
  changes to it:
  - SBC coverage separated by censoring (`res-sbc`: `ec_rk`, `sec`, `ci`,
    `civ`): the first-fit ranks are joined to their truth and `p_cens` from
    the Part 4, Part 5, log-axis, dense, prior-set and record-refit tables
    (Part 5's repeat of the uneven cells left out). Under the default set the
    true EC10 is +Inf in 52% of prior draws and the EC50 in 21%; a tied truth
    takes a random rank, so fits with `p_cens` >= 0.5 sit near 94% (92.7–95.1%
    in each band). With `p_cens` < 0.5: 92.0–94.9% per band up to 20%, the
    1–5% interval excludes 94% for both estimates, 92.0% and 90.6% at 20–40%,
    90.0% and 89.8% above 40%. Grouping by `p_cens` depends on the data, not
    the truth; grouping by the truth was rejected because it biases SBC
    coverage. Results paragraph added, and one Discussion sentence (candidate
    mechanism: divergent draws omit the steepest curves, as for `beta`). The
    abstract's "close to calibrated up to 20%" is kept, followed since
    2026-12-17 by a sentence on the narrow intervals from about 1% and the
    model-averaged coverage.
  - The count families were fitted to the same 13 equations as Gamma and
    binomial (guard on `ft$eq`); the `all` set adds the eight hormesis
    equations and `necsigm` (`all_other`).
  - Priors are fixed per curve, design and set. The regularising set centres
    `top` and `bot` on the mean response at each end of the range (the default
    on percentiles of the pooled response, or fixed beta for binomial), with
    0.4 times the default spread, raised to the standard error of that mean,
    never above the default; at the binomial design with one replicate the cap
    applies.
  - Seeds: indices are unique; datasets are shared by the two prior sets at a
    design and by the `all`-set and derived-prior fits with their comparators.
  - S1 records that the `amend()` equivalence was checked at `bd160b83` only;
    between `bd160b83` and `d7dc65e8` `amend()` and the weights changed only
    for K-fold scores (`git diff` of `R/amend.R`, `R/expand_classes.R`,
    `R/logo_weights.R`), and `weighted_draw_index()` (`R/helpers.R`) did not
    change.
- Displays (8 in the article): Figure 1 the draws of two first fits
  (`fig_example_draws()`, Introduction); Table 1 the designs, one row per name;
  Table 2 as above; Figure 2 divergent share by equation
  (`fig_divergent_share()`, uneven, dense and fine designs by prior set);
  Figure 3 the averages as box plots (`fig_average_box()`, patchwork); Figure 4
  example fits of the averages; Figure 5 four measures against the limit
  (`fig_limits_summary()`); Figure 6 SBC coverage of the EC10, EC50, NSEC and
  `beta` by prior set (`fig_sbc_by_share()`).
  Supplement, section S13: Figure S1 the true curves, Figures S2 and S3 the
  medians by design for each curve, S4 the count families by equation, S5 the
  records (`fig_records()`), S6 stacking, S7 the `beta` prior. Tables, in order
  of appearance: S1 limits (S1), S2 true curves by design (S2), S3 priors (S3),
  S4 SBC cells (S4), S5 dense and fine concentrations (S5), S6 and S7 the derived
  bands and priors (S7), S8 the sensitivity analyses (S8), S9 the records (S9),
  S10 seed indices (S11).
  The supplement numbers its figures and tables in the caption and labels the
  chunks without the `fig-` or `tbl-` prefix, because Quarto's own numbering
  gives "Figure S 1". Supplement sections: S1 limits and averaging route, S2
  designs and truths, S3 priors, S4 SBC with the second fits, S5 dense and
  fine, S6 families and the full set, S7 derived priors, S8 sensitivity
  analyses, S9 records, S10 `ecxll5` refits, S11 seeds and computing, S12 AI
  use, S13 figures. All are written except S12, which waits for RF's
  confirmations, as does the CRAN TODO at the end of S10 (2026-12-15).
- Computation (RF's rule above, unchanged): the summaries are functions in
  `R/` (one file per topic, prefixed `results_`), called by the article and by
  `analysis/results_figures.R` and `analysis/example_figures.R`; the article
  draws its figures by calling them. `data/examples/example_fits.rds` is a
  collated table for this purpose. Values that `example_fits.rds` rebuilds
  need loo 2.10.1 and posterior 1.7.0; the article only reads the file.
- Every simulation result is given for both prior sets. A conclusion is
  stated as general only where the results of each set separately support it;
  where the sets differ, the difference is reported as a result.
- Prose: `CLAUDE.md` section 12; load the `scientific-voice` skill before
  drafting and run the `prose-check` skill before calling a section finished.
- `ecxsigm` is left as it is (RF, 2026-11-25). On a fitted predictor above 1,
  `x^exp(d)` overflows during sampling when `d` > log(709.78 / log(max x))
  (6.62 on the binomial log axis), so the divergent shares and `d` ranks of
  the Part 5 log-axis `ecxsigm` SBC cells include that overflow; report them
  as such. Its EC10 and range-EC50 coverage (0.90–0.95) and the pipeline fits
  (divergent share about 0) are unaffected (follow-up to #600,
  `bayesnec/ignore/ecxll5/20_sigm_divshare.R` to `25_necsigm_check.R`).
- The records are reported from their refits under both prior sets (section
  11). The reanalysis's own fits of the records (Part 1) serve only as a check.
- Not in the manuscript: the concentration-axis runs of the geometric designs,
  D2, the binomial concentration-axis SBC cells, any comparison of axes, and
  results computed at bd160b83 for `ecxll5` before its refit.

## 10. Prior sets (`priorset`)

Purpose: make the prior set a factor of the simulations rather than a
consequence of the replication, so that each conclusion is tested under both
of `bnec()`'s prior sets (RF, 2026-11-25).

- What differs between the sets (`R/define_prior.R` at bd160b83 and on
  `release-3.0.0`):
  - `top` and `bot`: the regularising entry is centred on the mean response at
    the end of the concentration range where the parameter is the level of the
    curve, with 0.4 times the default spread, floored at the standard error of
    that mean and capped at the default width;
  - `nec` and `ec50`: the regularising spread is set so that the central 98%
    of the prior reaches the farthest tested concentration;
  - the log exponents `d` and `f`: normal(0, 1) against normal(0, 5);
  - `beta` and `slope`: normal(0, 5) in both sets;
  - group-level scales: narrowed by the same factor of 0.4 (no simulated design
    has a group-level term).
- Each existing cell keeps its stored results under the set it was fitted
  with; a variant cell is added under the other set, with the same truths,
  datasets (same data seeds), priors fixed from the same dataset 0, sampler
  settings, routes and rules. Only the prior set and the fit seeds differ.
- Model-average cells (the decline set, T1 and T2, both routes, all rules), 50
  datasets per truth unless stated:

  | Cell | Stored set | Variant |
  |---|---|---|
  | `R15_r2_p70` (Part 2 arm B, 100 datasets per truth) | regularising | default, 100 per truth |
  | `R15_r2_full` | regularising | default |
  | `R15_r3_p70`, `R15_r3_full` | default | regularising |
  | `geo_r2_p70_log` | regularising | default |
  | `geo_r3_p70_log`, `geo_r3_full_log`, `geo_r3_p70_gam_log` | default | regularising |
  | `gamlog_r3_p70` | default | regularising |
  | `binfull_r1_full_log`, `geo_r3_p70_bin_log` (binomial) | default | regularising |
  | `dense_r3_p70`, `dense_r3_full`, `fine_r3_p70`, `fine_r3_full` | default | regularising |

  Before implementing, list from the collated tables every model-average cell
  whose results enter the manuscript, and confirm the table is complete; add a missing
  cell rather than leave it under one set.
- Single-equation cells (`nec4param`, nine truths, 100 datasets each, both
  routes, all rules): R15's D1 (stored regularising) gains a default variant,
  and the dense design's single-equation cells (stored default) gain a
  regularising variant. This also removes a difference of prior set from the
  comparison of the two designs.
- SBC cells (seven equations, 500 datasets each, both routes, with second
  runs as in section 3): `R15_r2_p70` (stored regularising) gains a default
  variant and `geo_r3_p70_log` (stored default) a regularising variant, so
  that each of the two designs is checked under both sets. Truths are drawn
  from the variant's own priors. The binomial, `geo_r3_full_log` and dense SBC
  cells keep one set.
- Binomial under the regularising set: the reanalysis did not use it for
  binomial records, so confirm in the pilot that `get_priors()` builds the
  entries for `binfull_r1_full_log` (one observation per level) and
  `geo_r3_p70_bin_log`, and record them.
- Names and tables: a variant cell is the stored cell's name with `_reg` or
  `_uninf` appended. Every collated table of every analysis has a
  `prior_type` column; for the tables of Parts 2–5 and the log-axis refit, add
  it in the code that reads them from the scenario definitions rather than
  editing the stored `.rds` files.
- Seeds: pipeline indices 501–540, single-equation 541–560, SBC `cell_index`
  561–580; record the assignment in the code and the collated tables.
- Pilot: 2–3 datasets of every new combination of design and set (and one
  SBC block per new cell), with the stop criteria of section 1.
- Size, from the batch 1 pilot timings: about 310 task-hours for the model
  average, 110 for the single-equation cells and 180 for the SBC cells with
  their second runs; section 6 doubles as well. Re-estimate from the pilot.

## 11. The fixed commit and the records (`recfit`)

- Commit (RF, 2026-11-25): every production run uses the `bayesnec` commit
  that contains the fix of #600, which writes the `ecxll5` curve without
  `pow()` and changes no prior. It is
  `d7dc65e81876b3bf5e8e6a8635cfcf30aa4e534d` (local `release-3.0.0`, not on
  GitHub), installed on the HPC in `lib-d7dc65e8` by `hpc/lib-build.sh`
  (job 957525) and named in `hpc/part3-paths.sh` and `guard_production_commit`.
  At this commit `check_sampling()` refuses a divergence cutoff of 1 or more,
  so the compendium switches the criterion off with `Inf`; and data simulated
  from `pred_ecxll5()` at bd160b83 are rebuilt with relative differences up to
  1e-10, which the SBC guards accept for `ecxll5` only.
- Stored results: the fix changes only `bf_ecxll5` and `pred_ecxll5()`.
  Bring every stored model-average dataset of Parts 2–4 and the log-axis refit
  to the new commit by refitting `ecxll5` alone, except the concentration-axis
  cells that the log-axis refit superseded, which are not in the manuscript
  (section 9) and are not refitted (`pipe_superseded.txt` is not submitted).
  with the dataset's original fit seed and fixed priors, which gives it the
  initial values it receives in the set (#600 report), through both routes;
  then recompute the averages under all rules from the stored results of the
  other equations. Refit the stored `ecxll5` SBC cells (`R15_r2_p70__ecxll5`,
  `geo_r3_p70_log__ecxll5`, `geo_r3_full_log__ecxll5`) in full, all draws
  including those that failed, with second runs.
- Everything else runs at the new commit from the start: the dense and fine
  designs, the prior-set variants, `sbc2`, stacking and every later analysis.
  Pilot outputs made at bd160b83 (prior-set variants, dense, fine, `sbc2`,
  stacking) are set aside on the HPC and are not kept; every production task
  file starts at dataset or draw 1.
- Every collate script checks the `bayesnec` commit recorded with each output
  against an allow-list: the production commit, and bd160b83 only for the
  stored results of Parts 2–5 and the log-axis refit other than `ecxll5`.
  Those stored analyses accept bd160b83 alone, so any of their tasks still to
  run or rerun uses the bd160b83 library; the collates of the stored analyses
  and of `recfit` apply the same rule.
- Every script that reports a stored model-average cell (the check scripts,
  `analysis/ruling_evidence.R` and the manuscript) reads its averages, weights
  removed and `ecxll5` rows from `data/recfit`, and its stored `ecxll5` SBC
  cells from the refits, never the bd160b83 values; it stops if `data/recfit`
  does not yet cover the cell. The one exception is
  `analysis/ruling_evidence.R --provisional`, which gives the provisional
  numbers of the ruling note (section 2) and is not used for the final note
  or the manuscript. Re-assembled averages reproduce a whole-set
  refit's EC10 to within 0.002 and its weight removed to within 0.009 (sample
  check), which is within the variation of pseudo-BMA-BB weights between
  calls.
- Check first: on a sample (for example 3 datasets from each of 3 cells, both
  prior sets) refit the whole set at the new commit and confirm that the draws
  of every equation other than `ecxll5` are identical to the stored fits. If
  they are not, stop and report. Done (job 957530, `data/recfit/sample_check.rds`,
  `analysis/recfit_sample_check.R`): 12 datasets of `B_T1` (regularising),
  `T1_geo_r3_p70_log`, `T2_gamlog_r3_p70` and `T2_geo_r3_p70_bin_log`
  (default), including three where `ecxll5` failed at bd160b83, both routes.
  All 312 fits of the other equations have identical draws, NUTS diagnostics
  and pointwise LOO elpd; every stored per-equation estimate and diagnostic is
  identical, and the same equations are refitted. `ecxll5` fitted alone
  (`recfit_fit_ecxll5()`) has the draws of the `ecxll5` in the refitted set, in
  both routes, so the alone refit reproduces the set's.
- Implementation (`R/recfit.R`, `hpc/recfit-run.R`, `hpc/recfit-tasks.R`,
  `analysis/recfit_collate.R`, `analysis/recfit_check.R`): route S refits
  `ecxll5` alone for one stored dataset and writes
  `recfit/ecxll5/<scenario>/rep_NNN_<route>.rds`; the refit route keeps the
  primary `ecxll5` where it passes 0.125% or its refit fails, as
  `part2_refit_set()` does. `ecxll5_route_sets()` (`R/stacking.R`) assembles
  both routes as `stacking_set()` does, and the stacking check uses it too, so
  a refit route that refitted only `ecxll5` is no longer read as the primary
  set. The averages take the dataset's own averaging seeds. Rules that
  reweight give the same averages as the whole set refitted; a rule that drops
  nothing reads the set's stored weights, which the assembly draws from the
  RNG in another order (largest EC10 difference 0.002 in the sample check).
  Routes P and C rebuild the prior files of the three SBC cells with their
  prior seeds and run first and second runs. The concentration-axis cells the
  log-axis refit replaced are in `pipe_superseded.txt`, apart from
  `pipe.txt`.
- Records (RF, 2026-11-25): refit all 51 records (R01–R51) at the new commit
  under both prior sets, so that the records, like the simulations, are
  reported by prior set at one package version. The reanalysis fitted them at
  873277eb with its own prior rule, and under the default set `ecxll5` will
  have been lost at random.
  - Fit request: each record keeps the formula (including any transformation
    of the predictor), family and link, equation set, trials and sampler
    settings of its stored primary fit (`fits/Rxx/primary.rds` on the HPC);
    only `prior_type` changes. The request is rebuilt from the stored fit's
    attribute `fit_request` (formula with the named set, family as "<family>
    <link>", data, `asymptote_observed`, `prior`); all 51 used the sampler
    defaults (4 chains, 10,000 iterations, 8,000 warm-up), and the task stops
    if a request sets anything else. The task checks the stored fit's SHA-256
    against the key on the HPC, and that the refit's data, family and reporting
    scale equal the stored fit's and the key's.
  - A prior that the reanalysis supplied for a record, such as the prior on
    `top` built from the reported control of the pooled records (one
    observation per concentration), is kept under both sets, and the set
    supplies every other entry (RF, 2026-11-25: "that was added for a reason").
    Supplied entries are read from `fit_request$prior`, the record of what the
    reanalysis passed (two records supply `b`/`top`); this replaced the
    comparison with `get_priors()` first planned. An inspection that called
    `get_priors()` on the brms model data, not the request's data, flagged
    `shape` and `sigma` as well; in the pilot, each refit's priors under the
    record's own set equal the stored fit's for every equation. Each refit's
    entries are checked to equal `get_priors()` for its set with the supplied
    entries in place, and the entries that differ from the stored fit's are
    recorded per equation (`priors$differ_stored`).
  - Routes and rules as in the simulations: the default fit, and the refit
    (`adapt_delta = 0.99`, `max_treedepth = 12`, 8,000 retained draws) of each
    equation failing `check_sampling()`; all 11 rules.
  - Seeds: index 600 + record number for the default set and 660 + record
    number for the regularising set (601–711). The data are the records', so
    only fit seeds are set: index × 1000 + 1, and the averages take
    `part3_avg_seeds()` for dataset 1. `analysis/seed_audit.R` includes them.
  - Code (bc6eaee, de27ba0): `R/records.R`, `hpc/records-run.R`,
    `hpc/records-tasks.R` (`hpc/records-tasks/records.txt`, 102 tasks;
    `pilot.txt`), run as `PART_DIR=records PFX=rc TASKDIR=hpc/records-tasks
    hpc/part3-hpc.sh array <name> hpc/records-run.R <file> <time>`. Outputs
    hold no data, prior values, notes or unscaled concentrations;
    `records_collate.R` stops on any column outside a whitelist.
  - Outputs: `analysis/records_collate.R`, `analysis/records_check.R` and
    `data/records/records_tables.rds`, anonymised as `data/part1/` is (R01–R51,
    normalised concentrations). Fits stay on the HPC. The check script sets
    the reanalysis's fits (Part 1) beside the refit under the same set: they
    should differ mainly through `ecxll5`.
  - Pilot on three records (one pooled, one binomial, one Gaussian or Gamma
    with three observations per concentration), both sets. Run 2026-12-04 (job
    968919, test 968918; R05 binomial, R38 pooled Gamma with a supplied `top`,
    R39 censored Gaussian with three observations per concentration and the
    `all` set), collated to `ignore/records/pilot_tables.rds`. Every check
    passed: data, family, seeds, priors (the set's, with R38's `top` kept),
    column whitelist. Every stored equation was attempted; R39's `ecxhormebc4`,
    lost in the reanalysis, fitted under both sets. Under the record's own set,
    primary route, the equation estimates are within 0.89 to 1.10 of Part 1's,
    except `ecxsigm` of R39 (weight 2e-5; EC10 1.42); `ecxll5` differs no more
    than the other equations (median |log ratio| of the NEC 0.024 against
    0.016). The unscreened averages are within 1% for R05 and R39, and within
    0.98 to 1.11 on R38's refit route; on R38's primary route every decline
    equation fails Rhat or ESS in the refit (minimum ESS 46 to 381), so rule
    none keeps `ecxflat` alone and the estimates are censored at the highest
    concentration, where Part 1 kept five equations. Peak memory 13.0 GiB.
  - Production 2026-12-10 (560465d): `hpc/records-tasks/long.txt` (R16, R21;
    3 h; array 971897) and `short.txt` (the other 46 records; 1.5 h; array
    971898), 20 GiB, without the six pilot tasks, whose code was unchanged.
    96 of 96 completed, longest 1 h 6 min, peak 15.8 GiB; 35.07 task-hours
    for all 102. Collated to `data/records/records_tables.rds`; every guard
    passed. Independent review: task coverage, seeds, commit, tables rebuilt
    from the raw outputs, pilot rows and priors all passed. Four script
    defects fixed, tables re-collated identical: section 3 of the check
    dropped the 12 rows of equations absent from the stored fit; section 5
    did not state that its averaging seeds and refit procedures differ from
    Part 1's; the collation did not check each output against its task line,
    and whitelisted the columns of `eq` and `avg` only (it now whitelists
    every table and checks the name columns' text).
  - Refit against Part 1 under the own set, primary route, 724 equations:
    median |log ratio| 0.010 (NE), 0.003 (EC10), 0.0005 (EC50). 73
    equations in 25 records have an estimate outside 1/1.1 to 1.1 (NE 54,
    EC10 30, EC50 4). Where both fits have Rhat ≤ 1.01, ESS ≥ 400 and no
    divergent transitions: 7 of 271, all in the NE alone (EC10 within 1.4%);
    otherwise 66 of 453. `ecxll5`: 7 of 47, against 66 of 677. Unscreened
    averages (rule none, primary route): 9 of 51 records outside 1/1.1 to
    1.1 (R03, R07, R20, R27, R32, R33, R38, R43, R49), each with a different
    set passing Rhat and ESS. The seed and the version (stored fits at
    `873277eb`) changed together and are not separated. Runs that would
    separate them, not run: on the 25 records, a refit at the production
    commit with each stored fit's own seed (if `fit_request` records it), and
    a refit with a second new seed.
  - After collation, recompute the record numbers in
    `notes/divergence-ruling.md` for each set; any change in the evidence for
    the 20% limit goes to RF.
- Size: about 130 task-hours for the `ecxll5` refits (from the #600 timings).
  The records: 35 to 38 task-hours for the 102 tasks, from task seconds ≈ 43 ×
  equations + 1.4 × the record's stored sampling seconds (primary fit plus
  refits of failing equations, longest chain), fitted to the three pilot tasks
  under the record's own set (uncached; R05 648 s, R38 1,057 s, R39 5,126 s);
  the other set took 0.92 to 1.02 times as long. Longest tasks about 1.5 h
  (R21, R39), then R16 about 1.1 h; the rest under 45 min. Proposed requests:
  20 GiB; 3 h for R16, R21 and R39, 1.5 h for the others.

## 12. Before the production runs

No production array of an analysis in sections 3 and 5–10 is submitted until
items 1–3 and 8 are closed, and items 4–7 and 9 are closed for that analysis.
Record each closure here with its commit or date. Batches proceed in the order
of `manuscript-human.md`, each through these items, so the cluster is used
while later batches are prepared.

1. The log-axis refit is collated and checked independently, and
   `notes/divergence-ruling.md` is updated; any change in the evidence for the
   20% limit goes to RF first (section 2). Closed 2026-11-26 (1456e93): RF
   saw the change, the note gives provisional numbers by prior set, and it is
   updated once more from `data/recfit` and `sbc2`. Updated from `data/recfit`
   and `sbc2` on 2026-12-01, after RF ruled that the 20% limit stays.
2. The `ecxll5` investigation (`bayesnec` #600; full report in the main
   `bayesnec` checkout, `ignore/ecxll5/check_report.txt`) has been read by RF, who rules whether anything
   in the simulations changes: for example how a failed `ecxll5` fit is
   handled, or the prior on `f`. The simulations test the package as it is at
   the pinned commit unless RF rules otherwise. RF ruled on 2026-11-25 that
   the default prior on `f` is not changed (#600 covers the rewrite of the
   curve without `pow()` only), and that production uses the fixed commit
   (item 3).
3. Every production run uses the commit of section 11, which contains the
   fix of #600 (RF, 2026-11-25), and the HPC library is rebuilt at it. Between
   bd160b83 and `release-3.0.0` the package also changed the divergence screen
   to a proportion (#597), added grouped K-fold scoring (#598, #599) and
   edited weights for grouped data, the summary and printing; none of these is
   expected to change a fit or a pseudo-BMA weight of the ungrouped simulated
   designs, because the compendium applies its own rules to stored
   diagnostics, and the sample check of section 11 tests this. If the version
   released to CRAN differs from the production commit, refit a sample with
   the released version before submission of the manuscript and confirm the
   estimates and diagnostics agree within Monte Carlo error; report the
   version and the check in the Methods. Closed 2026-11-25 (75a7dfb): the
   library is `lib-d7dc65e8`, and every code directory must be deployed again
   before its production arrays are submitted.
4. The analysis, with its prior-set variants (section 10), is implemented and
   piloted.
5. A seed audit (`analysis/seed_audit.R`) confirms that no two scenarios or SBC
   cells across all analyses share a seed index or a data seed, and that the
   seeds in every collated table match the code.
6. Every collate script refuses an output whose stored truth, prior set,
   index, offset, seeds, data or `bayesnec` commit differs from the current
   definition (section 11), and stops when the number of datasets or draws of
   a cell differs from the number specified.
7. An agent that wrote none of the code reviews this specification and the
   analysis's code against each other (seeds, cell lists, prior sets, numbers
   of datasets, collation, the check scripts), and its findings are resolved.
8. The sample check of section 11 has confirmed that, at the new commit, the
   fits of every equation other than `ecxll5` are identical to the stored
   ones. Closed 2026-11-25 (4d6c4ac, job 957530).
9. The size and order of submission are set from the pilots. Each task
   file's memory and time requests, with the pilot peaks and means they come
   from, are recorded in a committed table beside it, and the submission
   reads its requests from that table. Time limits allow at least twice the
   pilot mean of a block, and memory at least 25% above the pilot peak.
   For `families` the limits are 1.5 times those of this rule, rounded up to
   half an hour (RF, 2026-11-30), because the production arrays of batch 1
   took 1.2–2 times the run time expected from their pilots, and tasks in
   several of those arrays reached their limits. The `families` production
   arrays were submitted with `hpc/part3-hpc.sh array`, with the time limit
   given on the command line: `pipe.txt` 3:00:00 (job 963097), `pipe_all.txt` 4:00:00
   (963112), `sbc.txt` 3:00:00 (963099 and its rerun 963108) and `sbc2.txt`
   2:30:00 (963110). `requests.csv` gives the same limits, and an hour for
   `prep.txt`, which production does not rerun. For `stacking`, whose
   production run is complete, `requests.csv` gives the rule's requests for
   the production seconds and peak, and the submissions are recorded in
   section 7.
   Order: each `prep.txt` before its `sbc.txt`; `fine_first.txt` before
   `fine.txt`; the prior-set collation only after the stored dense, fine and
   log-axis outputs it is compared with are complete and fetched.

For `families` (section 6), 2026-11-26: item 4 is implemented and awaits its
pilot. For item 5, `analysis/seed_audit.R` includes its 16 scenarios and 28
SBC cells and passes; it accepts the shared fit seeds of an `all` cell only
with its comparator on the same datasets, and refuses an `all` cell given
another scenario's fit seeds. Item 6 is implemented in
`analysis/families_collate.R`. For item 9 the pilot and production files are
written, with requests estimated from the nearest existing cells until the
pilot's peaks and means replace them. Order: `prep.txt` before any SBC file,
`pilot_pipe1.txt` and `pilot_all1.txt` before their second files,
`pilot_sbc.txt` before `pilot_sbc2.txt`, `sbc.txt` before `sbc2.txt`, and the
families collation only after the outputs of the `all` set's comparators
(`recfit`, `priorset`) and of the stored decline cells (`part2/armB`,
`logaxis`) are fetched.

Item 7 for `families`: an independent review (2026-11-26) found no fault of
high severity, and its findings were resolved as follows. The coordinator
confirmed the resolution (2026-11-26) by rerunning the review's altered
copies on the revised outputs, the seed audit and the request tables, and by
comparing the 15 shared equations of dataset 1 of `T1_R15_r2_p70_all_reg`
with B_T1's on both routes (38 columns, every difference zero).
- The collate accepted weight tables that did not belong to their averages,
  and outputs missing a rule's averages or an equation. It now checks each
  output's averages, the equations each rule drops, `weight_removed` and the
  weights against its equations, and rebuilds the weights and draw seed of
  every reweighted average from the stored pointwise elpd. Draw seeds and SBC
  seeds are compared exactly; `all.equal()` let a seed near 1e9 differ by
  about ten.
- The `all` cells had their own fit seeds, so their decline equations were
  fitted with other sampler seeds than the comparator's (coordinator's
  ruling: share them if the fits are then identical). With B_T1's fit seed,
  dataset 1 of `T1_R15_r2_p70_all_reg`, fitted locally, gave the 15 decline
  equations the diagnostics (n_div, ndraws, max_rhat, min_ess) and stages of
  B_T1's dataset 1 in `recfit`'s output on both routes. The same 8 equations
  were refitted, and all 300 estimate summaries of each route were
  identical. Their Stan code equals Part 2's for 14 equations, all but
  `ecxll5`, which #600 rewrote, and the priors of the 15 shared equations
  equal the comparator's in all eight `all` cells. The seeds are therefore
  shared (`fit_index`), and the collate compares each `all` dataset's shared
  fits with its comparator's output.
- `analysis/families_check.R` now requires complete prior-set comparators,
  refuses a table collated with `--partial` unless itself run so, and gives
  Clopper–Pearson intervals in both directions of section 3. A partial
  collation without an output file is written beside the fetched outputs.
  `pilot.csv` gives each pilot file's memory. The low-severity findings
  (missing fields, unfetched stored outputs, the `source` of `paired`,
  `family` and `design` taken from the cells, the dispersion check, a block's
  compile minute) are fixed as section 6 describes.
- Local evidence at the production commit: dataset 1 of
  `T1_geo_r3_p70_nb_log_uninf`, `T2_geo_r3_p70_bb_log_reg` and
  `T1_R15_r2_p70_all_reg`, refitted with the revised code (the negative
  binomial output reproduced the first run's averages, equations and weights
  exactly), and draw 1, with its second run, of
  `geo_r3_p70_nb_log_uninf__nec4param` and `geo_r3_p70_bb_log_reg__ecxll4`.
  Of 38 altered copies of these outputs (the review's 25 and 13 earlier),
  the collate with `--partial` refused 36. It accepted an altered model
  average, which cannot be rebuilt without the fits that stay on the HPC, and
  a second run made before its first, which only `--partial` lets pass.

## 13. Rejected alternatives

- Keeping the reanalysis's fits of the records (RF, 2026-11-25): they were
  made at an earlier commit, `ecxll5` was lost at random in those fitted under
  the default set, and their prior set follows the replication.
- Dropping the reported-control prior on `top` of the pooled records (RF,
  2026-11-25): it is based on information from the source, not on a fitting
  rule.
- An upper bound on `d` of `ecxsigm` taken from the highest fitted
  concentration (RF, 2026-11-25): it would remove the overflow but make the
  prior depend on the concentration units, because the step of a large-`d`
  curve is pinned near a fitted predictor of 1.
- Keeping bd160b83 for production and reporting the `ecxll5` defect: the
  results for `ecxll5` would describe a version that the next release
  corrects.

- Following the reanalysis's prior rule in the simulations (RF, 2026-11-25):
  it ties the prior set to the replication, so a comparison of designs with
  two and three observations per concentration would mix the replication with
  the prior set, and no conclusion could be tested under the default set at
  every design.
- D2 (an added concentration in R15's gap): the rule fits it on the log axis,
  so its comparison with D1 mixes the added concentration with a change of
  axis. The dense design asks the broader question.
- Comparing the log and concentration axes: the axis is part of the protocol
  (RF, 2026-11-24).
- The weight test of 2026-11-23: replaced by the 20% limit alone; reasons in
  `notes/divergence-ruling.md`.
- Grouping SBC fits by their own run's divergent share: kept only as a
  secondary summary (section 3).
