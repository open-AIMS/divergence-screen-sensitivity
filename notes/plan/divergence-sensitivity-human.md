# Sensitivity of toxicity estimates to the divergence screen

## Background

This analysis measures how the divergence screen in `bayesnec` changes the NEC, EC10 and EC50 that are reported, both for a single equation and for a model average. A divergent transition is an iteration in which Stan's sampler departed from the path it was simulating, which may mean that part of the posterior was not explored. `check_sampling()` fails an equation with too many of them, and `screen_models()` then drops that equation and recomputes the model weights over the equations that remain (open-AIMS/bayesnec#597).

Issue #597 changed the screen from a count of more than 10 divergent transitions to a proportion of the retained draws, 0.125%, which is 10 of the 8,000 draws `bnec()` keeps by default. That choice kept every decision at the defaults unchanged. It did not settle whether the value is right, because no published analysis relates the number of divergences to the bias they cause. In the 724 equation fits of a recent reanalysis (51 concentration-response records, 8,000 draws each), the value decided only a narrow band: 31 fits had between 9 and 20 divergences, against 326 with more than 20 and 309 with none.

The record that raised the question is a 48 h algal growth-rate test with five concentrations and a control, with two replicates at each. There `nec4param` held the largest model weight before screening but failed on divergences, as did every other equation able to describe a steep decline below the second tested concentration. The divergent draws lay where the threshold (`nec`) and the rate of decline (`beta`) trade off against each other in the untested interval between the two lowest concentrations: a later threshold needs a steeper decline to reach the response observed at the next concentration.

## Sensitivity and bias

The analysis has two parts because two different things can be measured. For the existing fits the true NEC is unknown, so they can show only how much an estimate changes when the rule changes (its sensitivity). The error of an estimate (its bias) can be measured only where the truth is known, which means simulating data from a known curve and fitting them again.

## The rules compared

Every comparison uses the same five divergence rules, with the Rhat (1.01) and effective sample size (400) criteria held at their defaults:

| Rule | An equation fails when its divergent draws exceed |
|---|---|
| No divergence screen | never |
| 0.25% | 20 of 8,000 |
| 0.125% (the new default) | 10 of 8,000 |
| 0.1% | 8 of 8,000 |
| Zero tolerance | 0 |

The rules are applied after fitting, to the diagnostics stored with each fit, so one set of fits serves all five.

## Analysis of the existing fits

Part 1 measures how much the model-averaged estimates of the 51 reanalysis records change between the five rules, and how much single equations change when they are refitted with a smaller step size. It needs no new sampling.

For each record and rule, the model average is recomputed over the equations that pass, and the N(S)EC, EC10 and EC50 are compared with those under the 0.125% rule. The N(S)EC is what `nec()` returns for a model set: the `nec` parameter of the threshold equations mixed with the NSEC of the smooth equations, in proportion to their weights. This is done twice: once for the fits at the default settings, and once after the equations that failed were refitted, which is how the reanalysis proceeded. Most failed equations were refitted with `adapt_delta = 0.99` and some again with `adapt_delta = 0.9999`. The output for a record is, for example, "under 0.25% the EC10 is 4% higher than under 0.125%, because two equations holding 0.12 of the weight were kept".

The refits also allow a direct check on single equations. Where an equation's divergences disappeared at the smaller step size and its estimates did not change, those divergences did no harm to these quantities. Where the estimates changed, the default fit was in error by about that amount. For `nec4param`, the location of the divergent draws in the `nec`–`beta` plane shows whether the trade-off seen in the motivating record recurs elsewhere.

Part 1 is done when a report gives, for each rule, the distribution across records of the change in each estimate and the weight removed, and the change in each refitted equation's estimates against the change in its divergences.

## Simulation with a known truth

Part 2 measures the error itself. Data are simulated at the design of the motivating record from curves whose NEC, EC10 and EC50 are known, refitted, and screened under each rule.

The first arm fits `nec4param` alone, to measure how the `nec`–`beta` trade-off affects a single equation. The true threshold is placed at the lowest tested concentration, halfway to the next one, and close to the next one, and the decline is shallow, moderate or steep. The rate of decline estimated for the motivating record is between moderate and steep. The same scenarios are repeated with one concentration added halfway between the two lowest. If the gap is what causes the divergences, they should then become rare. Equations that fail are refitted at `adapt_delta = 0.99`, as in practice.

The second arm fits the set of 15 equations fitted to the motivating record, with the same priors, to measure the error that screening introduces into the model average when the equations that are hard to fit are removed. Data are simulated from the `nec4param` and from the `ecxll4` curves fitted to the motivating record, so that the truth is a threshold in one case and a smooth decline in the other. The question is whether removing the equations that fail leaves an average biased towards smooth curves, and whether that error is larger or smaller than the error from keeping them.

Each scenario has 100 simulated datasets. For each arm and rule we tabulate the median error of each estimate relative to the truth, how often the 95% interval contains the truth, and how many fits or how much weight the rule removed. Part 2 is done when those tables exist for both arms.

## Other designs

In Part 3 we test whether the main result of Part 2 is also found at designs other than the motivating record's. RF asked for it on 2026-11-21: the decision whether to keep divergent fits in the reanalysis depends on that result, and needs a justification that does not rest on one design.

At the motivating record's design, the equations able to describe a decline that levels off above zero diverged in nearly every dataset, so every divergence rule removed almost all of the model weight. The equations that remained declined towards zero, or were linear or flat, and the screened average overestimated the EC10 by about 30% and the EC50 by about 110%. The average screened on Rhat and ESS alone was within a few per cent of the truth. Three explanations are tested: that the bias arises because the equations that pass cannot describe a curve that levels off above zero; that the divergences come from sparse replication and the spacing of the concentrations; and that the share of divergent draws does not track the error.

The designs of the 51 reanalysis records are tabulated first (family, number of concentrations, replication, spacing, and how far the response declines), so that the simulated designs can be chosen to represent common cases. The simulation then repeats Part 2's model-set arm, changing one factor at a time from the motivating record's design: a decline to zero in place of a decline to about 0.70 of the control, three observations per concentration in place of two, and concentrations spaced by a factor of two in place of the record's spacing. The truths keep the record's control level, rate of decline and threshold. One further design repeats the geometric design with three observations and a plateau for a Gamma response, changing only the family, because in the Gamma records whose response levels off above half the control the screen removed the most weight. Each design is simulated 50 times for each of the two truths of Part 2, fitted with the full workflow (fit, refit of the equations that fail, model averaging), and scored as in Part 2. The rules compared add six wider cutoffs (0.5% to 20% of draws) to the five of Part 2, and the Part 2 fits are averaged again under them. Each equation's own error is also recorded, to show which equations are biased and which diverge.

Part 3 is done when a report gives, for each design and rule, the error and coverage of the screened and unscreened averages and the weight removed, states which share of the 51 records each simulated design resembles, and says where keeping divergent equations gives accurate estimates and where it does not.

## Calibration of the divergent equations

Part 4 asks whether the posteriors of the equations that diverge are calibrated, i.e. whether their credible intervals contain the true values as often as they claim. RF approved it on 2026-11-21, after Part 3 showed that the equations able to describe a decline levelling off above zero estimate the EC10 and EC50 accurately while failing every divergence rule. Accurate medians do not show that the intervals are right, and a decision to keep divergent fits needs both.

The check is simulation-based calibration. For each of the six equations that diverged in Part 3, and one reference equation that rarely diverges (`ecxexp`), at three designs (the motivating record's, the geometric design with three observations and a plateau, and the geometric design with a full decline), we draw 500 sets of true parameter values from the equation's prior, simulate data from each, fit the equation with that prior, and record the rank of each true value among the posterior draws. If the sampler draws from the posterior, those ranks are uniform. They must also be uniform within any group of fits defined from the data and the sampler's own output, so grouping the fits by their share of divergent transitions shows directly whether calibration fails in the fits that diverge. Each fit that fails the 0.125% rule is also refitted at the reanalysis' refit settings and ranked again. The first 200 draws of every combination are run first, so that a usable result exists before all 500 finish.

Part 4 also adds three designs to the Part 3 comparison of rules: the binomial records' most common design with a full decline (geometric spacing, one observation per concentration), a binomial counterpart of the geometric design with a plateau, and the Gamma records' design fitted on the log scale they were fitted on.

Part 4 is done when a report gives, for each equation and design, the rank distributions with simultaneous 95% bands and the coverage of 50%, 80% and 95% intervals, overall and by divergent share, together with the error and coverage of the screened and unscreened averages at the three added designs.

## The NSEC and the binomial full-decline design

Part 5 settles two questions that Part 4 left open, so that RF can rule on keeping divergent equations in the reanalysis. RF approved the overnight run on 2026-11-23.

The first question is whether the NSEC is calibrated in fits that diverge. In Part 4 the rate of decline (`beta`) was miscalibrated in fits with more than 5% of transitions divergent, and the NSEC depends on the shape of the curve near the control, but Part 4 did not rank the NSEC. Part 5 repeats the first 200 draws of five of Part 4's equations (`nec4param`, `ecx4param`, `ecxll4`, `ecxwb1`, and `ecxexp` as the reference) at its three designs, with the same data, priors and seeds, and ranks the NSEC as well. The NSEC is read against a reference taken from the fitted posterior of the control, so its true value depends on the data as well as on the true curve; such a quantity is still uniformly ranked when the sampler is correct (specification, Part 5 B). Because the seeds are Part 4's, these fits should reproduce Part 4's ranks, which serves as a check of reproducibility.

The second question is whether the binomial design with one observation per concentration, where the screen improved the EC10 in Part 4, shows a failure of the sampler or an effect of weak data under uninformative priors. Part 5 runs SBC at that design for the equations that generated the truths (`nec4param`, `ecxll4`), the two that held the most weight (`ecxll3`, `nec3param`) and the one that did not diverge (`ecxsigm`). Each is fitted on the concentration scale, as Part 4 did, and on `log1p(conc / offset)`, as the three records with this design were fitted, with 15 trials per observation (as in those records) and with 60 (the binomial median). If the equations' posteriors are calibrated there, the bias Part 4 found comes from the data and priors and not from the sampler.

Every fit now also stores its thinned posterior draws, so that any further quantity can be scored without refitting, including the dependence of the EC10 on `beta` that Part 4 could not measure. The run is ordered so that, if the night runs short, the binomial `log1p` cells with 15 trials and the NSEC cells at the two designs with a plateau finish first.

Part 5 is done when a report gives the calibration of the NSEC by divergent share, the calibration of each binomial equation on each scale and at each number of trials, and the agreement with Part 4's ranks.

## Data and anonymisation

The reanalysis repository is not public, so its records appear here only as `R01` to `R51`, and concentrations are divided by each record's highest tested concentration. A key outside the repository links each ID to its source record and to the SHA-256 hash of each fit, so the link can be published if the reanalysis is. The fits are read from a fixed copy on the HPC, not from the reanalysis repository, which other work is still changing.

## Computing and timetable

The fitting runs on the AIMS HPC in short tasks, so that they can start between the long jobs that currently occupy most of the cluster. Part 1 runs as one task per record. Part 2 starts with a pilot of a few datasets, which measures the run time and confirms that compiled models are reused. The full arrays are then sized from the pilot. The aim is to have both parts' results by the end of the weekend of 21–22 November 2026. Part 2's second arm needs the most computing time, so it runs first at the motivating record's design only, and a second design is added if time allows.

The `bayesnec` version is 3.0.0 (commit `bd160b83`), which reads the existing fits without change. The specification is `divergence-sensitivity-claude.md`.
