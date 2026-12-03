# Plan for the manuscript on divergence screening

This plan turns the five Part reports of this compendium into one manuscript,
and adds the analyses needed before it can be submitted. It replaces the
earlier plan for Parts 1–5 (`divergence-sensitivity-human.md`), which will be
deleted once the Methods have been drafted from it. The specification for each analysis is in
`manuscript-claude.md`; section numbers below refer to it.

## The manuscript

The manuscript is one Quarto document in scientific-publication format,
rendered to HTML, and it replaces the Part reports. Its code reads only the
collated tables in `data/`, so it renders without refitting anything.

Its argument has three steps:
1. Screening a `bayesnec` model average on divergent transitions at the current
   default (0.125% of retained draws) removes the equations that can describe a
   response levelling off above zero, and the model-averaged EC50 is then
   overestimated by up to about 120%.
2. The EC10, EC50, NEC and NSEC of a divergent equation remain calibrated up to
   about 20% of its draws divergent, although its curve parameters, such as the
   steepness `beta`, do not.
3. A rule that refits failing equations and then drops only those failing Rhat
   or effective sample size, or more than 20% divergent, gives estimates close
   to those without any divergence screen.

The reanalysis of the 51 records shows what the rule does to real data.

The target journal is *Environmental Toxicology and Chemistry* (RF,
2026-11-24; options in `notes/journal_options.md`). Its original articles are
limited to 8,000 words, 40 references and 12 figures and tables, so most of the
calibration and sensitivity results go in the supplementary material. The use
of AI tools is disclosed in the Methods, as the publisher requires.

## Rules that apply throughout

Each simulated design is fitted on the concentration axis that the reanalysis's
rule chooses for it: against log concentration where that spaces the
concentrations more evenly, otherwise against concentration. The axis is part
of the fitting protocol and is never compared as a factor (RF, 2026-11-24). The
geometric designs, which had been fitted against concentration, are being
refitted on the log axis now (specification section 2).

The `bayesnec` default stays at 0.125% until the manuscript has been through
peer review (RF, 2026-11-24). The manuscript proposes the 20% rule; the package
does not adopt it yet.

Every simulated design is fitted under both of `bnec()`'s prior sets, the
default (`"uninformative"`) set and the regularising set (RF, 2026-11-25).
Until now each design took its set from the reanalysis's rule, which uses the
regularising set where some concentration has fewer than three observations.
A comparison between designs with two and three observations therefore also
compared the two prior sets. The regularising set centres the priors on `top`
and `bot` on the data at each end of the concentration range and narrows them.
It also narrows the priors on the threshold and the EC50 to the tested range,
and gives the shape exponents that some equations add, such as the asymmetry
of `ecxll5`, a standard deviation of 1 instead of 5. Both sets give `beta` the
same prior. Each existing design keeps its results and gains a second set of
runs under the other prior set. A conclusion is stated as general only where
it is true under both sets (specification section 10).

The 51 records are refitted under both prior sets as well (RF, 2026-11-25),
so that real data are reported in the same way as the simulations. Each
record keeps the rest of the fit the reanalysis gave it: formula, response
family, equation set and axis. The pooled records, whose sources reported one
mean per concentration, also keep the prior on `top` that the reanalysis built
from the reported control, because it is based on information from the source.
The reanalysis's own fits remain as a check (specification section 11).

Every production run uses the `bayesnec` commit that fixes the `ecxll5` defect
of #600 (RF, 2026-11-25). The fix changes only `ecxll5`, so the stored
simulation results are brought to that commit by refitting `ecxll5` alone in
each dataset with its original seed and recomputing the averages. A sample of
whole sets is refitted first to confirm that the other equations' fits do not
change (specification section 11).

The single-observation binomial design is described in general terms, as a case
where the design and the priors, not the sampler, bias the estimate.

## The existing work retained

Everything in Parts 1–5 is kept, with these changes:
- the results of the geometric designs are replaced by their log-axis refits;
- the single-equation runs of Part 2 keep R15's design (D1) and drop the design
  with an added concentration (D2), whose comparison with D1 would now mix the
  added concentration with a change of axis;
- the binomial calibration check keeps only its log-axis cells;
- each simulated design gains runs under the second prior set;
- `ecxll5` is refitted in the stored results at the fixed commit;
- the records are refitted under both prior sets, replacing the reanalysis's
  fits in the manuscript.

D1 is kept because it shows where divergent transitions come from: with no
concentration between 0.125 and 0.25, any threshold in that gap fits the data
equally well if the decline is steep enough, and the sampler struggles along
that ridge. This explains why `beta` is miscalibrated while the EC estimates
are not.

## New analyses

Six analyses are added. Five answer gaps that the literature review and our
discussions identified; the sixth tests a well-designed experiment. Each is
done when its collated table is committed and its check script reproduces the
numbers quoted in the manuscript.

### Grouping calibration fits by an independent run

The calibration check groups fits by their divergent share, but that share
comes from the same run whose draws are ranked, which could bias the ranks even
for a correct sampler. Each calibration dataset is therefore fitted a second
time with a different seed, and the ranks of the first fit are grouped by the
divergent share of the second. A check on the existing refits already gave the
same conclusions (coverage of the EC estimates 94% up to 20% divergent, 92% at
20–40%). This analysis makes the check exact for every dataset, and the 20%
figure in the manuscript is then taken from it (section 3).

### Calibration for data like the records

Calibration averaged over the prior can hide problems for particular datasets.
Posterior calibration (Säilynoja et al. 2026) tests the fits conditional on
observed data. It is run on about six records that keep divergent equations
under the 20% rule, chosen to cover the response families and designs, for each
of their divergent equations (section 4), under both prior sets. It is done
when each record, equation and prior set has about 100 posterior-calibration
fits and its coverage is reported beside the prior-averaged result.

### A tighter prior on the steepness

A reviewer may ask whether a tighter prior on `beta` would remove the
divergences and the miscalibration, and make screening unnecessary. The current
prior, normal(0, 5) on the logarithm of the rate of decline, is the same for
every equation and design, and allows curves far steeper than any design can
resolve. A fixed narrower prior was ruled out for the package in #535 (3
November 2026), because a log rate shifts with the concentration units, so the
same narrow prior would exclude different curves in different units.

The test therefore uses priors derived from each design, which rescale with
the units (RF, 2026-11-24). Their 95% range keeps the decline between a
fraction of the smallest gap between tested concentrations and the whole
tested range, at two levels: strict (a third of the smallest gap) and moderate
(a tenth). At R15's design the strict prior excludes R15's own fitted curve,
whose decline is about a quarter of the smallest gap, and the moderate prior
includes it, so the two levels show the trade-off between removing divergences
and biasing steep curves. The prior is translated equation by equation where
`beta` maps onto the width of the decline, and the other equations keep
normal(0, 5). The NEC is the estimate to watch, because capping the steepness
also limits how late in an untested gap the threshold can lie. This is a
sensitivity analysis and proposes no package default (section 5). It is run
under the default prior set only, because both sets give `beta` the same
prior.

The code was written and run on 3 December 2026. RF agreed the production
runs, 90 task-hours, after a pilot run had measured their size. Ten equations
receive the derived prior. They include the two three-parameter Weibull
equations, `ecxwb1p3` and `ecxwb2p3`, which the plan did not list. Their
curves are those of `ecxwb1` and `ecxwb2` with the lower asymptote fixed at
zero, so `beta` sets the width of their decline in the same way. Each run with
the derived prior fits exactly the datasets that the normal(0, 5) results
used, with the same random-number seeds for the sampler. An equation whose
prior is unchanged, such as `ecxll5`, therefore gives the same fit in both,
and the collation confirmed this for all 400 datasets. The model average is
resampled with a seed of its own, so a difference between the two sets of
results combines the effect of the prior on `beta` with that resampling.
Both T1 truths are just outside the strict prior's 95% range, 2.3 standard
deviations above its mean at R15 and 2.0 at `geo_r3_p70_log`, and inside the
moderate one. Both T2 truths are inside both ranges.

Under the derived priors, almost no fit is more than 20% divergent. In the
calibration check at `geo_r3_p70_log`, in which datasets simulated from the
prior are fitted (300 datasets for each equation and level), 13% to 25% of
the normal(0, 5) fits of the four equations were more than 20% divergent.
Under the strict prior none were, and under the moderate prior 2% of the
`nec4param` fits and none of the others. In the calibration check of the
derived priors the true curves are also drawn from the derived prior, so the
normal(0, 5) fits were split by their true `beta`. Among those whose true
`beta` is inside the moderate prior's 95% range, 11% to 18% were still more
than 20% divergent. Most of the reduction therefore comes from the prior used
in the fit, not from the narrower range of true curves.

With the derived priors, screening changes the estimates much less. In the
model-average simulation (50 datasets for each truth), the median NEC error of
T1 under the current default screen (rule p0125, which drops an equation with
more than 0.125% of its draws divergent) is −12% (strict) and +11% (moderate)
at R15, against +177% under normal(0, 5). At `geo_r3_p70_log` it is −24% and
−28%, against −57%. Without a screen, however, the NEC error is larger under
both derived priors. Under rule none, which drops equations only for poor
convergence, the T1 NEC error is −11% (strict) and −8% (moderate) at R15,
against −1%, and −23% and −17% at `geo_r3_p70_log`, against −10%. The error
is larger under the moderate prior although the T1 truths are inside its
range. For T2, which has no NEC, the EC10 error under rule none is −5% and
−2% at R15, against +2%, and −13% and −9% at `geo_r3_p70_log`, against −9%.

### Response families and the full model set

The simulations used Gaussian, Gamma and binomial responses and the 15-equation
`decline` set. Negative binomial and beta-binomial responses, which some
records use, are added at a plateau design in the model-average simulation and
the calibration check. The 24-equation `all` set, the `bnec()` default, is run
at two designs in the model-average simulation (section 6). Both are run
under both prior sets.

A second negative binomial cell was added, because the first cannot be read
against the other families without it (RF, 2026-12-03). The first cell takes
its dispersion from the median of the four negative binomial records, which
gives a coefficient of variation of 0.25 at the control, against 0.03 to 0.05
for the Gaussian, Gamma, binomial and beta-binomial cells of the same design.
Its median NEC error under rule none was +88% to +172% across the two prior
sets, whether failing equations were dropped at once or refitted first, against
−7 to −10% for the other families. Rule none removes an equation only for poor
convergence (Rhat above 1.01 or an effective sample size below 400), never for
divergent transitions. When failing equations were refitted first, it removed
no weight in 45 or more of the 50 T1 datasets of each prior set, and at most
13% of the weight in the rest. The divergence screen therefore did not produce
this error.

The second cell has the same design and truths as the first, with a shape of
900, which gives a control coefficient of variation of 0.05. It has datasets
of its own, and its priors are set from them by the same rule as the first
cell's. It was run in the model-average simulation alone: T1 and T2, 50
datasets each, both prior sets, 43 task-hours after a pilot of three datasets.
Its median NEC error under rule none is −10% and −11% for T1 under the two
prior sets, near the other families'. The error of the first cell therefore
comes from the noise of its data, not from the negative binomial family.
Under the screening rules the second cell gives errors close to the Gamma cell's:
under rule p0125, for example, its NEC error is −55% and −56%, against −54%
and −55%.

### Stacking weights

The 20% rule uses no weights, but the explanation of the bias does: pseudo-BMA
gives the plateau shape most of the weight because six equations can draw it.
Stacking weights are computed for two plateau designs from the stored fits, to
show how much weight the plateau equations receive under stacking and whether
screening still biases the average (section 7). This supports the discussion
and changes no rule.

### A dense design

This asks how much changes when the experiment is well designed, at two
levels (RF, 2026-11-25). Both designs keep the same true curves as the others,
so that only the design differs.

The dense design is a careful conventional test: a control and 10
concentrations in a geometric series with a ratio of 1.565 between levels,
three observations at each. It puts one concentration inside the decline of
the `nec4param` truth and two inside the decline of the `ecxll4` truth, where
R15's design has one in each. A conventional ratio cannot put more there,
because R15's curves fall from 90% to 10% of their range over less than a
twofold rise in concentration. The dense design is run in all three arms: the
single-equation `nec4param` fits, the model average, and the calibration
check.

R15's design is also run with three observations per concentration in the
single-equation arm (RF, 2026-11-25). R15's design has two, so without it the
comparison with the dense design would mix the spacing of the concentrations
with the replication.

The fine design is a best case, as if a range-finding test had located the
decline. It has 14 concentrations at a ratio of 1.162, which puts three inside
the `nec4param` decline and four inside the `ecxll4` decline. It is run in the
model average only, because the single-equation truths are defined relative
to each design's own gap between concentrations.

The work is done when we can state, for each design against R15's, how often
fits diverge, how much weight the 0.125% screen removes and how biased the
screened average is, and for the dense design whether divergent fits remain
calibrated (section 8).

## Before the production runs

No analysis is submitted to the HPC for production until the plan and its code
have been checked against each other and the open questions below are closed
(RF, 2026-11-25). The remaining runs total roughly 1,800 task-hours, and an
error found after they finish would need a second run of the same size. The
items, in full in specification section 12:
- The log-axis results are checked and the ruling note is updated. Any change
  in the evidence for the 20% limit comes to you first.
- #600 is fixed in `bayesnec`, and the HPC library is rebuilt at that commit.
- The sample of whole sets refitted at that commit confirms that only
  `ecxll5` changes. If the version later released to CRAN differs, a sample is
  refitted with it before the manuscript is submitted, and the Methods report
  the version and the check.
- Each analysis, with its runs under the second prior set, is built and
  piloted.
- A script confirms that no two analyses share a seed.
- Every collation script refuses results that do not match the current
  definition of their design, as the dense design's already does.
- An agent that wrote none of the code reviews the specification and the code
  of each analysis together, and its findings are fixed.

## Order of work

1. The log-axis refit finishes; its results are checked independently and the
   numbers in `notes/divergence-ruling.md` are updated, separately for each
   prior set. The update is provisional until the `ecxll5` refits and the
   second calibration runs are in, so that the first batch need not wait for
   them (RF, 2026-11-26).
2. #600 is fixed in `bayesnec`. The stored results are brought to that commit
   by refitting `ecxll5`, after the sample check.
3. First batch: the dense and fine designs, the second calibration runs, the
   stacking check, and the runs under the second prior set. Each is built,
   piloted and reviewed before its production run is submitted.
4. Second batch: the families and the full model set, then the `beta` prior
   sensitivity, through the same steps.
5. Third batch: the records under both prior sets, then posterior calibration
   on the records, after a pilot on one record confirms the method.
6. While the HPC runs, the Methods and the Results that will not change are
   drafted. The Introduction and Discussion follow once all results are in.
7. The prose check, then your review of the full draft.

Each batch is checked independently before its numbers enter the draft, as
Parts 1–5 were. At the rate the cluster has given so far, the runs take about
two weeks of cluster time.
