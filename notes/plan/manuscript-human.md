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

The single-observation binomial design is described in general terms, as a case
where the design and the priors, not the sampler, bias the estimate.

## The existing work retained

Everything in Parts 1–5 is kept, with three changes:
- the results of the geometric designs are replaced by their log-axis refits;
- the single-equation runs of Part 2 keep R15's design (D1) and drop the design
  with an added concentration (D2), whose comparison with D1 would now mix the
  added concentration with a change of axis;
- the binomial calibration check keeps only its log-axis cells.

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
of their divergent equations (section 4). It is done when each record and
equation has about 100 posterior-calibration fits and its coverage is reported
beside the prior-averaged result.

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
sensitivity analysis and proposes no package default (section 5).

### Response families and the full model set

The simulations used Gaussian, Gamma and binomial responses and the 15-equation
`decline` set. Negative binomial and beta-binomial responses, which some
records use, are added at a plateau design in the model-average simulation and
the calibration check. The 24-equation `all` set, the `bnec()` default, is run
at two designs in the model-average simulation (section 6).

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

The fine design is a best case, as if a range-finding test had located the
decline. It has 14 concentrations at a ratio of 1.162, which puts three inside
the `nec4param` decline and four inside the `ecxll4` decline. It is run in the
model average only, because the single-equation truths are defined relative
to each design's own gap between concentrations.

The work is done when we can state, for each design against R15's, how often
fits diverge, how much weight the 0.125% screen removes and how biased the
screened average is, and for the dense design whether divergent fits remain
calibrated (section 8).

## Order of work

1. The log-axis refit finishes; its results are checked independently and the
   numbers in `notes/divergence-ruling.md` are updated.
2. First batch on the HPC: the dense and fine designs, the second calibration
   runs and the stacking check, which need no new decisions.
3. Second batch: the families and the full model set, then the `beta` prior
   sensitivity.
4. Third batch: posterior calibration on the records, after a pilot on one
   record confirms the method.
5. While the HPC runs, the Methods and the Results that will not change are
   drafted. The Introduction and Discussion follow once all results are in.
6. The prose check, then your review of the full draft.

Each batch is checked independently before its numbers enter the draft, as
Parts 1–5 were. The HPC work is roughly four to six times the size of the
log-axis refit, so about a week of cluster time if the queue allows.
