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

Its argument has three steps. RF revised the second and third on 14 December
2026, after the results of every analysis were in and showed no break in
calibration at 20% (`notes/results-to-date.md`):
1. Screening a `bayesnec` model average on divergent transitions at the current
   default (0.125% of retained draws) removes the equations that can describe a
   response levelling off above zero, and the model-averaged estimates are then
   biased: the range EC50 by up to about +140% and the N(S)EC by −57% to
   +190%.
2. After the refit, every limit from 5% to no limit gave about the same
   model-averaged N(S)EC, EC10 and EC50, and limits below 5% gave worse ones.
   Keeping equations with divergent transitions did give the larger median
   error in 19 of the 200 combinations of design, curve, prior set and
   estimate, 15 of them where the curve declines to zero and none by more than
   20 percentage points outside the noisy negative binomial design; the default
   limit gave the larger error in 116, by up to 189 points. An earlier draft
   said that keeping them never made an average worse, which was wrong.
   Divergent fits have miscalibrated curve parameters, such as the steepness
   `beta`, and slightly narrow single-equation EC intervals. In about half the
   calibration fits the true EC10 was beyond the tested range, where the
   coverage is close to nominal by construction. In the other fits the EC
   coverage was 93.5–94.9% up to 1% divergent, 92.0–92.9% from 1% to 20%
   and about 90% above 40%, against the 94% expected. `ecxexp` with count data
   was badly miscalibrated when 25–40% divergent, although no such fit occurred
   in the simulated averages or the records.
3. The article recommends refitting failing equations and then dropping only
   those failing Rhat or effective sample size, or more than 20% divergent. The
   20% limit is a precaution against fits such as those of `ecxexp`, and the
   article states that the evidence supports a limit between about 10% and 25%
   without singling out 20% (RF, 2026-12-14). The narrow single-equation
   intervals from about 1% divergent do not change this. Removing the
   equations above 1% made the averages worse, and with limits of 2% and
   above the 95% intervals of the averaged EC10 and EC50 contained the truth
   in 98.0–98.5% of simulated datasets, against 90.9–93.4% at the default
   limit. The article states this trade-off, and adds that an equation used on
   its own may have EC intervals slightly too narrow when more than about 1%
   divergent (RF, 2026-12-17).

The reanalysis of the 51 records shows what the rule does to real data.

RF reviewed the draft article on 14 December 2026, and the revision decided
the following:
- The article reports only what its Discussion uses. The fits of `nec4param`
  on its own, the per-design curves against every limit, the calibration in
  bands between limits, the breakdown of the records by family and the
  mechanism proposed for the `ecxexp` fits are left out of both the article
  and the supplement.
- The text uses no internal codes. Designs are named by the spacing of their
  concentrations (uneven, geometric, wide, dense, fine), their replicates and
  their family, as in "Geometric, 3 replicates, binomial"; the two true curves
  are the threshold curve and the smooth curve; the limits are "no limit",
  "the 20% limit" and "the default limit".
- Every figure panel has a letter, the text cites the panel ("Figure 4C"), and
  a number already shown in a figure is not repeated in the text unless the
  argument needs it. No section opens with a summary of its results.
- The Introduction has a new paragraph and figure on why equations with a
  lower asymptote diverge: when the decline falls mostly between two tested
  concentrations, the data bound the steepness from below only. The figure
  shows the divergent draws of `ecxll4` and `nec4param`, so that the problem
  does not read as one of the NEC.
- The averages by design are shown as box plots in the article, with the
  medians by design in the supplement.
- `ecxexp` is not over-interpreted: the article states that it received a
  median of 0.03% of the weight before screening, in the simulations and in
  the records.
- The EC50 is the range EC50 of `ecx()`, defined once in the Methods, because
  a curve that levels off at 0.70 of the control has no absolute EC50.
- References follow the journal's style, with the first author and "et al."
  in the text.

A second review by RF on 14 December 2026 shortened the article, with a
target of about 7,000 words, and decided the following:
- The comparison of each limit with no limit, combination by combination, is
  given as a table, and the text keeps that no limit gave the larger error in
  19 of the 200 combinations, 15 of them where the curve declines to zero.
- The agreement of our first fits of the records with the reanalysis's fits
  is given in the supplement, with one sentence among the limitations.
- The argument that pseudo-BMA weights concentrate on several equations of one
  shape is dropped. The stacking result stays, as evidence that the bias comes
  from removing the only equations that describe the shape of the data.
- The abstract gives the 86–100% as the median weight removed for each
  design, curve and prior set, and the package is named by its version, 3.0.0.

A third review by RF on 15 December 2026 brought the article closer to the
journal's limit of six figures:
- The figure of the true curves is in the supplement, because the first figure
  already shows the gap between tested concentrations that the decline falls
  in.
- Software and package versions, computing and the use of AI tools form one
  Methods subsection.
- The sensitivity analyses of stacking weights, the full equation set, the
  dispersion of the negative binomial response and the derived priors on
  `beta` are reported in the supplement with their table. The Results keep one
  paragraph with what the Discussion uses: the EC50 still overestimated under
  stacking weights, and the lower N(S)EC under the derived priors without a
  screen. The large N(S)EC errors of the noisy negative binomial design under
  every limit also stay in the Results, with the evidence that they come from
  the noise of the data.
- The dense and fine designs and the count families stay in the Methods,
  because the divergent shares by design and the calibration of `ecxexp` in
  the count families depend on them.
- The records stay, because they are the only evidence from measured data of
  how often the default limit changes an estimate and of what the 20% limit
  would change. Their Results are one paragraph, and the figure of each
  record's weight removed and estimates is in the supplement, since the
  figure of every limit already shows the records' summary. With these
  changes the article has six figures and two tables.
- The records are defined where the Methods first describe the study, as
  measured concentration–response datasets that a separate reanalysis had
  fitted, because the designs and true curves are taken from them. The
  abstract calls them measured datasets.
- The true curves are described in one paragraph of the simulated designs,
  their values are in the supplement, and the definitions of the scored EC10,
  EC50, NEC and NSEC are given with the scoring.
- The table of designs no longer gives the offset of each log axis, which is
  in the supplement, and it calls the shape-16 design the noisy negative
  binomial design, as the text does.
- The abstract counts the limits as the Methods do: eleven, ten on the
  divergent share from zero to 20% and one without a limit. It had read as
  eleven limits and no limit.

The supplement was completed on 15 December 2026 from the code and the
collated tables, with no new runs. Only the record of AI use waits for RF.
Checking the article against the code while writing it changed these
statements in the article:
- The calibration results now give the coverage of the EC10 and EC50 separately
  for fits with fewer than half their posterior draws beyond the tested range. About half the
  true EC10 values were beyond that range, and those fits are covered close to
  94% whatever the sampler does, so the pooled coverage looked flatter than it
  is. In the other fits the coverage was slightly below 94% from about 1%
  divergent and about 90% above 40%. The recommendation is unchanged, because
  the intervals of the model-averaged EC10 and EC50 did not fall short in
  the same way.
- The negative binomial and beta-binomial designs were fitted to the same 13
  equations as the Gamma and binomial designs, and the full equation set adds
  `necsigm` as well as the eight hormesis equations.
- The priors were fixed separately for each curve, and the description of the
  regularising set gives how it centres and narrows the priors on `top` and
  `bot`.
- The seeds: each combination of curve, design and prior set has its own
  index, but the two prior sets at a design, and the full-set and derived-prior
  fits, use the datasets of the fits they are compared with.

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
peer review (RF, 2026-11-24). The manuscript proposes the 20% rule, as a
precaution (RF, 2026-12-14); the package does not adopt it yet.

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

The refit code was written and piloted on 4 December 2026, on three records
under both prior sets: R05 (binomial), R38 (a pooled record with a Gamma
response and the prior on `top` from the reported control) and R39 (a Gaussian
response with censored values, three observations per concentration and the
`all` set of 24 equations). Each refit reproduced the data, family and request
of the reanalysis's fit, kept R38's prior on `top`, and took every other prior
from its set. Under the record's own prior set, each equation's estimates were
within about 10% of those of the reanalysis's fit, apart from `ecxsigm` of R39,
whose weight was 0.00002, and `ecxll5` differed no more than the other
equations. R39's `ecxhormebc4`, which failed to fit in the reanalysis, fitted
under both sets. One result depends on the seed. In R38's refit at the default
sampler settings, every decline equation failed the Rhat or
effective-sample-size criterion, so the unscreened average kept only the flat
equation (`ecxflat`), whose estimates are censored at the highest
concentration; the reanalysis's fit of R38 kept five equations. After the
failing equations were refitted, the two averages agree within 2% to 11%. The
pilot puts the 102 production refits (51 records under two prior sets) at 35 to
38 task-hours, against the earlier estimate of 100 to 200.

The production refits ran on 10 December 2026 and took 35 task-hours. Every
refit fitted all of its record's equations, on the data and response family of
the reanalysis's fit, and under the record's own prior set every equation's
priors equal those of the reanalysis's fit. An agent that wrote none of the
code reviewed the results and found them complete and correctly collated. It
found four faults in the checking scripts, which were fixed without changing
any table.

Under the record's own prior set, the refits reproduce the reanalysis's fits
less closely than in the pilot. Half of the 724 equations differ by less than
1% in the NEC or NSEC and by less than 0.4% in the EC10. However, 73
equations, in 25 records, differ by more than 10% in at least one of the NEC
or NSEC, the EC10 and the EC50. The differences are concentrated in poorly
sampled fits. Of the 271 equations whose two fits both met the Rhat,
effective-sample-size and divergence criteria, 7 differed by more than 10%,
all in the NSEC alone; of the other 453 equations, 66 did. The unscreened
averages of 9 of the 51 records differ by more than 10%, and in each of them
a different set of equations passed the Rhat and effective-sample-size
criteria than in the reanalysis's fit. Each refit changed both the seed and
the version of `bayesnec` (from `873277eb` to the production commit), and
these data cannot separate the two. A refit at the production commit with
each stored fit's own seed would measure the effect of the version, and a
refit with a second new seed would measure the effect of the seed alone.
Neither has been run.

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

Posterior calibration (Säilynoja et al. 2026), which tests fits conditional on
observed data, was planned for about six records. RF ruled on 14 December 2026
that it will not be run, with the refit of 25 records under a second seed,
because neither would change the article's conclusion. The records hold no fit
of `ecxexp` above 0.09% divergent, and the choice between the 20% limit and no
limit changes an estimate by more than 10% in three records (R07, R33 and R49).
The omission is stated in the article as a limitation.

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
against −1%, and −23% and −17% at `geo_r3_p70_log`, against −10%. The error is
larger under the moderate prior although the T1 truths are inside its range.
For T2, which has no NEC, the EC10 error under rule none is −5% and −2% at R15,
against +2%, and −13% and −9% at `geo_r3_p70_log`, against −9%. In the
calibration check, the 95% intervals of `beta` included the true value in 93%
to 96% of the runs under the derived priors, against 82% to 94% under normal(0,
5), where 94% is expected.

These results are reported in full in the manuscript, with a discussion of
their possible reasons (RF, 4 December 2026). The reasons below were inferred
from the collated tables and from the posterior of `beta` in the stored fits,
which was read without refitting.

Screening probably changes the estimates less under the derived priors because
at least one equation able to level off above zero passes the screen. Six
equations of the decline set level off above zero, as both true curves do:
`nec4param`, `ecx4param`, `ecxll4`, `ecxll5`, `ecxwb1` and `ecxwb2`. Under
normal(0, 5), rule p0125 dropped all six in 49 or 50 of the 50 datasets of each
truth at both designs. The weight was then shared among equations that decline
towards zero, whose NEC errors are large. For example, the median T1 NEC error
of `ecxexp` at R15 was +147%. Under the strict prior, at least one of the six
passed rule p0125 in every dataset. Under the moderate prior, at least one
passed in 60% to 92% of the datasets, and in the others all six were dropped as
under normal(0, 5). This agrees with the larger effect of rule p0125 under the
moderate prior than under the strict one.

Without a screen, the NEC is lower under the derived priors because the
estimates of each equation fitted with the derived prior are lower. The model
weights changed little. In the T1 datasets, the NEC of `nec4param` was lower
under the derived prior than under normal(0, 5) in 49 or 50 of the 50 paired
datasets at each design and level, by a median of 9% to 21%. The other four
equations that level off and receive the derived prior have no threshold. For
them the NSEC, the concentration at which the curve falls below the lower 1%
quantile of the control response, is used in place of the NEC in the model
average. Their NSEC was lower in 88% to 100% of the datasets. `ecxll5` is
fitted with normal(0, 5) at every level, and its estimates were identical. The
median weight of `nec4param` was 0.19 to 0.24 under every prior. The estimates
of a single equation do not depend on the resampling of the model average, so
the different averaging seeds do not explain the change.

The likely mechanism is the ridge that D1 shows. In both T1 truths, the decline
from 90% to 10% of the range is narrower than the smallest gap between tested
concentrations: 0.072 against 0.125 at R15, and 0.28 against 0.41 on the log
axis of `geo_r3_p70_log`. Curves too shallow to decline within the gap do not
fit the data. Steeper curves fit about equally well, provided their threshold
is later in the gap. Above the shallowest curve that fits, the posterior of
`beta` therefore depends on its prior. When most of the prior probability is on
shallower curves, the fitted curves are shallower and their thresholds earlier.

Two features of the results agree with this mechanism. First, the change is
largest for the NEC, smaller for the EC10 and close to zero for the range EC50.
Under the strict prior and rule none, the median paired changes of the model
average are −12%, −9% and −2% at R15, and −14%, −6% and −1% at
`geo_r3_p70_log`. This order is expected when a fitted curve becomes shallower
but still passes through the responses on either side of the decline. Second,
the size of the bias varies with the share of the prior's probability above the
true `beta`, not whether the truth is inside the prior's 95% range. That share
is 1% to 2% under the strict prior, 14% to 19% under the moderate prior and 25%
to 34% under normal(0, 5). The T1 NEC errors under rule none follow the same
order at both designs. The moderate prior includes the truths in its 95% range,
but most of its probability is on shallower curves.

The posterior of `beta` in the stored simulation fits was then summarised,
without refitting, to test the mechanism directly (4 December 2026; 600 fits).
Four results agree with it. First, for `nec4param` under normal(0, 5), the
upper end of the posterior is what the prior gives once curves too shallow for
the data are excluded. If the posterior were the prior cut off below a limit,
the 5% quantile of each fit would predict its 95% quantile. Across the 50 T1
datasets, the median 95% quantile was 10.5 at R15, against 10.6 predicted in
this way, and 9.3 at `geo_r3_p70_log`, against 10.0. The lower end differs much
less between the priors: at R15 the median 5% quantile was 2.3 under normal(0,
5), 2.1 under the moderate prior and 1.7 under the strict prior, whereas the
95% quantile was 10.5, 4.4 and 3.5. Second, the fitted curves are shallower
than the truth under the derived priors. The posterior median of `beta` was
below the true value in every T1 dataset under the strict prior at both
designs, and in 78% and 82% under the moderate prior, against 12% and 30% under
normal(0, 5). Paired on the same dataset, the posterior median of `beta` was
lower under the derived prior in 90% to 100% of datasets for each of the five
equations that level off and receive the derived prior. Third, `beta` and `nec`
of `nec4param` were positively correlated over the draws in 299 of the 300 T1
fits (median Spearman correlation 0.39 to 0.69 by design and prior), so a
steeper curve went with a later threshold. Fourth, across the paired datasets,
a larger fall in the posterior median of `beta` went with a larger fall in that
of `nec` (Spearman correlation 0.20 to 0.68).

One result needed a further explanation. Under normal(0, 5) the fitted curves
were steeper than the truth in most datasets, and on the ridge a steeper curve
goes with a later threshold. Yet the NEC of `nec4param` was close to the true
value (median error 0% at R15 and −8% at `geo_r3_p70_log`). The posterior of
`nec` shows why. Under normal(0, 5) it spreads across the whole gap that
contains the true threshold: its 5% quantile is at the start of the gap and its
95% quantile 0.90 to 0.92 of the way across. Its median therefore falls near
the middle, 0.47 of the way across at R15 and 0.42 at `geo_r3_p70_log`. Both
true thresholds happen to lie near the middle of their gap, 0.48 and 0.54 of
the way across. The single-equation runs at R15's design (arm A of Part 2) show
what happens elsewhere in the gap. They placed the true threshold at the start,
the middle or 0.9 of the way across, with steepness k = 1, 3 or 10, where k is
the width of the gap divided by the distance over which the curve falls by a
factor of e (3.8 for R15's T1 curve). For k = 3 and 10, the median NEC estimate
was about 0.19, the middle of the gap, with the threshold at the start or the
middle, so the errors were +53% and +2%. With the threshold 0.9 of the way
across, the estimate was again 0.19 for k = 10 (−19%), but 0.34 for k = 3
(+44%), because that decline continues past the end of the gap. The small NEC
error under normal(0, 5) in this analysis therefore depends on the position of
the true threshold in the gap. Under the derived priors the posterior of `nec`
is concentrated earlier in the gap: its median is 0.15 to 0.16 of the way
across under the strict prior and 0.27 to 0.28 under the moderate prior.

The T2 results agree with a different form of the same explanation. The T2
decline from 90% to 10% of the range is about as wide as the smallest gap at
R15 (0.124 against 0.125) and wider at `geo_r3_p70_log` (0.47 against 0.41).
Its steepness is therefore bounded by the data from above as well as from
below. Under normal(0, 5), the median 95% quantile of `beta` of `ecxll4` was
6.2 at R15 and 5.5 at `geo_r3_p70_log`, against about 10.6 and 10.2 if the
posterior were the prior cut off below a limit. The fitted curves are still
shallower under the derived priors. Paired on the same dataset, the posterior
median of `beta` of `ecxll4` was lower under the derived prior in 82% to 100%
of the T2 datasets. The median paired change in the T2 EC10 is −8% (strict) and
−5% (moderate) at R15, and −6% and −2% at `geo_r3_p70_log`. When the steepness
is bounded by the data on both sides, the posterior depends on how the prior's
density changes across the range the data allow, not on the prior's probability
above the truth. Across that range the density of each derived prior falls as
the curve becomes steeper, whereas the density of normal(0, 5) is almost
constant. This is a possible reason for the change of −5% under the moderate
prior at R15, whose probability above the T2 truth (27%) is close to that of
normal(0, 5) (24%).

The NEC bias cannot appear in the calibration check, because there the true
curves are drawn from the prior used in the fit. In the model-average
simulation the T1 true curves are fixed and steeper than most curves under the
derived priors. Two points remain untested. Each design has a single T1 truth,
so the dependence of the bias on the true steepness was not measured. A truth
near the centre of the derived prior would be expected to show less bias. The
derived priors were also not run with the true threshold elsewhere in the gap.
Because they place the threshold earlier, they would be expected to give a
smaller error than normal(0, 5) for a threshold near the start of the gap, and
a larger one near its end.

Taken together, the results suggest that the divergent transitions under
normal(0, 5) and the bias under the derived priors have one source. When the
whole decline is between two tested concentrations, its steepness is bounded by
the data from below but not from above. Under normal(0, 5) the posterior
extends along the ridge to very steep curves, and sampling that part of the
posterior produces divergent transitions. Under a design-derived prior the
steep part of the ridge has little prior probability, and the NEC estimate then
depends on the prior's assumption about steepness. In these two designs, the
NEC closest to the truth was obtained under normal(0, 5) without a screen or
under the 20% rule: −1% and 0% at R15, and −10% and −9% at `geo_r3_p70_log`.
That result depends on the true threshold being near the middle of the gap. The
threshold is located by the data only to within the gap, and the estimate
within the gap is determined by the prior, whichever prior is used.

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

All production runs are complete, and no further fitting will be done (RF,
2026-12-14). The remaining work turns `notes/results-to-date.md` into the
article, in this order.

1. The summaries that the results note took from the check scripts are moved
   into functions in `R/`, so that the article computes every number and draws
   every figure from the collated tables, as its rules require. The figure
   scripts in `analysis/` then call the same functions. This is done when the
   note's figures are reproduced from those functions.
2. The Methods are brought up to date: the analyses described as planned are
   described as run, the posterior calibration on records is removed, and the
   scoring of each dataset (an estimate off by more than 25%, an interval
   containing the truth) is added.
3. The Results are written in the order of the specification (section 9),
   with the comparison across all eleven limits as its own section, and the
   Discussion, Introduction and Abstract follow.
4. The supplement takes the displays that do not fit the journal's limit of 12
   figures and tables.
5. The prose check, a render, and then your review of the full draft.
