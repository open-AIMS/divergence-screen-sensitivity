# Results of the divergence-screen study to date

This compendium measures how screening the equations of a `bayesnec` model
average on their divergent transitions changes the estimated NEC, NSEC, EC10 and
EC50. All the analyses of the manuscript plan have now been run except the
posterior calibration on records, and their results were spread across the Part
reports, the ruling note, the plans and the output of eleven check scripts. They
are brought together here as they stood on 11 December 2026. Three decisions are
needed from RF: whether the 20% limit stands, whether to refit 25 records with a
second seed, and whether to build and pilot the posterior calibration on records
now.

## Background

`check_sampling()` fails an equation whose share of divergent transitions
exceeds a limit, and `screen_models()` then drops it and recomputes the model
weights over the equations that remain (`bayesnec` #597). The default limit is
0.125% of the retained draws (10 of the 8,000 that `bnec()` keeps by default).
The question arose from record R15, a growth-rate test with five concentrations
and two observations at each, in which all the equations able to describe a
decline levelling off above zero failed that limit.

Eleven rules were applied: limits of 0, 0.1, 0.125, 0.25, 0.5, 1, 2, 5, 10 and
20% of the draws, and no limit. Three of them are compared in most figures, and
Figures 14–18 show all eleven. Each fails an equation
whose largest Rhat exceeds 1.01 or whose smallest effective sample size is below
400. Rule none adds no limit on divergent transitions, rule p0125 adds the
default limit of 0.125%, and rule p20000 adds a limit of 20% (1,600 of 8,000
draws). RF adopted the 20% limit for the reanalysis on 24 November 2026 and kept
it on 1 December, and the manuscript proposes it, although the package default
stays at 0.125% until the manuscript has been through peer review. A rule is
applied to the diagnostics stored with each fit, on one of two routes: the first
fits at the default sampler settings (the primary route), or with each equation
that failed `check_sampling()` refitted once at `adapt_delta` 0.99 and
`max_treedepth` 12, as the reanalysis did (the refit route). The rule under
study is rule p20000 on the refit route.

Each simulated design has two true curves, taken from R15's fits in the
reanalysis. T1 is the `nec4param` curve, constant up to a threshold and
declining above it, and T2 is the smooth `ecxll4` curve. Both level off at 0.70
of the control mean, except at the full-decline designs, where they fall to
zero. A design's name gives its concentrations (`R15` for R15's, `geo` for a
geometric series, `gamlog` and `binfull` for those shared by several Gamma and
binomial records, and `dense` and `fine` for two designs with more
concentrations), the observations at each concentration (`r1` to `r3`), the
lower plateau (`p70` or `full`), any family other than Gaussian (`gam`, `bin`,
`nb`, `bb`) and the log axis (`log`). For example, `geo_r3_p70_bin_log` is the
binomial geometric design with three observations per concentration, levelling
off at 0.70 of the control. Each design was fitted under both of `bnec()`'s
prior sets, the default (`"uninformative"`) set and the regularising set, with
50 datasets for each truth (100 at `R15_r2_p70`).

Figure 1 shows the true curves at 12 of the designs, with the first simulated
dataset of T1 at each, the responses divided by the true control mean (and by
the trials of a binomial or beta-binomial response). On the concentration scale
the truths do not change with the design: T1 has an N(S)EC of 0.185, an EC10 of
0.198 (0.188 where it declines to zero) and a range EC50 of 0.207–0.208, and T2
has an EC10 of 0.192 (0.152) and a range EC50 of 0.214. T1 falls from 90% to 10%
of its range between 0.188 and 0.26–0.27 (shaded in Figure 1). R15's
concentrations, the geometric series and the dense design each have one
concentration inside that decline (0.25, or 0.261 at the dense design), at which
13–16% of the range remains, whereas the fine design has three and the `gamlog`
and `binfull` designs none. The negative binomial data with the records'
dispersion are much noisier than those of the other families: in the dataset
shown, the three control observations ranged from 0.54 to 1.38 of the control
mean, against 0.96–1.08 in the Gaussian dataset of `geo_r3_p70_log`.

![Figure 1](figures/results_true_curves.png)

**Figure 1.** The true curves T1 (solid) and T2 (dashed) and the first simulated
dataset of T1 (points) at 12 designs, with the response divided by the true
control mean. The shading marks the concentrations over which T1 falls from 90%
to 10% of its range.

An error is the median over datasets of the ratio of the estimate to the truth,
given as a percentage, and coverage is the share of 95% intervals that contain
the truth. The no-effect estimate of a model average, the N(S)EC, mixes the
`nec` parameter of the threshold equations with the NSEC of the others in
proportion to their weights, and it is scored against the threshold of T1. Six
equations of the `decline` set have a lower asymptote, so that they can describe
a response levelling off above zero: `nec4param`, `ecx4param`, `ecxll4`,
`ecxll5`, `ecxwb1` and `ecxwb2`. They are called the lower-asymptote equations
below.

## Screening and the model average

The model-average arm fitted each dataset to the 15 equations of the `decline`
set (13 for the Gamma, binomial, negative binomial and beta-binomial responses,
to which `bnec()` does not fit `neclin` or `ecxlin`), formed the pseudo-BMA
average of `bnec()` over the equations passing each rule, and scored it against
the truth. Two cells replaced the `decline` set with the 24-equation `all` set,
the default of `bnec()`. Figure 2 gives the results for the threshold curve and
Figure 4 those for the smooth curve, on the refit route under both prior sets,
and Table 1 lists the values of Figure 2 for the default set. In Figure 2 the
triangles of rule p0125 are far from the circles of rule none at most designs
that level off at 0.70 of the control, whereas the squares of rule p20000 are on
or next to the circles at all but a few designs.

![Figure 2](figures/results_average_t1.png)

**Figure 2.** Median weight removed and median errors of the model average for
the threshold curve (T1) on the refit route, under rules none (circles), p0125
(triangles) and p20000 (squares). Each row is a design (50 datasets; 100 at
`R15_r2_p70`), and the blocks separate the prior sets and the designs that level
off at 0.70 of the control from those that decline to zero. The `all` rows were
fitted to the 24-equation set, `nb` has the dispersion of the records and
`nb900` a shape of 900.

Rule p0125 removed 0.95–1.00 of the weight at all but two of these designs, the
fine design and the negative binomial cell with the records' dispersion, because
the lower-asymptote equations receive almost all the weight before screening and
diverge in most fits, so that the weight passes to equations that decline
towards zero, such as `ecxexp`. The direction of the resulting bias depends on
the design (Figure 2). For example, at R15's concentrations the range EC50 was
overestimated by 119–141% and the N(S)EC by 35–190%, whereas at the geometric
designs the N(S)EC was underestimated by 27–57% and the EC10 by up to 51%. Rule
none gave errors of −11% to +6%, apart from the noisy negative binomial cell
described under response families below. Rule p20000 removed up to 0.82 of the
weight, and its errors were within 4 percentage points of those of rule none at
all but three designs. At `gamlog_r3_p70` its N(S)EC error was −14% against −4%,
at `geo_r3_p70_bb_log` its range EC50 error was +5% against −3%, and at the
noisy negative binomial cell its N(S)EC error was +135% against +172%.

Figure 3 shows the fits to one dataset in each of four cells, on the refit
route. Each is the dataset of its cell whose N(S)EC and range EC50 errors under
the three rules were closest to the cell's medians, and each model average was
rebuilt from the stored fits with the draw index that was scored. In T1 at
`R15_r2_p70` under the default set, the six lower-asymptote equations received
0.996 of the weight before screening, and their curves follow the data down to
the lower plateau. After the refit they had divergent transitions in 0.45–22% of
their draws, so rule p0125 removed all six. The equations that remained, for
example `ecxexp` with 0.30 of the weight, decline across the whole tested range,
and so does their average: its N(S)EC was 0.52 and its range EC50 0.50, against
true values of 0.185 and 0.207. Rule p20000 removed only `ecxll5` (22%
divergent, 0.13 of the weight), and its estimates were those of rule none (an
N(S)EC of 0.191 and a range EC50 of 0.209). The T2 dataset at `R15_r2_p70` gave
a similar result: rule p0125 gave a range EC50 of 0.50, whereas rule p20000
removed no weight, and both it and rule none gave 0.214. At `geo_r3_p70_log`
(regularising set) the equations that remained after rule p0125 decline from the
lowest concentrations, so that the N(S)EC was 0.083. Rule p20000 removed 0.64 of
the weight there, the four lower-asymptote equations that were 23–24% divergent,
but `nec4param` and `ecxwb2`, which it kept, describe a curve close to theirs,
and the N(S)EC was 0.17 under both rules none and p20000. Where the true curve
declines to zero (`R15_r2_full`), rule p0125 left all the weight on `ecxsigm`,
whose curve also declines to zero, so that the range EC50 changed little (0.209
against 0.213 under rule none). Its decline begins at lower concentrations,
however, and the N(S)EC fell from 0.174 to 0.140.

![Figure 3](figures/results_fits_average.png)

**Figure 3.** Fits to one dataset in each of four cells, refit route. Left: the
posterior median curve of each equation, grey where it passes both rules, violet
where rule p0125 removes it, and dashed violet where rule p20000 also removes it
(for divergent transitions, or for Rhat or effective sample size). Right: the
model average under each rule, with its posterior median (lines) and 95%
interval (bands), and above it the N(S)EC and range EC50 of each average with
their 95% intervals, the black tick marking the true value. The dotted line is
the true curve and the points are the data, both divided by the true control
mean.

Under the regularising set the pattern was similar. Rule p0125 removed 0.96–1.00
of the weight at these designs (0.52 at the fine design and 0.49 at the noisy
negative binomial cell), the range EC50 error at R15's concentrations was +112%
to +120%, and the N(S)EC error at the geometric designs was −29% to −55%. Rule
p20000 gave errors within 4 percentage points of those of rule none at each
design apart from the noisy negative binomial cell. The overestimate of "up to
about 120%" in the plan's argument was therefore measured under the regularising
set; under the default set it is up to 139% with the `decline` set and 141% with
the `all` set.

The results for the smooth curve (T2) were similar (Figure 4). Under rule p0125
the range EC50 error at R15's concentrations was +104% to +134% under the
default set and +87% to +111% under the regularising set, and at the other
designs levelling off it was up to +53%. With the `decline` set, rule p20000
removed no more than 0.15 of the weight except at `gamlog_r3_p70` (0.81–0.82),
and its errors were within 4 percentage points of those of rule none.

![Figure 4](figures/results_average_t2.png)

**Figure 4.** Median weight removed and median errors of the model average for
the smooth curve (T2), as in Figure 2. T2 has no threshold, so no N(S)EC error
is given.

Where the true curve declines to zero, screening changed the estimates less,
possibly because the equations that pass rule p0125 can also describe a decline
to zero. Under rule p0125, at R15's concentrations and at `geo_r3_full_log`, the
N(S)EC of T1 was underestimated by 21–27% and its EC10 by 11–22% under both
prior sets, whereas the range EC50 error was 0% to +3%. At these designs rule
p20000 gave errors within 1 percentage point of those of rule none, which ranged
from −12% to +14%.

At the binomial design with one observation of 15 trials at each of six levels
(`binfull_r1_full_log`), keeping the divergent equations overestimated the
estimates under the default set. Rule none gave EC10 errors of +16% (T1) and
+19% (T2), range EC50 errors of +13% and +9% and an N(S)EC error of +19%, and
rule p20000 gave +12%, +17%, +9%, +5% and +15%. Rule p0125, which removed 0.88
and 0.63 of the weight, gave −1%, +10%, +5%, +1% and +1%. The calibration check
at this design (see the calibration section) found the fits close to calibrated,
which suggests that the overestimate comes from one observation per level under
these priors, not from the sampler.

Without the refit, more of the weight is on equations more than 20% divergent.
At `gamlog_r3_p70` under the default set, for example, rule p20000 on the
primary route gave an N(S)EC error of −44% for T1, against −3% under rule none.

## Response families and the full model set

The negative binomial and beta-binomial families, used by four and five records,
were simulated at the analogue of `geo_r3_p70_log`, with dispersions set to the
medians over those records (shape 16 for the negative binomial; `phi` 28 and 100
trials for the beta-binomial). At shape 16 the coefficient of variation of the
control response is 0.25, against 0.03–0.05 for the Gaussian, Gamma, binomial
and beta-binomial cells. The N(S)EC error of this cell under rule none was +172%
(default set) and +91% (regularising set), whereas its EC10 and range EC50
errors were −6% to +3%. Rule none removed no weight in 45 and 46 of the 50 T1
datasets on the refit route, so the error does not come from dropping equations,
and a reading of the fits suggested that it may come from equations without a
threshold placing the NSEC late. RF added a cell identical except for a shape of
900 (coefficient of variation 0.05). Its N(S)EC error under rule none on the
refit route was −11% under both prior sets, close to the other families, so the
error of the first cell appears to come from the noise of its data, not from the
negative binomial family.

The results of the beta-binomial cell were close to those of the binomial cell
(Figure 2). For example, rule p0125 overestimated the range EC50 of T1 by 63%
under both prior sets (50% in the binomial cell), and rule p20000 removed
0.72–0.73 of the weight (0.49–0.78).

The 24-equation `all` set includes eight hormesis equations (e.g. `nechorme` and
`ecxhormebc5`). It was fitted at `R15_r2_p70` and `geo_r3_p70_log` to the
datasets of the `decline` cells, with their fit seeds, so that only the equation
set differs. Under rules none and p20000 the paired change in each estimate was
at most 3% (median over datasets), although on the refit route the hormesis
equations received a median of 0.19–0.31 of the weight under rule none and
0.20–0.34 under rule p20000. Under rule p0125 they received 0.07–0.13 at R15's
concentrations and 0.25–0.45 at `geo_r3_p70_log`, where the N(S)EC was then
underestimated by 31–38% against 55–57% with the `decline` set.

## Stacking weights

Pseudo-BMA weights give a curve shape more weight the more equations of that
shape a set contains, whereas stacking weights do not (Yao et al. 2018). The
stored sets at `R15_r2_p70` (regularising set) and `geo_r3_p70_log` (default
set), 200 datasets in all, were therefore weighted again with
`loo::stacking_weights()` on the pointwise log predictive density of the
pseudo-BMA weights. Before screening, the lower-asymptote equations received
0.80–0.91 of the stacking weight, against 0.98–1.00 of the pseudo-BMA weight.
Rule p0125 removed 0.79–0.92 of the stacking weight, and the range EC50 was
still overestimated: on the refit route by 104–107% at R15's concentrations and
35–36% at `geo_r3_p70_log`, against 112–118% and 22–28% with pseudo-BMA weights.
With stacking weights the bias in the EC10 at R15's concentrations was smaller
(+4% to +16%, against +30% to +35%). Rule p20000 with stacking weights gave
errors within 5 percentage points of those of rule none. At least at these two
designs, screening therefore biased the average under both weighting methods,
although the size of the bias differed. In Figure 5 the triangles of rule p0125
are about as far to the right of the circles in the range EC50 panel with
stacking weights as with pseudo-BMA weights, and closer to them in the EC10
panel at R15's concentrations.

![Figure 5](figures/results_stacking.png)

**Figure 5.** Median weight removed and median errors of the model average with
pseudo-BMA and with stacking weights, refit route, under rules none (circles),
p0125 (triangles) and p20000 (squares), 50 datasets per truth and design.

## Dense and fine designs

In two further designs, more concentrations were placed inside the declines of
the true curves. The dense design is a careful conventional test: a control and
10 concentrations in a geometric series with a ratio of 1.565, three
observations at each, which puts one level inside each T1 decline and two inside
each T2 decline, as many as a ratio of 1.5–1.7 allows. The fine design is a best
case, as if a range-finding test had located the decline: a control and 14
concentrations at a ratio of 1.162, with three levels inside each T1 decline and
four inside each T2 decline. Both were run in the model-average arm, and the
dense design also in the single-equation arm and the calibration check. The
comparator is R15's concentrations with three observations (`R15_r3_*`).

![Figure 6](figures/results_divergent_share.png)

**Figure 6.** Share of the first fits of each equation in five bands of
divergent share, at R15's concentrations with three observations, the dense
design and the fine design, with the fits of both truths pooled (100 fits per
equation, design and prior set). Rule p0125 fails a fit in the three darker
bands and rule p20000 in the two darkest.

Over the first fits of both truths at `dense_r3_p70`, the five lower-asymptote
ECx equations had median divergent shares of 18–27%, and 48–64% of their fits
were more than 20% divergent, against 11–22% and 23–57% at `R15_r3_p70` (both
prior sets; Figure 6), so the dense design did not reduce the divergent
transitions. `nec4param` had a median share of 2–3% and no fit above 20% at
either design. Rule p0125 therefore removed almost all the weight at the dense
design, and the N(S)EC of T1 was underestimated by 50% and its range EC50
overestimated by 41–43% (Figure 2). Rule p20000 removed 0.80 of the weight for
T1, but its errors were within 3 percentage points of those of rule none (+8%
against +6% for the N(S)EC). At the fine design, by contrast, divergent
transitions were rare (Figure 6): the median share of each lower-asymptote
equation was below 0.05% (5% for `ecxll5` under the default set), and no more
than 3% of the fits of any of them were above 20%. Rule p0125 then removed
0.52–0.53 of the weight for T1, with errors of −6% to +6%, and rule p20000
removed none. One pair of truths suggests, therefore, that more concentrations
reduce the divergences only where several fall inside the decline. Figure 6 also
shows that the equations without a lower asymptote seldom diverged, apart from
`nec3param` and `neclin` at R15's concentrations, of whose fits 17–21% and
36–41% had divergent transitions, although none above 20%. Why the dense design
gave more divergent fits than R15's concentrations has not been examined,
although with a single level inside each T1 decline the data may still bound the
steepness from below only, as they do at R15's concentrations.

## Origin of the divergent transitions

The single-equation arm fitted `nec4param` on its own, with the true threshold
at the start of the gap that contains it, midway across, or 0.9 of the way
across, and a steepness k of 1, 3 or 10, where k is the width of the gap divided
by the distance over which the curve falls by a factor of e (R15's own curve has
k = 3.8). Each of the nine truths was simulated 100 times at R15's
concentrations with two observations (D1) and with three (D1_r3), and at the
dense design, under both prior sets.

At R15's concentrations 98–100% of the first fits failed rule p0125, with a
median divergent share of 1.9–2.5%, and none was more than 20% divergent; after
the refit 81–86% still failed rule p0125. With no concentration inside the gap,
any threshold within it fits the data about equally well if the decline is steep
enough, and the divergent transitions appear to arise along that ridge between
`nec` and `beta`. The NEC error of D1 depends on the position of the true
threshold in the gap. With the threshold at the start of the gap the error was
+47% to +56%; midway it was −2% to +2% for k = 3 and 10 (+11% and +23% for k =
1); at 0.9 of the way it was −19% to −23% for k = 10 and +22% to +67% for k = 1
and 3 (Figure 7). The pattern was similar with three observations and under both
prior sets. At the dense design 86–87% of the first fits failed rule p0125, and
the NEC errors were smaller, −18% to +19%. Because `nec4param` stays below 20%
divergent, rule p20000 never dropped it for its divergent transitions, and its
NEC error is set by the position of the threshold in the gap, which no screen
changes.

![Figure 7](figures/results_single_equation.png)

**Figure 7.** Median NEC error of `nec4param` fitted alone (first fits), by the
position of the true threshold in the gap between tested concentrations and the
steepness k, at R15's concentrations with two observations (D1) and three
(D1_r3) and at the dense design (100 datasets per point).

Figures 8 and 9 show one fit of `nec4param` at each position of the threshold,
for k = 3 and k = 10 at D1, each the dataset whose NEC error was closest to the
median of its scenario. With the threshold at the start or the middle of the
gap, the fitted NEC was 0.184 in all four fits, close to the midpoint of the gap
(0.1875), whereas the true NEC was 0.125 or 0.1875, and its 95% interval covered
most of the gap (0.12–0.24). With the threshold 0.9 of the way across (0.2375),
the fitted NEC was 0.182 for k = 10 and 0.286 for k = 3. With the shallower
decline the true response at 0.25 was still 0.92 of the control mean, so that
the data were also consistent with a threshold above 0.25, and 59% of the `nec`
draws of that fit were beyond it (Figure 9). In the four fits with the threshold at the start or the middle, 95–98% of the
`nec` draws were inside the gap, and the steepness was bounded from below only:
`beta` ranged from about 2.6 to 11 (5th to 95th percentiles), with draws up to
19–21. The divergent transitions, 2.8–4.4% of the draws, were spread over the
same region, mostly at its steeper end (median `beta` 6.5–6.9, against 4.8–5.6
over all draws). In these fits, therefore, the divergences arose where a steep
decline allows a threshold anywhere in the gap, although one dataset per
scenario cannot show how general this is.

![Figure 8](figures/results_fits_single.png)

**Figure 8.** Fits of `nec4param` alone to one dataset of D1 for each position
of the true threshold and steepness k (first fits, default set): the posterior
median (line) and 95% interval (band) of the curve, the true curve (dotted) and
the data. The shading marks the gap between 0.125 and 0.25 that contains the
threshold. Above the curves are the fitted NEC with its 95% interval and the
true NEC (tick).

![Figure 9](figures/results_fits_draws.png)

**Figure 9.** The `nec` and `beta` draws of the fits in Figure 8 (8,000 each),
with the draws from iterations that ended in a divergent transition in violet.
The shading marks the gap and the dotted line the true NEC.

## Calibration of divergent fits

Simulation-based calibration (SBC) draws true parameter values from the prior,
simulates a dataset from each draw and fits the equation with that prior, so
that for a correct sampler the rank of each true value among the posterior draws
is uniform. With 99 posterior draws, 94% of 95% intervals are expected to
contain the truth. The six lower-asymptote equations and `ecxexp`, which seldom
diverges with Gaussian data, were each fitted to 500 datasets at `R15_r2_p70`
and `geo_r3_p70_log` under both prior sets, and at `geo_r3_full_log` and
`dense_r3_p70` under the default set. Five equations were fitted at the binomial
one-observation design with 15 and with 60 trials (300 datasets each, default
set), and the seven equations at the negative binomial and beta-binomial cells
(200 datasets each, both sets). Because a fit's own divergent share comes from
the run whose draws are ranked, each dataset was fitted a second time with
another seed, and the ranks of the first fit were grouped by the divergent share
of the second (Figure 10, with the values in Table 2). In Figure 10 the coverage
is close to the dashed line of 94% up to 20% in every panel. Above 20% it is
below the line under the default set, most of all at R15's concentrations above
40%, and under the regularising set at 20–40%, most of all at `geo_r3_p70_log`.

![Figure 10](figures/results_sbc_by_share.png)

**Figure 10.** Coverage of the 95% intervals of the EC10 and the range EC50 of
the first SBC fits, grouped by the divergent share of a second fit of that
dataset, with Clopper–Pearson 95% intervals (bars). The dashed line is the 94%
expected with 99 posterior draws, the shaded bands are those above 20%, and the
numbers give the fits in each band. The pooled default-set cells are
`R15_r2_p70`, `geo_r3_p70_log`, `geo_r3_full_log`, `dense_r3_p70` and the
binomial one-observation design at 15 and 60 trials; the pooled regularising-set
cells are `R15_r2_p70` and `geo_r3_p70_log`.

Under the default set the coverage of the EC10 and range EC50 in the pooled
cells was 92.9–94.9% up to 20% divergent, and 1.4–2.6 points below 94% at
20–40%, where the Clopper–Pearson intervals of the pooled cells (91.4–93.6% and
90.2–92.6%) exclude 94% (Figure 10). Above 40% it was about 91%, and at R15's
concentrations 85–89%, so the intervals of the EC estimates may be slightly too
narrow above 20%. The coverage of the NSEC was similar, at 93.6%, 92.2% and
91.2% in the pooled bins from 10–20% upwards. Under the regularising set the
coverage was 93.1–96.1% up to 20% and 92.6–92.9% at 20–40%, 1.6–2.5 points below
its value at 10–20%. The fall is at `geo_r3_p70_log` (from 96.0% and 95.7% at
10–20% to 92.2% and 92.5% at 20–40%), whose Clopper–Pearson intervals at 20–40%
have upper bounds of 94.2% and 94.5%, whereas at R15's concentrations the
coverage fell by no more than 0.8 points. The regularising set may therefore
need the limit as well, although the evidence comes from one design.

The coverage of the steepness `beta` in the pooled cells was 89% and 86% at
10–20% (default and regularising sets), 73% and 67% at 20–40%, and 61% and 60%
above 40%. In the fits of Parts 4 and 5 and the log-axis refit above 5%
divergent, the truth was above the interval far more often than below it, which
suggests that the intervals of `beta` in divergent fits miss the steepest
curves. Part 5 found the NSEC close to calibrated in fits with more than 5%
divergent, and the binomial one-observation design close to calibrated for the
EC estimates at 15 trials (89–96% over the bins), with intervals slightly too
narrow for `ecxll3` above 5%.

The negative binomial and beta-binomial cells, analysed separately, gave a
different pattern. Grouped by the second fit's share, the coverage of the EC10
and range EC50 was 91–95% at 10–20% but 82–87% at 20–40% under both prior sets,
with upper Clopper–Pearson bounds of 86–90%. The fall is due to `ecxexp` (Figure
11): its coverage at 20–40% is about half in all four panels, whereas the six
lower-asymptote equations remain close to the dashed line. In these two families
28–35% of its first fits were more than 20% divergent (median share 27–29% among
them), against 2% at `R15_r2_p70` and 8% at the dense design with Gaussian data,
and 31–38% had no divergent transitions at all. In its fits grouped at 20–40%,
the EC10 and range EC50 intervals contained the truth in 46–60% of cases, with
the truth below the interval in 38–53%, so the estimates were too high. The six
lower-asymptote equations had coverage of 91–95% at 20–40% in both families,
against 92–95% at 5–20%. The `ecxexp` fits more than 20% divergent were those
whose data looked like a single step between two adjacent concentrations (a
median of 1.00 of the variation between concentrations explained by the best
single step, against 0.85–0.96 for its fits without divergent transitions),
simulated from steep true curves (median true `beta` 4.8–5.4 on the fitted axis,
against −0.3 to 0.7). This appears to be the ridge described for `nec4param` in
the single-equation arm, in which a decline within one gap bounds the steepness
from below only. Why steep `ecxexp` curves seldom gave such fits with Gaussian
data has not been examined.

![Figure 11](figures/results_sbc_families.png)

**Figure 11.** Coverage of the 95% intervals of the EC10 and the range EC50 in
the negative binomial and beta-binomial cells, as in Figure 10, for `ecxexp`
(circles) and the six lower-asymptote equations pooled (squares). No `ecxexp`
fit was in the band above 40%.

## Design-derived priors on the steepness

The normal(0, 5) prior on `beta` allows curves far steeper than any of these
designs can resolve, but a fixed narrower prior would exclude different curves
in different concentration units (`bayesnec` #535). The prior on `beta` was
therefore derived from each design: its 95% range keeps the width of the decline
between a fraction of the smallest gap between tested concentrations (a third
for the strict level, a tenth for the moderate level) and the whole tested
range. It was applied to the ten equations whose `beta` sets that width, at
`R15_r2_p70` and `geo_r3_p70_log` (50 datasets per truth) and in SBC of four
equations at `geo_r3_p70_log` (300 datasets each), under the default set only.

Under the derived priors almost no fit was more than 20% divergent: in the SBC,
13–25% of the normal(0, 5) fits were above 20%, against none under the strict
prior and 2% of the `nec4param` fits under the moderate prior. Screening then
changed the estimates much less. Under rule p0125 the T1 NEC error at R15's
concentrations (primary route) was −12% (strict) and +11% (moderate), against
+177% under normal(0, 5), and at `geo_r3_p70_log` it was −24% and −28%, against
−57%. The intervals of `beta` contained the truth in 93–96% of the SBC fits,
against 82–94% under normal(0, 5). However, without a screen the NEC was
underestimated more under the derived priors: under rule none the T1 NEC error
was −11% (strict) and −8% (moderate) at R15's concentrations, against −1%, and
−23% and −17% at `geo_r3_p70_log`, against −10%. In Figure 12 the triangles of
rule p0125 are close to the circles of rule none under the strict prior at both
designs, and in the NEC panel the circles are further below zero under the
derived priors than under normal(0, 5).

![Figure 12](figures/results_betaprior.png)

**Figure 12.** Median weight removed and median errors of the model average for
the threshold curve (T1) under the prior normal(0, 5) on `beta` and the moderate
and strict priors derived from the design, primary route, default prior set,
under rules none (circles), p0125 (triangles) and p20000 (squares), 50 datasets
per row.

The evidence suggests one mechanism behind both results. In both T1 truths the
decline from 90% to 10% of the range is narrower than the smallest gap, so the
data bound `beta` from below but not from above, and above that bound its
posterior follows the prior. A derived prior puts most of its probability on
shallower curves, and on the ridge a shallower curve goes with an earlier
threshold. In paired datasets, the NEC of `nec4param` was lower under the
derived prior in 49 or 50 of 50 datasets at each design and level, by a median
of 9–21%, and the posterior median of `beta` was below the truth in all T1
datasets under the strict prior, against 12–30% under normal(0, 5). The change
was largest in the NEC, smaller in the EC10 and close to zero in the range EC50
(−12%, −9% and −2% at R15's concentrations under the strict prior). Under
normal(0, 5) the NEC appears to have been close to the truth because the
posterior of `nec` spreads across the gap with its median near the middle, and
both true thresholds happen to be near the middle (0.48 and 0.54 of the way
across); the single-equation arm gave errors of +47% to +56% with the threshold
at the start of the gap. Within a gap, therefore, the NEC appears to be located
by the prior, whichever prior is used. No package default is proposed from this
analysis.

## Model weights and the correction of `ecxll5`

The weight of each equation from its first fit was compared with its weight
after the refit, in one dataset at a time, over 11,200 pairs under the default
set and 6,000 under the regularising set. They correlated at 0.984 and 0.975,
with a median absolute difference of 0.0014 and 0.0008, which suggests that
divergent transitions change the pseudo-BMA weights little. The highest-weighted
equation was the same in only 65% and 70% of datasets, because weight is shared
among equations of similar shape.

`bayesnec` #600 corrected the curve of `ecxll5`, and the stored simulation
results were brought to the production commit by refitting only `ecxll5` in each
dataset with its original seed. When 12 stored datasets were refitted in full,
the 312 fits of the other equations had identical draws at both commits. After
the refit, the corrected `ecxll5` diverged about half as much as before (a
median of 1,808 of 8,000 draws under the default set, against 3,540).

## The 51 records

The 51 records (23 binomial, 11 Gaussian, 8 Gamma, 5 beta-binomial and 4
negative binomial) were refitted under both prior sets at the production commit
on 10 December 2026, keeping each record's formula, family, equation set, axis,
trials and sampler settings from the reanalysis, and any prior it had supplied.
Under each record's own prior set (38 default, 13 regularising), the refits
agree closely with the reanalysis's fits for most equations: the median
difference is about 1% in the NEC or NSEC and 0.3% in the EC10. However, 73 of
the 724 equations, in 25 records, differ by more than 10% in at least one
estimate. Of the 271 equations whose two fits both converged without divergent
transitions, 7 differ, all only in the NSEC, against 66 of the other 453, so the
differences appear to be concentrated in poorly sampled fits. The unscreened
averages of 9 records differ by more than 10%, six of them Gamma records, and in
each a different set of equations passed the Rhat and effective sample size
criteria. Each refit changed both the seed and the package version (from
`873277eb` to `d7dc65e8`), so these data cannot separate the effect of the seed
from that of the version, both of which are likely to act mainly on poorly
sampled fits. The detail is in `notes/record-refits-results.md`.

On the refit route under the records' own prior sets, rule p0125 removed a
median of 0.22 of the weight, more than 0.5 in 14 records and more than 0.9 in
2, and it changed the model-averaged N(S)EC by more than 10% in 11 records, the
EC10 in 10 and the range EC50 in 10 (by more than 25% in 8, 3 and 4 records).
Rule p20000 removed no weight in 33 records and more than 0.5 in 2, and it
changed an estimate by more than 10% in 3 records (the EC10 of R07, R33 and R49
and the range EC50 of R49, by 11–13%), and none by more than 13%. This suggests
that the 20% limit would change the reported estimates of few records. In Figure
13 the squares of rule p20000 are at or near zero change for most records,
whereas the triangles of rule p0125 are outside the dotted lines in 17 records:
5 of the 23 binomial, 3 of the 11 Gaussian, 4 of the 8 Gamma, 2 of the 5
beta-binomial and 3 of the 4 negative binomial records. This suggests that the
default limit may change the estimates of the Gamma, beta-binomial and negative
binomial records more often than those of the binomial and Gaussian records,
although each of those three families has eight records or fewer.

![Figure 13](figures/results_records.png)

**Figure 13.** The 51 records under their own prior set, refit route: the weight
removed by rules none (circles), p0125 (triangles) and p20000 (squares), and the
change in each model-averaged estimate from its value under rule none. Records
are grouped by family and ordered by the weight removed under rule p0125, and
the dotted lines mark changes of 10%.

Under the records' own prior sets, 5 of the 38 records under the default set and
6 of the 13 under the regularising set have an equation that fails only on being
more than 20% divergent, which rule p20000 drops. Before the correction of
`ecxll5`, the reanalysis's fits had equations above 40% in four records, all
under the default set (R16, R29, R41 and R46; `ecxll5` in each, and
`ecxhormebc4` also in R16). In the refits, `ecxll5` is above 40% in no record,
and one equation is above 40% under a record's own set (`ecx4param` of R41, with
0.06 of the weight). Under the other prior set, two records have such equations:
four hormesis equations of R16 under the regularising set (0.28 of the weight)
and `ecxwb1p3` of R23 under the default set (0.11).

Under its own prior set, 19 records keep at least 0.3 of the weight on equations
that fail only on divergent transitions and are no more than 20% divergent (2
beta-binomial, 5 binomial, 5 Gamma, 4 Gaussian and 3 negative binomial records).
These are the candidates for the posterior calibration on records.

## Estimates and weight removed across the divergence limits

All eleven rules were applied to the stored fits of the model-average arm, the
records and the second SBC runs, so no new fits were needed. The simulated
averages cover 20 designs (14 that level off at 0.70, including the two fitted
to the `all` set, and six that decline to zero), with both truths and both prior
sets: 2,100 datasets of T1 on each route, for the N(S)EC, which is scored for T1
only, and 4,200 of T1 and T2 for the EC10 and range EC50. Figure 14 shows six
measures against the limit: the share of these datasets whose estimate is off by
more than 25% (a ratio to the truth above 1.25 or below 1/1.25), the share whose
95% interval contains the truth, the share of the 51 records whose
model-averaged estimate under their own prior set changes by more than 10% from
its value under rule none (a ratio to that value above 1.1 or below 1/1.1), the
median weight removed, and the coverage of the pooled SBC fits of Figure 10
under each prior set. For the SBC coverage, the fits were grouped by the
divergent share of their second fit into the bands between successive limits.
Figures 15–18 give the median weight removed and the median errors at each
design on the refit route, a design under one truth, prior set and route being
called a cell.

On the refit route, the share of datasets with an estimate off by more than 25%
fell as the limit rose to 5% and changed little from 5% to no limit (Figure 14,
top panel). For the N(S)EC it was 74% at the default limit of 0.125%, 40% at 1%,
20% at 2%, 13.2–13.4% from 5% to 20% and 12.3% with no limit; for the EC10 it
was 41%, 22%, 13%, 10.0–10.3% and 9.8%, and for the range EC50 42%, 18%, 8.7%,
4.2–5.2% and 3.5%. The 95% interval of the N(S)EC contained the truth in 57% of
datasets at 0.125%, 82% at 1%, 94% at 2%, 98.3–99.0% from 5% to 20% and 99.3%
with no limit, and that of the EC10 and range EC50 in 91–93% at 0.125% and
98.0–98.5% from 2% (second panel). The limit of 2% gave more bad N(S)EC
estimates than 5% at several designs: 30–32% of datasets at `dense_r3_p70` (none
at 20%), 28–34% at `geo_r3_p70_log` (16%) and 74–76% at `gamlog_r3_p70`
(26–38%). The ordering appears not to depend on the threshold of 25%. With
thresholds of 10% and 50%, the limits below 5% again gave the most bad
estimates, whereas from 5% to no limit the shares differed by no more than 4.2
percentage points, and the lowest share was at 5% with the threshold of 10% and
with no limit with the threshold of 50%. Without the refit, the shares fell at
higher limits: the N(S)EC share was 58% at 2%, 32% at 5%, 22% at 10%, 21% at 20%
and 18.5% with no limit, and the range EC50 share 28%, 14%, 8.3%, 6.6% and 4.6%.
Some bad N(S)EC estimates remained at every limit, most of them at the noisy
negative binomial design (72–82% of its datasets from 1% upwards) and at
`geo_r3_full_log` (30–36% from 2% upwards).

The weight removed, by contrast, fell over the whole range of limits (Figure 14,
fourth panel). On the refit route the median over cells was 97% at 0.125%, 75%
at 1%, 71% at 2%, 61% at 5%, 36% at 10% and 13% at 20%. Without the refit it was
98%, 95%, 86%, 76%, 72% and 54% at these limits, and 18% with no limit. In the
records, the median weight removed on the refit route was 22% at 0.125%, 10% at
0.5–2%, 6% at 5% and zero from 10%. The share of records with an estimate
changed by more than 10% also fell over the whole range and, unlike the
simulated errors, did not level off above 5% (Figure 14, third panel). On the
refit route it was 20–22% for each estimate at 0.125%, 12–16% at 1%, 8–12% at
2%, 8–10% at 5% and 10%, and 0–6% at 20% (no record for the N(S)EC, three for
the EC10 and one for the range EC50).

The coverage of the SBC fits did not change steadily from one band to the next
(Figure 14, lower panels). Under the default set it was 92.9–98.1% for the EC10
and 91.7–95.4% for the range EC50 in the bands up to 20%, and 92.0% and 91.2%
above 20%, where the Clopper–Pearson intervals (91.0–92.9% and 90.2–92.1%)
exclude 94%. However, three bands below 20% also have intervals that exclude
94%: the range EC50 at 0.25–0.5% (91.7%) and 1–2% (92.3%), and the EC10 at 5–10%
(92.9%). With 22 intervals under each set, about one would be expected to
exclude 94% by chance, so these three bands may not indicate a fall in
calibration below 20%, although in all three the coverage is below 94%. Under
the regularising set the coverage was 92.1–97.4% up to 20%, and 93.1% and 92.8%
above it, and all the intervals include 94%.

To see whether the calibration changes abruptly at some divergent share, the
same fits were grouped into finer bands above 20%, with the EC10 and range EC50
pooled. Under the default set the coverage was 94.8% at zero, 93.0–93.9% in the
bands from 0 to 20%, 91.9–92.2% at 20–25%, 25–30% and 30–40%, and 90.8% and
90.6% at 40–60% and above 60%. The decline appears gradual: the Clopper–Pearson
intervals at 15–20% (92.4–95.1%) and 20–25% (90.2–93.6%) overlap, and no share
marks a break. Under the regularising set the coverage was 92.1–96.3% in every
band holding more than 200 fits, with no trend. In the count families, by
contrast, the SBC fits of `ecxexp` fell into two groups: 793 of the 800 were
either less than 10% divergent, with coverage of 91–97%, or 25–40% divergent,
with coverage of about half (46–56% in the bands holding more than 40 fits,
pooled over the prior sets), and only seven were 10–25% divergent. The other six
equations of those cells had coverage of 91–97% in every band holding more than
40 fits. In the simulated averages, however, no fit of `ecxexp` was more than
17.4% divergent on either route. The fits above 20% in the averages were mostly
those of the lower-asymptote equations, with fewer of `ecxll3`, `ecxwb1p3` and
`ecxwb2p3` and, in the `all` set, of `ecxhormebc5`.

![Figure 14](figures/results_limits_summary.png)

**Figure 14.** Six measures against the divergence limit, with (solid lines) and
without (dashed lines) the refit. From the top: the share of simulated datasets
whose estimate is off by more than 25%; the share whose 95% interval contains
the truth; the share of the 51 records, under their own prior set, whose
model-averaged estimate changes by more than 10% from its value under rule none;
the median weight removed over the simulated cells (black) and over the records
(grey); and the coverage of the 95% intervals of the pooled SBC fits of Figure
10 (first fits, without the refit) under each prior set, with Clopper–Pearson
95% intervals. In the SBC panels each point gives the coverage of the fits whose
second fit has a divergent share above the next lower limit and no greater than
this one, and the point at None that of the fits above 20%; the dashed line is
the 94% expected. The grey bands mark the default limit of 0.125% and the limit
of 20%.

At the designs that level off at 0.70, each median error was about constant from
2% upwards, and below 2% it changed abruptly to about its value at the default
limit, between 0.5% and 2% at most of these designs (Figures 16–18). The N(S)EC
error at the default limit was +107% to +190% at `R15_r2_p70` and
`R15_r2_p70_all`, +35% at `R15_r3_p70` under the default set, and −27% to −57%
at the `gamlog`, dense and geometric designs other than the noisy negative
binomial design (Figure 16). From 2% upwards it was −14% to +8% at all of these
designs except the noisy negative binomial design and `gamlog_r3_p70`. At
`gamlog_r3_p70` the error changed between 2% and 5% instead: it was −45% and
−46% at 2% and −7% to −14% from 5% to 20%, against −3% and −4% with no limit.
The fine designs had N(S)EC errors within 6% at all limits above zero. At the
designs that decline to zero, the errors changed more gradually; for example,
the N(S)EC error at `R15_r2_full` under the default set was −24% at 0.125%, −12%
at 1% and −4% at 20%. `binfull_r1_full_log` is the one design at which the
errors grew with the limit: under the regularising set its N(S)EC error was −4%
at 0.125%, +14% at 2% and +20% at 20%, and its EC10 error −7%, +12% and +18%.

Where the N(S)EC error changed abruptly, the EC10 and range EC50 errors did too,
by less for the EC10 (Figures 17 and 18). At `R15_r2_p70` under the default set,
the EC10 error of T1 was +44% at 0.125% and −1% to −4% from 2%, and the range
EC50 error was +139% at 0.125%, +136% at 0.5%, +9% at 1% and −1% to −3% from 2%.
At `geo_r3_p70_bin_log` the range EC50 error of T1 under the default set was
+50% at 0.125%, +46% at 0.5%, +32% at 1% and −5% to −6% from 2%. At
`gamlog_r3_p70` the range EC50 error of T1 was +19% and +21% at 2% and within 3%
from 5%.

At 20%, the median weight removed for T1 was 13–31% at R15's concentrations and
at `geo_r3_p70_log`, `geo_r3_p70_gam_log` and `geo_r3_p70_nb900_log`, but 48–82%
at `geo_r2_p70_log`, `geo_r3_p70_bin_log`, `geo_r3_p70_bb_log`, `gamlog_r3_p70`
and `dense_r3_p70`, and 65–72% at `binfull_r1_full_log` (Figure 15). Although
rule p20000 removed this much weight at some designs, the errors at 20% were
within 5 percentage points of those with no limit in all cells except the N(S)EC
of the noisy negative binomial design (84% and 135%, against 91% and 172%), the
N(S)EC of `gamlog_r3_p70` under the default set (−14%, against −4%), and the
range EC50 of T1 at `geo_r3_p70_bb_log` under the default set (+5%, against
−3%).

![Figure 15](figures/results_limits_weight.png)

**Figure 15.** Median weight removed at each simulated design against the
divergence limit, refit route, under the default (black) and regularising (grey)
prior sets, for T1 (solid lines) and T2 (dashed lines). Each panel has its own
vertical scale, and the grey bands mark the limits of 0.125% and 20%.

![Figure 16](figures/results_limits_nsec.png)

**Figure 16.** As Figure 15, for the median N(S)EC error of T1.

![Figure 17](figures/results_limits_ec10.png)

**Figure 17.** As Figure 15, for the median EC10 error.

![Figure 18](figures/results_limits_ec50.png)

**Figure 18.** As Figure 15, for the median range EC50 error.

Read together, these measures suggest a lower bound on the limit, at least for
the simulated designs, but do not locate an upper one. On the refit route,
limits below 5% gave more bad estimates and fewer intervals containing the truth
than limits of 5% or more, at each of the three error thresholds, and without
the refit the corresponding bound is about 10%. From 5% to no limit the
simulated averages were about equally accurate, and which limit did best
depended on the error threshold, so the simulated averages give no reason to
prefer 20%, or any limit, to no limit. Over that range, however, the median
weight removed fell from 61% to zero in the simulated cells and from 6% to zero
in the records, and the number of records with an estimate changed by more than
10% fell from four or five per estimate at 5% and 10% to at most three at 20%.
The simulations give no indication that those changes to the records would be
improvements, although not every record's design and family is represented in
the simulation.

The evidence for a limit, instead of no limit, comes from the single-equation
SBC fits. Under the default set their coverage declines gradually with the
divergent share, by about 4 points from zero to above 40%, and in the count
families the fits of `ecxexp` that were 25–40% divergent had intervals that
contained the true value about half the time. Because no fit of `ecxexp` in the
simulated averages was more than 17.4% divergent, the averages did not include
such fits, and they cannot show whether a limit protects an average that does.
Whether fits of that kind arise for the records is the question that the
posterior calibration on records would address. A limit between about 10% and
25% would exclude those fits of `ecxexp` and is above the range that made the
averages worse; 20% is in that range, but these data do not distinguish it from
15% or 25%. No limit between 20% and no limit was applied to the averages, so
these figures cannot show whether a limit such as 40% would give the same
errors.

## Work not yet done

Two analyses have not been run. The posterior calibration on records (Säilynoja
et al. 2026) tests whether fits are calibrated for data like each record, which
SBC averaged over the prior can miss; the plan runs it on about six records
under both prior sets, with about 100 fits per record, equation and set, after a
pilot on one record. The refit that would separate the seed from the version in
the records has been sized but not run.

The manuscript has drafted Methods with open TODO items. Its Results and
Discussion are outlines only, and the numbers above are not yet in its text.

## Decisions

### The divergence limit

The question is whether to keep the 20% limit for the reanalysis and the
manuscript, under both prior sets, now that the refits of `ecxll5`, the second
SBC runs, the prior-set variants, the dense design, the families and the record
refits are all in. We need the answer to rewrite the record paragraphs of
`notes/divergence-ruling.md` and to write the manuscript's Results.

The evidence is as follows:

- in the simulated averages, rule p20000 gives errors within 4 percentage points
  of rule none at all but three designs under the default set and all but one
  under the regularising set, whereas rule p0125 biases the averages by up to
  141%;
- across the eleven limits (Figure 14), limits below 5% made the simulated
  averages worse on the refit route, whereas from 5% to no limit they were
  about equally accurate, so the averages do not favour any limit over no
  limit;
- the single-equation coverage under the default set declines gradually with
  the divergent share, without a break at 20% or at any other share;
- under the default set, the coverage of the EC10 and range EC50 is 1.4–2.6
  points below 94% at 20–40% divergent and about 3 points below it above 40%,
  and at R15's concentrations it is 85–89% above 40%;
- under the regularising set, the coverage at `geo_r3_p70_log` now falls by
  3.2–3.8 points from 10–20% to 20–40%, which bears on the open question in the
  ruling note of whether that set needs the limit, although the upper bounds of
  its Clopper–Pearson intervals are above 94%;
- in the count families, fits of `ecxexp` more than 20% divergent were badly
  miscalibrated (46–60% coverage), and a limit of 40% would have kept them;
  almost all of these fits were 25–40% divergent, and almost all the other
  fits of `ecxexp` were less than 10% divergent, so any limit between about
  10% and 25% would exclude them, and no simulated average included such a
  fit;
- in the records, the 20% limit changes an estimate by more than 10% in at most
  3 records, and a limit of 40% would now drop one equation under the records'
  own sets.

We recommend keeping a limit, instead of no limit, as a precaution against fits
such as those of `ecxexp` above 25%, because in the simulations a limit of 5% or
more changed the averages little. The evidence suggests a limit between about
10% and 25% and does not single out 20% within that range. We recommend 20%
because it is the value already adopted for the reanalysis, used in the
manuscript draft and analysed throughout this note, and that it apply under both
prior sets, because the miscalibration of `ecxexp` occurred under both. The
record paragraphs of `notes/divergence-ruling.md` would then be rewritten from
the refits, including the correction that the earlier note omitted R16 from the
records above 40%, and committed with `analysis/ruling_evidence.R`.

### A refit of the records with a second seed

The question is whether to refit the 25 records with an equation differing by
more than 10% from the reanalysis's fit, under their own prior set, at the
production commit with a second new seed (25 tasks, about 11 task-hours). The
records will be reported from the refits, and the Methods describe the
reanalysis's fits as a check. A difference between seeds would show that poorly
sampled fits give different estimates from run to run, whereas a difference with
the version would suggest that the package changed fits other than `ecxll5`. If
the first and second refits differ from each other about as much as the first
differs from the reanalysis's fit, the version is unlikely to have a detectable
effect. We recommend this run. A refit at the stored seeds would separate the
version only if the reanalysis also fixed R's random number stream, because
`bnec()` draws its initial values from it.

### The posterior calibration on records

The question is whether to build the posterior calibration on records now and
pilot it on one record under both prior sets, before sizing the production run
for RF's agreement. It is the last analysis of the plan, and without it the
manuscript can show that divergent fits are calibrated only on average over the
prior, not for data like the records. The candidates are the 19 records listed
above, and about six would be chosen to cover the families and designs. We
recommend building and piloting it now, because it does not depend on the
answers to the first two questions: the refits under the records' own sets are
already collated.

## Tabulated values

**Table 1.** Values of Figure 2 for the default prior set: model-averaged
estimates for the threshold curve (T1) at the designs levelling off at 0.70 of
the control, refit route, default prior set: the median weight removed by rules
p0125 and p20000, and the median error of each estimate under rules none, p0125
and p20000, in that order (%). `nb` is the negative binomial cell with the
dispersion of the records (shape 16) and `nb900` the cell with shape 900; the
`all` cells were fitted to the `all` set.

| Design | Weight removed, p0125 / p20000 | N(S)EC error | EC10 error | Range EC50 error |
|---|---|---|---|---|
| `R15_r2_p70` | 1.00 / 0.17 | −1 / +174 / 0 | −4 / +44 / −4 | −2 / +139 / −2 |
| `R15_r3_p70` | 1.00 / 0.31 | −2 / +35 / −1 | −3 / +28 / −4 | −2 / +119 / −3 |
| `R15_r2_p70_all` | 1.00 / 0.29 | −1 / +190 / 0 | −5 / +47 / −5 | −4 / +141 / −5 |
| `geo_r2_p70_log` | 0.99 / 0.53 | −9 / −28 / −8 | −10 / −46 / −11 | −10 / −1 / −10 |
| `geo_r3_p70_log` | 1.00 / 0.24 | −10 / −57 / −8 | −8 / −31 / −9 | −6 / +22 / −6 |
| `geo_r3_p70_all_log` | 0.99 / 0.45 | −9 / −38 / −8 | −8 / −24 / −9 | −6 / +28 / −6 |
| `geo_r3_p70_gam_log` | 1.00 / 0.18 | −9 / −55 / −9 | −9 / −44 / −9 | −5 / +3 / −5 |
| `geo_r3_p70_bin_log` | 0.99 / 0.49 | −10 / −43 / −9 | −8 / −8 / −8 | −6 / +50 / −6 |
| `geo_r3_p70_bb_log` | 0.95 / 0.72 | −8 / −27 / −9 | −6 / +6 / −6 | −3 / +63 / +5 |
| `geo_r3_p70_nb900_log` | 0.99 / 0.15 | −11 / −56 / −10 | −10 / −51 / −12 | −7 / −2 / −7 |
| `geo_r3_p70_nb_log` | 0.45 / 0.05 | +172 / +148 / +135 | +3 / −1 / +3 | −6 / −5 / −6 |
| `gamlog_r3_p70` | 0.99 / 0.82 | −4 / −54 / −14 | 0 / −19 / −4 | +5 / +25 / +2 |
| `dense_r3_p70` | 1.00 / 0.80 | +6 / −50 / +8 | +5 / −12 / +3 | +3 / +41 / +1 |
| `fine_r3_p70` | 0.53 / 0.00 | −1 / −6 / −1 | +1 / −2 / +1 | +1 / +6 / +1 |

**Table 2.** Values of Figure 10 in the bands from 5%: coverage of the 95%
intervals of the EC10 and the range EC50 (EC10 / range EC50, %) of the first
fits, grouped by the divergent share of a second fit of that dataset. The pooled
default-set cells are `R15_r2_p70`, `geo_r3_p70_log`, `geo_r3_full_log`,
`dense_r3_p70` and the binomial one-observation design at 15 and 60 trials; the
pooled regularising-set cells are `R15_r2_p70` and `geo_r3_p70_log`. The last
column gives the number of fits at 20–40% and above 40%. With 99 posterior
draws, 94% is expected.

| Cells | Prior set | 5–10% | 10–20% | 20–40% | Above 40% | Fits |
|---|---|---|---|---|---|---|
| Pooled | default | 92.9 / 93.0 | 93.7 / 93.2 | 92.6 / 91.4 | 90.9 / 90.7 | 2,218 / 1,030 |
| `R15_r2_p70` | default | 92.7 / 92.2 | 93.9 / 92.7 | 91.2 / 91.2 | 85.4 / 88.8 | 466 / 89 |
| Pooled | regularising | 95.0 / 93.4 | 95.4 / 94.2 | 92.9 / 92.6 | 94.5 / 95.5 | 1,021 / 110 |
| `R15_r2_p70` | regularising | 94.4 / 93.1 | 94.8 / 92.9 | 94.0 / 92.6 | 100 / 100 | 434 / 16 |
| `geo_r3_p70_log` | regularising | 95.7 / 93.9 | 96.0 / 95.7 | 92.2 / 92.5 | 93.6 / 94.7 | 587 / 94 |

## Provenance

The numbers were printed on 11 December 2026, at commit `56eddfd`, by
`analysis/dense_check.R`, `priorset_check.R`, `families_check.R`,
`stacking_check.R`, `sbc2_check.R`, `betaprior_check.R`, `recfit_check.R`,
`recfit_sample_check.R` and `logaxis_check.R`, run with the library built at the
production commit of `bayesnec` (`d7dc65e8`), and by `analysis/records_check.R`
and `analysis/ruling_evidence.R` on 10 December. The results of Parts 1–5 are
also given in `analysis/part1.html` to `part5.html`, and the calibration and
binomial results in `notes/divergence-ruling.md`. The beta-prior numbers are
those of `betaprior_check.R` as reported in `notes/plan/manuscript-human.md`.

Figures 2, 4–7 and 10–13 were drawn by `analysis/results_figures.R` on 11
December 2026, and Figures 14–18 on 14 December, from the objects that the check scripts build, with the same library. Three summaries
were computed outside the check scripts from the collated tables: the effect of
the rules on the records and the 19 candidate records
(`data/records/records_tables.rds`), and the SBC coverage of the count families
by equation (`data/families/families_tables.rds`). Their scripts are in
`ignore/records/rules_summary.R` and `ignore/families/sbc_by_equation.R`, which
are not tracked; their code would be added to `records_check.R` and
`families_check.R` when the manuscript's Results are written.

Figures 1, 3, 8 and 9 were drawn by `analysis/example_figures.R` on 14 December
2026. The datasets of Figure 1 were simulated with the compendium's own
functions and are identical to the stored datasets. The fits of Figures 3, 8 and
9, made at `bayesnec` `d7dc65e8`, were copied from the HPC scratch directory of
the prior-set variants and read by `analysis/example_fits.R`, which writes
`data/examples/example_fits.rds`. It rebuilds each model average from the stored
seeds and stops unless the N(S)EC and range EC50 of every rule equal the stored
values, which they did. That requires `loo` 2.10.1 and `posterior` 1.7.0, the
versions on the HPC: with `loo` 2.8.0 the Bayesian bootstrap gives slightly
different weights, and a rebuilt N(S)EC differed by 0.2%.

The equations other than `ecxll5` were fitted at `bayesnec` `bd160b83`, and the
records' reanalysis fits at `873277eb`. Records appear only under their
anonymised IDs, with concentrations divided by each record's highest tested
concentration.