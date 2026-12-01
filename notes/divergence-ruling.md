# Ruling on equations with divergent transitions

Adopted by RF on 2026-11-24 for the reanalysis. It replaces the ruling of
2026-11-23, which dropped the equations failing only on divergent transitions
when their model weights summed to 0.5 or less, and to which RF had added an
upper limit of 20% divergent earlier on 2026-11-24. With that limit in place,
the weight test changed few simulated results and made the decision depend on
how the weights are computed, so RF kept the limit alone. This note states the
ruling, defines its terms, and gives the evidence behind it with the source of
each number. Records appear only under their anonymised IDs.

The simulation numbers in this version are final. They were computed by
`Rscript analysis/ruling_evidence.R` with the `ecxll5` equation and its
calibration cells refitted at the production commit of `bayesnec`, which
contains the correction of `ecxll5` in `bayesnec` #600 (`data/recfit`, section
11 of `notes/plan/manuscript-claude.md`), and with the second runs of the
simulation-based calibration (`data/sbc2`). On 2026-12-01 RF kept the 20% limit
on this evidence (see the section on the limit). The numbers for the records
remain those of the reanalysis's fits (Part 1) until the records are refitted
(see the open questions). The section numbers in each source line refer to the
output of `Rscript analysis/ruling_evidence.R`.

## The ruling

After the refit of equations failing `check_sampling()`, an equation is dropped
if it fails the Rhat or effective sample size criterion, or if more than 20% of
its retained draws are divergent. Every other equation is kept, whatever its
model weight.

The Rhat and effective sample size criteria are not relaxed. Every comparison
behind this ruling kept them: the alternative to a divergence screen was
always a screen on Rhat and effective sample size alone.

The evidence supports the EC10, EC50, NEC and NSEC of a kept equation with more
than 5% of its draws divergent, but not its curve parameters. Its steepness
parameter (`beta`) misses the steepest curves (see the calibration sections
below).

## Terms

- The refit is the reanalysis's: `adapt_delta = 0.99`, `max_treedepth = 12` and
  more iterations, applied once to each equation failing `check_sampling()` at
  the default sampler settings.
- The divergent share is the number of divergent transitions divided by the
  number of retained draws. The limit of 20% is 1,600 of 8,000 retained draws
  after the refit.
- The ruling is `check_sampling()` with its divergence limit set to 20% of
  retained draws in place of 0.125% (bayesnec#597). The decision does not use
  the model weights.

## Reason

A divergence limit of 0.125% drops the equations that can describe a response
levelling off above zero, because they diverge in most fits, and the model
average then overestimates the EC50 by up to 119%. However, the EC10, NEC, NSEC
and range EC50 of a divergent equation remain close to calibrated up to 20%
divergent. Under the default prior set their coverage declines gradually as the
divergent share increases, with no threshold, and is first lower than at
smaller shares above 20%, so the equations are dropped there. A limit on each
equation's divergent share does not depend on the model weights, and so not on
the weighting method or on how many equations of similar shape the set
contains.

## Evidence

All numbers are from simulated data with known true curves:
- 50 datasets per design and true curve (100 at the design of R15);
- two true curves, one with a threshold (`nec4param`) and one smooth (`ecxll4`);
- the `decline` set, of 15 equations for Gaussian data and 13 for the Gamma
  and binomial designs, to which `bnec()` does not fit `neclin` and `ecxlin`;
- the reanalysis's priors and refit settings.

Each design was fitted under the prior set of `bnec()` that the reanalysis's
rule chose for it: the regularising set for the three designs with two
observations per concentration, and the default (`"uninformative"`) set for the
other eight. The evidence is therefore given for each prior set separately. The
geometric designs (`geo_*_log` and `binfull_r1_full_log`) were fitted on the
log axis (`log1p`), which the reanalysis's rule chooses for them. A design's
name gives its levels (`R15` for those of R15, `geo` for geometric spacing,
`gamlog` for the design of the Gamma records, also fitted on `log1p`, and
`binfull` for that of the binomial records), its observations per
concentration (`r1` to `r3`), the shape of the response (`p70` for levelling
off at 0.70 of the control, `full` for declining to zero), a family other than
Gaussian (`gam`, `bin`) and the log axis (`log`). For example,
`geo_r3_p70_bin_log` is the binomial geometric design with three observations
per concentration, levelling off. Each equation was fitted first
at the default sampler settings (the first fit) and refitted where it failed
`check_sampling()`. A route is the set of fits from which the model average is
formed, either the first fits alone or with the refits in their place.

Errors are medians of the estimate's ratio to the truth, given as a
percentage. Coverage is the share of 95% intervals containing the truth.

### Screening removes the equations that fit a curve levelling off

The equations with a lower asymptote (`nec4param`, `ecx4param`, `ecxll4`,
`ecxll5`, `ecxwb1`, `ecxwb2`) diverge in most fits where the response levels
off above zero. After the refit, the median divergent transitions of the five
ECx equations among them are about 1,000–1,800 of 8,000 under the default
prior set and 900–1,250 under the regularising set, with `ecxll5` the highest
under both. For `nec4param` the medians are 71 and 52.

In the seven designs whose response levels off at 0.70 of the control, the
0.125% rule removes a median of 0.97–1.00 of the weight after the refit under
the default prior set (five designs) and 0.91–1.00 under the regularising set
(two designs). The designs vary the replication, the spacing, the prior set and
the family (Gaussian, Gamma and binomial).

| | Default, no divergence screen | Default, 0.125% rule | Regularising, no divergence screen | Regularising, 0.125% rule |
|---|---|---|---|---|
| Range EC50 error | −6% to +5% | +1% to +119% | −9% to +1% | +7% to +119% |
| Range EC50 coverage | at least 96% | 62–100% | at least 98% | 87–100% |
| EC10 error | −9% to +2% | −44% to +28% | −10% to +4% | −43% to +34% |
| N(S)EC error | −10% to −2% | −57% to +35% | −8% to +2% | −30% to +107% |

At R15's design the 0.125% rule overestimates the EC10, N(S)EC and range EC50
under both prior sets, the range EC50 by 104–119%. At the four geometric
designs levelling off, however, it underestimates the EC10 by 6–44% and the
N(S)EC by 30–57%, and overestimates the range EC50 by 1–50%.

Source: sections 1 and 2 of `analysis/ruling_evidence.R`, which read the `avg`
and `eq` tables of `data/recfit/recfit_tables.rds`, the stored model averages
of Parts 2–4 and the log-axis refit with `ecxll5` refitted at the production
commit. The designs are described in `analysis/part3.html` and
`analysis/part4.html`.

In the three Gaussian designs where the response declines to zero, the 0.125%
rule gives range EC50 errors of −1% to +4%. For the threshold curve after the
refit, it underestimates the EC10 by 11–17% and the N(S)EC by 21–25% under the
default prior set, and by 22% and 27% under the regularising set (R15's
design). Without the screen these errors are −6% to −1% and −11% to −4% under
the default set, and 0% and −2% under the regularising set.

### The harm follows the weight removed

The weight removed decides whether screening changes the estimates. The table
covers all 11 rules in all designs except the binomial one-observation design
(see the section on that design below), refit route.

| Weight removed | Change in the estimates, default prior set | Change in the estimates, regularising prior set |
|---|---|---|
| 0.5 or less | median change 0.1–0.2%; none above 25% | median change 0.1–0.2%; 1% above 25% |
| 0.5–0.75 | median change 1.1–2.6% | median change 1.2–2.0% |
| 0.75–0.9 | EC10 worse by more than 10% in 8% of datasets | EC10 worse by more than 10% in 23% of datasets |
| above 0.9 | range EC50 worse by more than 10% in 64% of datasets | range EC50 worse by more than 10% in 68% of datasets |

Under both prior sets the estimates changed little where up to 0.75 of the
weight was removed, and changed substantially above 0.9. Between 0.75 and 0.9
the EC10 was worse by more than 10% in 23% of datasets under the regularising
set, against 8% under the default set. The weight test of the ruling of
2026-11-23 came from this table. Source: section 3 of
`analysis/ruling_evidence.R`.

### Divergent equations remain close to calibrated

Simulation-based calibration (SBC) fitted seven equations to 500 datasets
each, each drawn from the prior used in fitting, at three Gaussian designs:
R15's design under the regularising prior set (Part 4), and `geo_r3_p70_log`
and `geo_r3_full_log` under the default set (the log-axis refit), with the
`ecxll5` cells refitted at the production commit. Within each group of
fits sorted by divergent share, the 95% intervals should contain the truth 94%
of the time (99 posterior draws per fit). The groups also include the fits of
Part 5 (see the next two sections), which add the binomial cells under the
default set and further fits of R15's design under the regularising set.

| Divergent share | EC10 and range EC50, default | EC10 and range EC50, regularising | `beta`, default | `beta`, regularising |
|---|---|---|---|---|
| up to 1% | 93.0–94.6% | 93.2–95.8% | 94–95% | 93–94% |
| 1–5% | 92.8–93.7% | 94.0–94.3% | 92% | 93% |
| above 5% | 90.5–94.2% | 93.3–95.5% | 64–90% | 68–89% |

Up to 5% divergent, the EC10 and range EC50 are close to calibrated under both
prior sets, and the intervals for `beta` are slightly narrow at 1–5%. Above 5%,
the truth was above the `beta` interval in 7.0–33.4% of fits and below it in
at most 3.5%, against 3% expected on each side, so these intervals miss the
steepest curves. The coverage of the EC estimates above 5% is given in finer
groups in the section on the limit below.

Source: section 8 of `analysis/ruling_evidence.R` (the table behind Figure 1
for the EC10 and range EC50, and the table of `beta` by divergent share), which
reads the `sbc_*` tables of `data/part4/part4_tables.rds`,
`data/part5/part5_tables.rds` and `data/logaxis/logaxis_tables.rds`, and the
refitted `ecxll5` cells of `data/recfit/recfit_tables.rds`. Part 4's SBC is
described in `analysis/part4.html`.

### The NSEC of divergent equations is calibrated

Part 5 applied SBC to the NSEC of five equations (`ecx4param`, `ecxexp`,
`ecxll4`, `ecxwb1` and `nec4param`) at R15's design under the regularising
prior set, with 200 datasets per equation. Under the default set these five
equations were taken from the log-axis cells at `geo_r3_p70_log` and
`geo_r3_full_log`, with 500 datasets per equation and design. Pooled over the
five equations, the 95% intervals contained the truth in 94–95% of fits in
every group of divergent share under the default set and in 92–96% under the
regularising set, for first fits and refits. Over these groups the smallest
chi-square p-value for uniform ranks was 0.024 under the default set and 0.35
under the regularising set.

Above 5% divergent, the NSEC of `ecx4param`, `ecxll4` and `ecxwb1` together had
coverage of 93% for first fits and 94% after the refit under the default set,
and 94% for both under the regularising set. Where every posterior NSEC draw
was within the tested range, coverage above 5% under the default set was 92%
and 93%, with the truth above the interval in 5.4% and 4.4% of fits (against
3% expected) and ranks departing from uniform (chi-square p = 0.001 for both).
Under the regularising set it was 95% and 94%. The miscalibration of `beta`
therefore does not extend to the NSEC, although under the default set its
intervals above 5% are slightly narrow, as are those of the EC10. Taken over
all groups of divergent share, coverage was 94–95% at each of the three
Gaussian designs for both routes, with one chi-square p-value below 0.05
(0.045, first fits at `geo_r3_p70_log`).

Source: section 7 of `analysis/ruling_evidence.R`.

### The binomial design with single observations

At the binomial design with one observation of 15 trials at each of six levels
(`binfull_r1_full_log`, default prior set), keeping the divergent equations
overestimated the model-averaged EC10 by 16–19%, the range EC50 by 9–13% and
the N(S)EC by 19%. The 0.125% rule removed a median of 0.88 and 0.63 of the
weight for the threshold and smooth curves. Under it the EC10 errors were −1%
and 10%, the range EC50 errors 5% and 1%, and the N(S)EC error 1%. The
ruling keeps those of these fits that are no more than 20% divergent. Records
R11, R13 and R29 share this design, with 0.17–0.57 of their weight failing
0.125%.

Part 5 applied SBC to five equations at this design (`ecxll3`, `ecxll4`,
`ecxsigm`, `nec3param` and `nec4param`) on the `log1p` scale, with which R11,
R13 and R29 were fitted, with 300 datasets per equation at 15 and 60 trials.
- At 15 trials the coverage of the EC10, NEC, NSEC and range EC50 was 89–96%
  over the groups of divergent share and both routes, and close to nominal up
  to 5% divergent. Above 5%, the EC10 intervals were slightly narrow (91% for
  first fits and 92% after the refit), mainly because of `ecxll3`, whose EC10,
  NSEC and range EC50 had coverage of 82–89%. The truth fell outside these
  intervals on both sides, above them in 7–13% of fits and below them in 3–5%,
  against 3% expected on each side.
- Over the prior's curves at 15 trials, the first fits were more than 5%
  divergent in 75% of datasets for `ecxll4`, 52% for `ecxsigm`, 27% for
  `ecxll3`, 25% for `nec3param` and none for `nec4param`.
- With 60 trials, coverage of the EC estimates above 5% divergent was 91–94%,
  and `beta` remained miscalibrated (80–84%), as in the Gaussian designs.

Of the 38 chi-square tests of the four EC estimates at 15 trials, 4 gave p <
0.05, against 5% of tests expected by chance. The overestimate at the threshold
and smooth curves therefore appears to come from one observation per level
under these priors, not from the sampler, and the evidence supports keeping
divergent fits at this design. The EC10 there is imprecise, and for a curve
that declines within one gap between levels it may be biased whichever
equations are kept.

Source: `analysis/part5.html`, the `sbc_*` tables of
`data/part5/part5_tables.rds`, and sections 1 and 7 of
`analysis/ruling_evidence.R`.

### The limit on the divergent share

The SBC fits of Parts 4 and 5 and the log-axis refit were grouped more finely
above 5% divergent, with both routes pooled, for each prior set. Each fit was
counted once where Part 5 refitted Part 4's datasets. Under the regularising
set these fits are at R15's design; under the default set they are at
`geo_r3_p70_log`, `geo_r3_full_log` and the binomial design.

| Divergent share | Draws of 8,000 | EC10, range EC50, NEC, NSEC: default | EC10, range EC50, NEC, NSEC: regularising | `beta`: default | `beta`: regularising |
|---|---|---|---|---|---|
| none | 0 | 94% | 92–96% | 94% | 93% |
| up to 5% | up to 400 | 92–95% | 93–96% | 92–95% | 93–94% |
| 5–10% | 400–800 | 93–94% | 92–94% | 90% | 89% |
| 10–20% | 800–1,600 | 92–93% | 93–95% | 86% | 83% |
| 20–40% | 1,600–3,200 | 90–93% | 93–100% | 70% | 72% |
| above 40% | above 3,200 | 90–93% | 95–100% | 64% | 68% |

Under the default prior set the coverage of the EC estimates is 92–95% up to
20% divergent and 90–93% above it, where the truth falls outside the intervals
on both sides (up to 4.7% below and 5.7% above at 20–40%, against 3% expected
on each side). Under the regularising set the coverage of the EC estimates
showed no clear fall above 20%, from fewer fits. Under both sets the coverage of
the steepness parameter falls below nominal from 5% onwards, because the
steepest curves are missed.

Figure 1 gives the coverage of each EC estimate separately. Under the default
prior set, up to 20% divergent, all four lie between 92.4% and 94.6%. The range
EC50, however, is 1–1.5 percentage points below 94% in three of the six groups
up to 20%, two of them below 5% (93.0% at 0.125–1%, 92.8% at 1–5% and 92.5% at
10–20%), and its binomial intervals there exclude 94%, as does that of the NSEC
at 1–5% (93.2%). The intervals of the range EC50 are therefore slightly narrow
at small divergent shares as well as at 10–20%, and up to 20% it is calibrated
only to within 1.5 percentage points. At 20–40% the EC10, range EC50 and NEC
fall to 90.0–92.7% and their intervals exclude 94%, whereas the NSEC is at
93.2%. That
bin includes 2,816 fits. Above 40% the coverage is 90.5–93.3%, from 715 fits.
Under the regularising set, all four lie between 92.1% and 95.8% up to 20%, and
in no bin does an interval have its upper bound below 94%. At 20–40% the
coverage under this set is 93.3–100%, from 741 fits (9 for the NEC), and only
22 fits are above 40%. For a posterior close to normal, a coverage of 92% where
94% is expected corresponds to intervals about 7% too narrow.

![](figures/coverage_by_share.png)

**Figure 1.** Coverage of the 95% interval for the EC10, range EC50, NEC and
NSEC, by the divergent share of retained draws, under the default prior set
(upper panel) and the regularising prior set (lower panel). Simulation-based
calibration of Parts 4 and 5 and the log-axis refit, with the `ecxll5` cells
refitted at the production commit: under the default set `geo_r3_p70_log` and
`geo_r3_full_log` (seven equations each) and the binomial design on the
`log1p` scale at 15 and 60 trials (five equations), and under the regularising
set R15's design (seven equations). Both routes and all designs of each prior
set are pooled, and each fit is counted once. With 99 posterior draws, 94%
coverage is expected (dashed line). Vertical bars are 95% Clopper–Pearson
intervals on the coverage, and the label under each bin gives its number of
fits. The shaded bins are those whose equations the 20% limit drops.

A fit's own divergent share comes from the sampling run that produced its
ranked draws, so the ranks of a calibrated fit grouped by it need not be
uniform. We therefore also grouped the ranks of the first fits by the divergent
share of a second fit of each dataset, made at the default sampler settings
with another seed (section 3 of `notes/plan/manuscript-claude.md`). Given the
data, the second fit is independent of the first fit's draws, so the ranks of
a calibrated fit remain uniform when grouped by its share. Only the first fits
have second fits, so each group has about half the fits of Figure 1.

Pooled over the four EC estimates under the default prior set, coverage by the
second fit's share was 93.8% up to 5%, 93.4% at 5–20%, 92.4% at 20–40% and
91.3% above 40%, against 93.7%, 93.6%, 92.7% and 91.1% by the first fit's own
share. Grouped by the second fit's share, the range EC50 was the only EC
estimate whose interval excluded 94% up to 40% divergent, at 1–5% (92.7%,
91.6–93.6%) and at 20–40% (91.5%, 89.9–93.0%, from 1,301 fits), and above 40%
the intervals of the EC10, range EC50 and NSEC excluded 94% (90.8–91.8%, from
728 fits). Under the regularising set the pooled coverage by the second fit's
share was 94.1%, 93.7%, 93.7% and 100% in these four groups (434 fits at
20–40% and 16 above 40%), and no interval had its upper bound below 94%. The
coverage of `beta` fell with the second fit's share as it did with the own
share (74.3% against 74.6% at 20–40% under the default set), so its
miscalibration is not produced by grouping fits on their own divergences.

Under the default prior set, then, the coverage of the EC estimates declines
gradually as the divergent share increases, and grouping by an independent
second fit's share gives the same pattern. Above 20% it is lower than at
smaller shares, by about one percentage point at 20–40% and two above 40%,
whereas up to 20% it is close to that of fits without divergent transitions,
apart from the slightly narrow intervals of the range EC50. The data do not
mark 20% as a threshold: 20% is the share above which coverage is first lower
than at smaller shares, and the decline continues beyond it.

In the simulated pipelines of Parts 2–4 and the log-axis refit, the model
average under the ruling (rule p20000) was compared with the average under Rhat
and effective sample size alone, after the refit. Under the default prior set
the ruling removed a median of 0.00–0.31 of the weight, except for the
threshold curve at the binomial designs (0.65 at `binfull_r1_full_log` and
0.49 at `geo_r3_p70_bin_log`) and for both curves at the design of the Gamma
records (`gamlog_r3_p70`, 0.82). Under the regularising set it removed
0.00–0.16, except for the threshold curve at `geo_r2_p70_log` (0.75). The
median errors of the EC10, N(S)EC and range EC50 were within 3 percentage
points of those without a divergence screen in every design except two, both
under the default set. At `binfull_r1_full_log` the ruling gave smaller
overestimates: EC10 12% and 17% against 16% and 19%, range EC50 9% and 5%
against 13% and 9%, and N(S)EC 15% against 19%. At `gamlog_r3_p70` the N(S)EC
error of the threshold curve was −14% under the ruling and −4% without a
divergence screen, against −54% under the 0.125% rule, and the EC10 errors
were −4% and −2% against 0% and 2%.

Without the refit, the ruling removed more weight (a median of 0.45–0.96 under
the default prior set and 0.25–0.82 under the regularising set). Under the
regularising set the estimates still stayed within 3 percentage points of
those without a divergence screen. Under the default set they did so with
three exceptions. At `gamlog_r3_p70` the N(S)EC error of the threshold curve
was −44% under the ruling and −3% without a screen, the EC10 errors were −8%
and −10% against 0% and 3%, and the range EC50 errors were 10% and 8% against
5% and 2%. At `binfull_r1_full_log` the ruling again gave smaller
overestimates (EC10 11% and 15% against 16% and 19%, range EC50 9% and 5%
against 13% and 9%, and N(S)EC 14% against 18%). At `geo_r3_p70_bin_log` the
range EC50 error of the smooth curve was 4% under the ruling and 0% without a
screen. The refit therefore matters most where the equations above 20% are
given most of the weight.

The weight test of the ruling of 2026-11-23, applied together with the limit,
changed the result after the refit in 97 of the 800 simulated datasets under
the default prior set and 21 of the 400 under the regularising set. In those
datasets under the default set, the limit alone gave median absolute errors of
12% for the EC10, 5% for the range EC50 and 27% for the N(S)EC, against 12%,
5% and 41% with the weight test. Under the regularising set they were 25%, 5%
and 19% for the limit alone, against 25%, 4% and 50% with the weight test.

The 51 records are taken as the reanalysis fitted them (Part 1), 38 under the
default prior set and 13 under the regularising set. After refitting, the
ruling keeps equations failing only on divergent transitions in 27 and 11 of
them. The weight test of 2026-11-23 would have dropped those equations in 21
and 6 of these records, with a combined weight of 0.01–0.45 (median 0.10)
under the default set and 0.08–0.31 (median 0.20) under the regularising set.
Eleven and five records have equations above 20%, which the ruling drops. The
weight test kept them in five records under the default set and two under the
regularising set:

| Record | Prior set | Divergence-only weight | Weight above 20% | Highest share without the limit |
|---|---|---|---|---|
| R25 | default | 0.89 | 0.03 | 33% |
| R29 | default | 0.56 | 0.11 | 44% (`ecxll5`) |
| R41 | default | 0.68 | 0.32 | 65% (`ecxll5`) |
| R42 | default | 0.86 | 0.08 | 22% |
| R46 | default | 0.54 | 0.54 | 41% (`ecxll5`) |
| R31 | regularising | 0.55 | 0.26 | 23% |
| R47 | regularising | 0.65 | 0.35 | 30% |

In R46 all the weight on equations failing only on divergent transitions is on
equations above 20%. In the simulations under the default prior set, removing
0.5–0.75 of the weight changed the estimates by a median of 1.1–2.6%.

Source: sections 3, 8, 9 and 10 of `analysis/ruling_evidence.R`, which read the
`sbc_*` tables of Parts 4 and 5 and the log-axis refit, the refitted `ecxll5`
cells and stored model averages of `data/recfit/recfit_tables.rds`, the second
runs of `data/sbc2/sbc2_tables.rds`, the `eq` tables of `data/part1/`, and the
prior set of each record in `data/part3/designs.rds`. The pooled coverages by
the second fit's share are the means of the groups of section 10, weighted by
their numbers of fits.

### The model weights are robust to divergent transitions

We compared the weight of each equation from its first fit with its weight
after the refit, in the same dataset, over 11,200 pairs under the default prior
set and 6,000 under the regularising set, from the designs of Parts 2–4 and the
log-axis refit. The two weights correlate at 0.984 and 0.975. The median
absolute difference is 0.0014 and 0.0008, and 90% of differences are below
0.022 and 0.029, about the variation of pseudo-BMA-BB weights between repeated
calculations.

The top-weighted equation was the same in only 65% and 70% of datasets. Weight
is shared among equations of similar shape, so the top equation should not be
read as the model.

Source: section 6 of `analysis/ruling_evidence.R`.

### Alternative rules rejected

- The 0.125% rule removes 0.97–1.00 of the weight where the response levels
  off under the default prior set and 0.91–1.00 under the regularising set,
  with the bias above.
- A limit of 5% after the refit gave results within a few percentage points of
  keeping every equation in all simulated designs except
  `binfull_r1_full_log`, where it gave smaller overestimates (EC10 4% and 15%
  against 16% and 19%, range EC50 7% and 5% against 13% and 9%). However, where
  the response levels off it still removes 0.54–0.83 of the weight under the
  default set and 0.51–0.79 under the regularising set. It succeeds only
  because `nec4param` stays below 5% after the refit: it was above 5% in at
  most 1% of datasets in any design.
- The ruling of 2026-11-23 dropped the equations failing only on divergent
  transitions when their weights summed to 0.5 or less, and kept them
  otherwise, with up to 65% of their draws divergent in the records, a range
  where the SBC under the default prior set shows the intervals of the EC
  estimates narrowing. With the 20% limit added, its weight test changed 97 of
  800 simulated results under the default set and 21 of 400 under the
  regularising set. In those, its errors were no smaller under the default set.
  Under the regularising set its EC10 error did not differ, its range EC50
  error was one percentage point smaller and its N(S)EC error more than twice
  as large, as given in the section on the limit. It also drops equations the
  SBC shows to be calibrated whenever their weight is small, and it depends
  on the weighting method: pseudo-BMA weights each equation separately, so a
  curve shape that several equations can draw receives more weight than it
  would under stacking (Yao et al. 2018).
- A limit of 40% would drop only `ecxll5`, in R29, R41 and R46, which were
  fitted under the default prior set. These shares come from the Part 1 fits,
  made before the correction of `ecxll5`. In the simulations under the default
  set the corrected `ecxll5` diverges about half as much after the refit (a
  median of 1,808 of 8,000 draws, against 3,540 in the output of
  `--provisional`), so the record refits may change which records this limit
  affects. The case against it rests on a fall in the coverage of the EC
  estimates of about one percentage point at 20–40% under the default set; of
  their intervals grouped by the second fit's share, only that of the range
  EC50 excludes 94% there.
- Keeping an equation with fewer than 100 divergent transitions only if its
  weight exceeds 0.5 rescues nothing:
  - it rescued an equation in no simulated dataset, and a single equation
    exceeded a weight of 0.5 in at most 6% of the datasets of any design and
    curve, so the rule acts as the 0.125% rule;
  - in the records, 8 of the 38 under the default set and 2 of the 13 under
    the regularising set have an equation above 0.5, and in 8 and 1 of them,
    respectively, no more than half the weight fails the 0.125% rule.

Source: sections 1, 2, 4, 5, 8, 9 and 10 of `analysis/ruling_evidence.R`, and
the record designs in `data/part3/designs.rds`.

## Open questions

- The evidence for the 20% limit comes from the default prior set. In the SBC
  of the section on the limit, the regularising set was run only at R15's
  design and the default set only at the geometric and binomial designs, so
  the difference between the sets could come from the designs. The prior-set
  variants add SBC at R15's design under the default set and at
  `geo_r3_p70_log` under the regularising set (section 10 of
  `notes/plan/manuscript-claude.md`). Grouped by the second fit's share, the
  EC10, range EC50 and NSEC at R15's design under the default set have
  coverage of 90.3–91.2% at 20–40% divergent (466 fits), with intervals
  excluding 94%, and 85.4–88.8% above 40% (89 fits), whereas under the
  regularising set at that design they show no fall. At R15's design,
  therefore, the difference comes from the prior set and not from the design.
  At `geo_r3_p70_log` under the regularising set, the EC10 and range EC50 have
  coverage of 92.2% and 92.5% at 20–40% (587 fits), with upper bounds of
  94.2% and 94.5%. Whether the regularising set needs the limit therefore
  remains open, and the limit applies to it on the evidence of the default
  set. Source: `analysis/sbc2_check.R`, first fits by the second fit's share.
- On the `log1p` scale, `ecxll3` gave intervals too narrow for the EC10, NSEC
  and range EC50 when more than 5% divergent. Intervals for records fitted on
  that scale may therefore be slightly too narrow where much of the weight is
  given to `ecxll3`, with the truth above the interval more often than below.
  This alone gives no reason to drop those fits, since no other equation was
  shown to estimate better there.
- The SBC tests single equations, averaged over the priors. At the binomial
  design with single observations, the overestimate of the model-averaged EC10
  at the threshold and smooth curves remains under the ruling and is reduced
  under the 0.125% rule (see the section on that design).
- Some equation sets and families were not covered:
  - the simulations used the `decline` set; the `all` set, with its hormesis
    equations, was not simulated;
  - the negative binomial and beta-binomial families, used by four and five
    records, were not simulated for this note; the `families` analysis of the
    manuscript simulates both (section 6 of
    `notes/plan/manuscript-claude.md`). The Beta and Poisson families, which no
    record uses, were not simulated either.
- The records have not yet been refitted at the production commit under both
  prior sets (section 11 of `notes/plan/manuscript-claude.md`), so their
  numbers in this note are those of the reanalysis's fits (Part 1).

## Location of the evidence

Parts 1–5 are on `main`, merged on 2026-11-23. The log-axis refit of the
geometric designs was collated on 2026-11-26, the `ecxll5` refits on
2026-11-27 and the second SBC runs on 2026-11-30; none of these has an HTML
report.

| Part | Report |
|---|---|
| 1, the 51 records | `analysis/part1.html` |
| 2, the design of R15 | `analysis/part2.html` |
| 3, further designs and cutoffs | `analysis/part3.html` |
| 4, SBC, binomial and log1p Gamma | `analysis/part4.html` |
| 5, NSEC and the binomial SBC | `analysis/part5.html` |
| Log-axis refit | `analysis/logaxis_check.R`, from `data/logaxis/logaxis_tables.rds` |
| `ecxll5` refits | `analysis/recfit_check.R`, from `data/recfit/recfit_tables.rds` |
| Second SBC runs | `analysis/sbc2_check.R`, from `data/sbc2/sbc2_tables.rds` |

The numbers of this version are printed by `Rscript analysis/ruling_evidence.R`
at df1ffd7, which reads the model averages and the `ecxll5` SBC cells from the
refits in `data/recfit` and the second runs from `data/sbc2`. The equations
other than `ecxll5` were fitted at `bayesnec` bd160b83, and a sample check of
the stored model-average datasets found their fits identical at the production
commit (section 11 of `notes/plan/manuscript-claude.md`). With `--provisional`
the script prints the numbers of the provisional version of 2026-11-26 from the
stored bd160b83 tables, `ecxll5` included, without the `ecxll5` SBC cells or
section 10.
The specification of every part is `notes/plan/divergence-sensitivity-claude.md`.
The prompt log, `prompts/divergence-sensitivity.md`, records each request and
decision in order. It is git-ignored and kept in the main checkout only.
