# Ruling on equations with divergent transitions

Adopted by RF on 2026-11-24 for the reanalysis. It replaces the ruling of
2026-11-23, which dropped the equations failing only on divergent transitions
when their model weights summed to 0.5 or less, and to which RF had added an
upper limit of 20% divergent earlier on 2026-11-24. With that limit in place,
the weight test changed few simulated results and made the decision depend on
how the weights are computed, so RF kept the limit alone. This note states the
ruling, defines its terms, and gives the evidence behind it with the source of
each number. Records appear only under their anonymised IDs.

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

- The refit is the one of D126: `adapt_delta = 0.99`, `max_treedepth = 12` and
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
and range EC50 of a divergent equation remain as well calibrated as those of a
fit without divergent transitions up to 20% divergent. Above 20% their 95%
intervals become too narrow, so the equations are dropped there. A limit on each
equation's divergent share does not depend on the model weights, and so not on
the weighting method or on how many equations of similar shape the set
contains.

## Evidence

All numbers are from simulated data with known true curves:
- 50 datasets per design and true curve (100 at the design of R15);
- two true curves, one with a threshold (`nec4param`) and one smooth (`ecxll4`);
- the 15-equation `decline` set, and the reanalysis's priors and refit
  settings.

Errors are medians of the estimate's ratio to the truth, given as a
percentage. Coverage is the share of 95% intervals containing the truth.

### Screening removes the equations that fit a curve levelling off

The equations with a lower asymptote (`nec4param`, `ecx4param`, `ecxll4`,
`ecxll5`, `ecxwb1`, `ecxwb2`) diverge in most fits where the response levels
off above zero. After the refit, the median divergent transitions of the five
ECx equations among them are 900–3,000 of 8,000. For `nec4param` the median is
64.

In the seven designs whose response levels off at 0.70 of the control, the
0.125% rule removes 0.98–1.00 of the weight after the refit. The designs vary
the replication, the spacing, the priors and the family (Gaussian, Gamma,
binomial, and Gamma on log1p).

| | No divergence screen | 0.125% rule |
|---|---|---|
| Range EC50 error | −7% to +5% | +20% to +119% |
| Range EC50 coverage | at least 98% | 8–100% |

Sources: `analysis/part3.html` and `analysis/part4.html`, and sections 1 and 2
of `analysis/ruling_evidence.R`, which reads the `avg` and `eq` tables of
`data/part3/part3_tables.rds` and `data/part4/part4_tables.rds`.

In the three Gaussian designs where the response declines to zero, the screen
leaves the range EC50 within 2%. For the threshold curve it underestimates the
EC10 by 16–22% and the N(S)EC by 25–27% after the refit. Without the screen
these errors are −3% to 0% and −9% to −2%.

### The harm follows the weight removed

The weight removed decides whether screening changes the estimates. The table
covers all 11 rules in all designs except the binomial one-observation design
(see the section on that design below), refit route.

| Weight removed | Change in the estimates |
|---|---|
| 0.5 or less | median change 0.1–0.3%; none above 25% |
| 0.5–0.75 | median change 1–2.5% |
| 0.75–0.9 | EC10 worse by more than 10% in 15% of datasets |
| above 0.9 | range EC50 worse by more than 10% in 81% of datasets |

The weight test of the ruling of 2026-11-23 came from this table. Source:
section 3 of `analysis/ruling_evidence.R`.

### Divergent equations remain close to calibrated

Simulation-based calibration (SBC) covered seven equations and three Gaussian
designs, with 500 datasets each, each drawn from the prior used in fitting.
Within each group of fits sorted by divergent share, the 95% intervals should
contain the truth 94% of the time (99 posterior draws per fit).

| Divergent share | EC10, NEC (`nec4param`), range EC50 | Steepness (`beta`) |
|---|---|---|
| up to 1% | calibrated (EC10 coverage 93–95%) | calibrated |
| 1–5% | close (92–95%) | slightly narrow (93%) |
| above 5% | intervals slightly narrow (EC10 91–92%, range EC50 90–91%, both sides) | 70–80% for the ECx equations; the steepest curves are missed |

The NEC of `nec4param` is calibrated in every group, at 94% above 5%. Refitting
did not change any of these results.

Source: `analysis/part4.html`, the `sbc_*` tables of
`data/part4/part4_tables.rds`, and the scoring in `R/part4_score.R`, checked
independently by the coordinating session. The figures in the table above 5%
are for fits whose posterior EC10 draws are all finite. That group is defined by
the sampler's output, so the test remains valid.

### The NSEC of divergent equations is calibrated

Part 5 applied SBC to the NSEC of five equations (`ecx4param`, `ecxexp`,
`ecxll4`, `ecxwb1` and `nec4param`) at the three Gaussian designs of Part 4,
with 200 datasets per equation and design. Pooled over the five equations, the
95% intervals contained the truth in 91–95% of fits in every group of divergent
share, for default fits and refits, and no group departed from uniform ranks
(chi-square p ≥ 0.18). Above 5% divergent, the NSEC of `ecx4param`, `ecxll4`
and `ecxwb1` together had coverage of 93% for default fits and 92% after the
refit. Where every posterior NSEC draw was within the tested range, coverage
above 5% was 92% and 91%, the same slight narrowing that Part 4 found for the
EC10. The miscalibration of `beta` therefore does not extend to the NSEC. At
the design declining to zero (`geo_r3_full`), coverage was 92% for both routes
whatever the divergent share, so the narrowing there comes from the design.

### The binomial design with single observations

In Part 4, at the binomial design with one observation of 15 trials at each of
six levels, keeping the divergent equations overestimated the model-averaged
EC10 by 21–24% and the N(S)EC by 23%. Under the 0.125% rule both were within
2%. Almost every equation diverged there (median 10–32%), including the true
equations. The ruling keeps those of these fits that are no more than 20%
divergent. Records R11, R13 and R29 share this design, with 0.17–0.57 of their
weight failing 0.125%.

Part 5 applied SBC to five equations at this design (`ecxll3`, `ecxll4`,
`ecxsigm`, `nec3param` and `nec4param`), with 300 datasets per equation, at 15
and 60 trials, and on both the concentration and `log1p` scales.
- On the concentration scale, the scale of Part 4's pipeline, the EC10, NEC,
  NSEC and range EC50 had 95% coverage of 91–98% in every group of divergent
  share. Above 5% divergent, coverage was 95% for default fits and 93% after
  the refit for the EC10, 93% and 91% for the NSEC, and 96% and 94% for the
  range EC50. In datasets whose decline is close to a single step, as at Part
  4's truths, coverage was 92–95%.
- The bias found in Part 4 therefore appears to come from one observation per
  level under these priors, not from the sampler. The 0.125% rule reduced it
  because `ecxsigm` did not diverge at Part 4's two truths and was given
  almost all the weight left after the screen. Over the prior's curves,
  `ecxsigm` was more than 5% divergent in 19% of datasets on the concentration
  scale and 52% on the `log1p` scale.
- On the `log1p` scale, with which R11, R13 and R29 were fitted, coverage was
  close to nominal up to 5% divergent. Above 5%, the EC10 intervals were
  slightly narrow (91% for default fits and 92% after the refit), mainly
  because of `ecxll3`, whose EC10, NSEC and range EC50 had coverage of 82–89%.
  The truth fell outside these intervals on both sides, above them in 7–13%
  of fits and below them in 3–5%, against 3% expected on each side.
- With 60 trials, coverage of the EC estimates above 5% divergent was 92–94%,
  and `beta` remained miscalibrated (77–82%), as in Part 4.

Of the 77 chi-square tests of the four EC estimates at 15 trials, 6 gave
p < 0.05, against about 4 expected by chance. The evidence therefore supports
keeping divergent fits at this design.
The EC10 there is imprecise, and for a curve that declines within one gap
between levels it may be biased whichever equations are kept.

Source: `analysis/part5.html`, the `sbc_*` tables of
`data/part5/part5_tables.rds`, and section 7 of `analysis/ruling_evidence.R`.

### The limit on the divergent share

The SBC fits of Parts 4 and 5 were grouped more finely above 5% divergent, with
both routes pooled. Each fit was counted once where Part 5 refitted Part 4's
datasets.

| Divergent share | Draws of 8,000 | EC10, range EC50, NEC, NSEC | Steepness (`beta`) |
|---|---|---|---|
| none | 0 | 94% | 94% |
| up to 5% | up to 400 | 93–95% | 93–94% |
| 5–10% | 400–800 | 94% | 90% |
| 10–20% | 800–1,600 | 93–95% | 85% |
| 20–40% | 1,600–3,200 | 92% | 74% |
| above 40% | above 3,200 | 89–91% | 64% |

Up to 20% divergent, the EC estimates are calibrated as well as in fits without
divergent transitions. Above 20% their intervals become narrower than they
should be, and the truth falls outside them on both sides (up to 4.7% below and
4.5% above at 20–40%, against 3% expected on each side). The coverage of the
steepness parameter falls below nominal from 5% onwards, because the steepest
curves are missed.

Figure 1 gives the coverage of each EC estimate separately. Up to 20% divergent,
all four lie between 92.6% and 94.7%, and only the NSEC at two shares has a
binomial interval that falls just short of 94%. At 20–40% all four fall
together, to 91.6–92.4%, and the intervals for the EC10, EC50 and NSEC exclude
94%. That bin includes 3,816 fits. Above 40% the coverage is 89–91%, from 689
fits. The decline is gradual, with no share at which the coverage collapses.
For a posterior close to normal, a coverage of 92% where 94% is expected
corresponds to intervals about 7% too narrow.

![](figures/coverage_by_share.png)

**Figure 1.** Coverage of the 95% interval for the EC10, range EC50, NEC and
NSEC, by the divergent share of retained draws. Simulation-based calibration of
Parts 4 and 5, both routes and all designs pooled, each fit counted once. With
99 posterior draws, 94% coverage is expected (dashed line). Vertical bars are
95% Clopper–Pearson intervals on the coverage. The shaded bins are those whose
equations the 20% limit drops.

In the simulated pipelines of Parts 2–4, the model average under the ruling
(rule p20000) was compared with the average under Rhat and effective sample
size alone, after the refit. The ruling removed a median of 0.00–0.46 of the
weight in all designs but two: 0.71 and 0.22 for the two curves of the binomial
one-observation design, and 0.81 in the log1p Gamma design. The median errors
of the EC10, N(S)EC and range EC50 were within 3 percentage points of those
without a divergence screen in every design except the log1p Gamma design.
There the N(S)EC error of the threshold curve was −14% under the ruling and −5%
without a divergence screen, against −54% under the 0.125% rule, and the EC10
errors were −4% and −2% against 0% and 2%.

Without the refit, the ruling removed more weight (a median of 0.28–0.95). The
estimates still stayed within 3 percentage points of those without a divergence
screen, with two exceptions. In the log1p Gamma design the N(S)EC error of the
threshold curve was −44% under the ruling and −4% without a screen, and the
EC10 errors were −8% and −10% against 0% and 2%. In the binomial
one-observation design the EC10 error of the smooth curve was 18% under the
ruling and 24% without a screen. The refit therefore matters most where the
equations above 20% are given most of the weight.

The weight test of the ruling of 2026-11-23, applied together with the limit,
changed the result in 72 of the 1,200 simulated datasets after the refit. In
those 72 the limit alone gave median absolute errors of 12% for the EC10, 4%
for the range EC50 and 31% for the N(S)EC, against 14%, 3% and 48% with the
weight test.

In the 51 records after refitting, the ruling keeps equations failing only on
divergent transitions in 38. In 27 of these records the weight test of
2026-11-23 would have dropped them, with a combined weight of 0.01–0.45 (median
0.13). Sixteen records have equations above 20%, which the ruling drops. The
weight test had already dropped them in nine; in the other seven it kept them:

| Record | Divergence-only weight | Weight above 20% | Highest share without the limit |
|---|---|---|---|
| R25 | 0.89 | 0.03 | 33% |
| R29 | 0.56 | 0.11 | 44% (`ecxll5`) |
| R31 | 0.55 | 0.26 | 23% |
| R41 | 0.68 | 0.32 | 65% (`ecxll5`) |
| R42 | 0.86 | 0.08 | 22% |
| R46 | 0.54 | 0.54 | 41% (`ecxll5`) |
| R47 | 0.65 | 0.35 | 30% |

In R46 all the weight on equations failing only on divergent transitions is on
equations above 20%. In the simulations, removing 0.5–0.75 of the weight
changed the estimates by a median of 1–2.5%.

Source: sections 8 and 9 of `analysis/ruling_evidence.R`, which read the
`sbc_*` tables of Parts 4 and 5, the `avg` and `eq` tables of Parts 3 and 4,
and the `eq` tables of `data/part1/`.

### The model weights are robust to divergent transitions

We compared the weight of each equation from its default fit with its weight
after the refit, in the same dataset, over 16,922 pairs from the designs of
Parts 2–4. The two weights correlate at 0.982. The median absolute difference
is 0.0014, and 90% of differences are below 0.025, about the variation of
pseudo-BMA-BB weights between repeated calculations.

The top-weighted equation was the same in only 69% of datasets. Weight is
shared among equations of similar shape, so the top equation should not be read
as the model.

Source: section 6 of `analysis/ruling_evidence.R`.

### Alternative rules rejected

- The 0.125% rule, or any limit up to 1%, removes 0.98–1.00 of the weight
  where the response levels off, with the bias above.
- A limit of 5% after the refit gave results within a few percentage points of keeping
  every equation in all simulated designs. However, it still removes 0.53–0.82
  of the weight. It succeeds only because `nec4param` stays below 5% after the
  refit, which it did in 98–100% of datasets.
- The ruling of 2026-11-23 dropped the equations failing only on divergent
  transitions when their weights summed to 0.5 or less, and kept them
  otherwise, with up to 65% of their draws divergent in the records, a range
  where the SBC shows the intervals of the EC estimates narrowing. With the 20%
  limit added, its weight test changed 72 of 1,200 simulated results, and in
  those its errors were no smaller, except by one percentage point for the
  range EC50 (see the section on the limit). It also drops equations
  the SBC shows to be calibrated whenever their weight is small, and it depends
  on the weighting method: pseudo-BMA weights each equation separately, so a
  curve shape that several equations can draw receives more weight than it
  would under stacking (Yao et al. 2018).
- A limit of 40% would drop only `ecxll5`, in R29, R41 and R46. It leaves
  equations at 20–40% divergent, where the intervals already narrow.
- Keeping an equation with fewer than 100 divergent transitions only if its
  weight exceeds 0.5 rescues nothing:
  - no single equation reached a weight of 0.5 in any simulated design, so the
    rule acts as the 0.125% rule;
  - in the 51 records, 10 have an equation above 0.5, and in 9 of them no more
    than half the weight fails the 0.125% rule.

Source: sections 4, 5 and 8 of `analysis/ruling_evidence.R`, and the record
designs in `data/part3/designs.rds`.

## Open questions

- The geometric designs of the simulations were fitted against concentration,
  whereas the reanalysis fits such designs against log concentration. They are
  being refitted on the log axis (`data/logaxis/`, from 2026-11-24), and the
  numbers above from those designs will be updated.

- On the `log1p` scale, `ecxll3` gave intervals too narrow for the EC10, NSEC
  and range EC50 when more than 5% divergent. Intervals for records fitted on
  that scale may therefore be slightly too narrow where much of the weight is
  given to `ecxll3`, with the truth above the interval more often than below.
  This alone gives no reason to drop those fits, since no other equation was
  shown to estimate better there.
- The SBC tests single equations, averaged over the priors. At the binomial
  design with single observations, the bias of the model-averaged EC10 at a
  given curve (Part 4) remains, whichever equations are kept.
- Some equation sets and families were not covered:
  - the simulations used the `decline` set; the `all` set, with its hormesis
    equations, was not simulated;
  - Beta, Poisson and negative binomial families were not simulated.

## Location of the evidence

Parts 1–5 are on `main`, merged on 2026-11-23.

| Part | Report |
|---|---|
| 1, the 51 records | `analysis/part1.html` |
| 2, the design of R15 | `analysis/part2.html` |
| 3, further designs and cutoffs | `analysis/part3.html` |
| 4, SBC, binomial and log1p Gamma | `analysis/part4.html` |
| 5, NSEC and the binomial SBC | `analysis/part5.html` |

The specification of every part is `notes/plan/divergence-sensitivity-claude.md`.
The prompt log, `prompts/divergence-sensitivity.md`, records each request and
decision in order. It is git-ignored and kept in the main checkout only.
