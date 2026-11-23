# Ruling on equations with divergent transitions

Adopted by RF on 2026-11-23 for the reanalysis, on the evidence of Parts 2–4 of
this compendium. Part 5 then tested the two questions the ruling had left open,
the NSEC and the binomial design with one observation per level, and its results
support the ruling. This note states the ruling, defines its terms, and gives
the evidence behind it with the source of each number. Records appear only
under their anonymised IDs.

## The ruling

After the refit of equations failing `check_sampling()`, two steps are applied
in order.

1. Every equation that fails the Rhat or effective sample size criterion is
   dropped.
2. The remaining equations that fail only on divergent transitions are dropped
   if their model weights sum to 0.5 or less. If they sum to more than 0.5,
   they are kept.

The Rhat and effective sample size criteria are not relaxed. Every comparison
behind this ruling kept them: the alternative to a divergence screen was
always a screen on Rhat and effective sample size alone.

## Terms

- The refit is the one of D126: `adapt_delta = 0.99`, `max_treedepth = 12` and
  more iterations, applied once to each equation failing `check_sampling()` at
  the default sampler settings.
- An equation fails on divergent transitions where its divergent share exceeds
  the limit of `check_sampling()`, 0.125% of retained draws (bayesnec#597).
- The model weights are the pseudo-BMA weights of the complete set of fitted
  equations after the refit, computed before any equation is dropped. The sum is
  taken over the equations that fail only on divergent transitions.

## Reason

Dropping divergent equations biases the estimates when those equations hold
most of the weight. However, the EC10, NEC, NSEC and range EC50 of a divergent
equation remain close to calibrated. When the divergent equations hold at most
half the weight, dropping them changes the estimates by less than 1%, so the
screen is applied only where it does no harm.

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

The threshold of 0.5 in the ruling comes from this table. Source: section 3 of
`analysis/ruling_evidence.R`.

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
equations. The ruling keeps these fits, because 0.82–0.97 of the weight is on
the divergent equations. Records R11, R13 and R29 share this design, with
0.17–0.57 of their weight failing 0.125%.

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
keeping divergent fits at this design when their weights sum to more than 0.5.
The EC10 there is imprecise, and for a curve that declines within one gap
between levels it may be biased whichever equations are kept.

Source: `analysis/part5.html`, the `sbc_*` tables of
`data/part5/part5_tables.rds`, and section 7 of `analysis/ruling_evidence.R`.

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
- Keeping an equation with fewer than 100 divergent transitions only if its
  weight exceeds 0.5 rescues nothing:
  - no single equation reached a weight of 0.5 in any simulated design, so the
    rule acts as the 0.125% rule;
  - in the 51 records, 10 have an equation above 0.5, and in 9 of them no more
    than half the weight fails the 0.125% rule.

Source: sections 4 and 5 of `analysis/ruling_evidence.R`, and the record designs
in `data/part3/designs.rds`.

## Open questions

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
