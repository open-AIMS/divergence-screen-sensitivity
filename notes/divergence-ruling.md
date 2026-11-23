# Ruling on equations with divergent transitions

Adopted by RF on 2026-11-23 for the reanalysis, on the evidence of Parts 2–4 of
this compendium. This note states the ruling, defines its terms, and gives the
evidence behind it with the source of each number. Records appear only under
their anonymised IDs.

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
most of the weight. However, the EC10, NEC and range EC50 of a divergent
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
(see Open questions), refit route.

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

- In the binomial design with one observation at each of six levels and 15
  trials, the evidence runs the other way:
  - without a screen, the EC10 is overestimated by 21–24% and the N(S)EC by
    23%; under the 0.125% rule both are within 2%;
  - almost every equation diverges 10–32%, including the true equations, and
    `ecxsigm`, which does not diverge, is close to unbiased;
  - the ruling keeps these fits, because the divergent equations hold 0.82–0.97
    of the weight;
  - records R11, R13 and R29 share this design, with 0.17–0.57 of their weight
    failing 0.125%;
  - an SBC at this design (Part 5, running 2026-11-23 to 24) will show whether
    the bias comes from the sampler or from one observation per level under
    uninformative priors.
- The NSEC has not been tested. The SBC scored the NEC of `nec4param`, but
  not the NSEC of the ECx equations. Part 5 adds it.
- Some equation sets and families were not covered:
  - the simulations used the `decline` set; the `all` set, with its hormesis
    equations, was not simulated;
  - Beta, Poisson and negative binomial families were not simulated.

## Location of the evidence

Parts 1–4 are on `main`, merged on 2026-11-23. Part 5 is on branch `part5`
until it is reported.

| Part | Report |
|---|---|
| 1, the 51 records | `analysis/part1.html` |
| 2, the design of R15 | `analysis/part2.html` |
| 3, further designs and cutoffs | `analysis/part3.html` |
| 4, SBC, binomial and log1p Gamma | `analysis/part4.html` |
| 5, NSEC and the binomial SBC | running, not yet written |

The specification of every part is `notes/plan/divergence-sensitivity-claude.md`.
The prompt log, `prompts/divergence-sensitivity.md`, records each request and
decision in order. It is git-ignored and kept in the main checkout only.
