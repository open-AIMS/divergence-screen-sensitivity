# Equivalence of the fast model-average route

## Method

The Part 1 and Part 2 analyses compute each equation's estimate draws once and then mix
them for every divergence rule (`R/average.R`), instead of calling `amend()` and the
estimators once per rule. This check compares the two routes. For each of three records,
the per-equation draws of the primary set were computed with `equation_estimates()`, and two
rules that drop at least one equation and keep at least two were chosen, with different drop
sets and the smallest passing sets first. For each rule, `set.seed(s)` was called before
`amend(x, drop = failed)`, and `ecx()` (EC10 and EC50), `nsec()` and `nec()` were applied to
the amended set. The fast route, `reweighted_index()` with the same seed followed by
`summarise_mixture()`, was compared with those results and with the weights and draw-index
seed stored on the amended set. The unscreened estimate was also compared: the per-equation
`ne` draws mixed at the stored weights and draw index, against `nec()` on the stored set,
which reads the `w_ne_posterior` built when the set was fitted under an earlier `bayesnec`
commit.

The records were chosen for small passing sets, because the reference recomputes every
passing equation: R27 (Gamma family, fitted on `log_conc`), R24 (Gaussian family with a
censored response, fitted on `conc`) and R17 (binomial family, fitted on `log_conc`). The
two `log_conc` records exercise the inverse transformation passed as `xform` (specification,
Reporting scale). The check ran locally under `bayesnec` 3.0.0 (`bd160b83`) with R 4.6.1 on
2026-11-20, by `analysis/part1_equivalence.R`, and its numbers are in
`data/part1/equivalence_Rxx.rds`, with concentrations divided by each record's `conc_scale`.

## Result

The two routes agreed exactly in all six comparisons. The weights differed by 0 (the
specification required 1e-8), the 12 summaries of each average (median and 95% interval of
the N(S)EC, NSEC, EC10 and EC50) were identical as doubles, and the draw-index seed of each
amended set equalled the one the fast route drew. `amend()` therefore draws nothing from
the RNG before `loo::pseudobma_weights()`, and setting the seed before the weights is
sufficient to reproduce it. The unscreened `ne` summaries also agreed exactly with `nec()`
on each stored set, so the `w_ne_posterior` stored under the earlier commit matches what
`bd160b83` computes from the same fits.

| Record | Rule | Equations kept of | Largest weight | EC10 | EC50 | N(S)EC | `amend()` and estimators (s) | Fast route (s) |
|---|---|---|---|---|---|---|---|---|
| R27 | 0.25% | 2 of 13 | 0.995 | 0.911 | 1 (bound) | 0.0262 | 175 | 0.05 |
| R27 | no screen | 3 of 13 | 0.551 | 1 (bound) | 1 (bound) | 0.0400 | 241 | 0.05 |
| R24 | 0.25% | 2 of 15 | 1.000 | 0.0375 | 0.187 | 0.0879 | 116 | 0.03 |
| R24 | no screen | 5 of 15 | 0.658 | 0.0391 | 0.190 | 0.0997 | 457 | 0.02 |
| R17 | zero | 3 of 13 | 1.000 | 0.514 | 0.696 | 0.407 | 143 | 0.03 |
| R17 | no screen | 5 of 13 | 0.534 | 0.526 | 0.705 | 0.418 | 383 | 0.04 |

The medians in the table are divided by the record's highest tested concentration, and a
value of 1 marked as a bound is a median at the top of the prediction range (more than half
the draws censored there). The "no screen" rule drops equations in all three records
because it keeps the Rhat and ESS criteria. Computing the per-equation draws once took 446 s
(R27), 366 s (R24) and 401 s (R17) on two cores of a workstation running other jobs; each
reference took 2 to 8 minutes for two to five kept equations, and grows with the number of
equations kept.

The check covers the reweighted path of `rule_averages()` and the stored-index path for the
N(S)EC. The stored-index path for `ecx()` and `nsec()` was not run against `ecx(x)` on the
full set, which took more than ten minutes locally; it differs from the checked path only in
reading the index through `bayesnec:::pull_draw_index()`, the function `ecx()` itself calls.
A rule keeping a single equation returns that equation's own draws, as `amend()` returns a
`bayesnecfit` there, and was not among the comparisons.
