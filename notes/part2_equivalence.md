# Equivalence of the Part 2 range EC50

## Method

The Part 2 averaging stage (`R/part2_average.R`) adds `ec50r`, the EC50 under
`type = "range"`, to the four estimates of the shared core. It mixes each equation's
`ec50r` draws at the draw index the rule used, which it rebuilds with `reweighted_index()`
at the rule's seed and checks against the draw seed `rule_averages()` returned. The check
below compares that route with `bayesnec` itself. For each of the two pilot replicates of
arm B (`B_T1` and `B_T2`, replicate 1, primary set), the two rules keeping the fewest
equations while still dropping some were taken. For each, `set.seed()` with the rule's seed
was called before `amend(x, drop = failed)`, and `ecx(type = "range", ecx_val = 50)` and
`ecx(ecx_val = 10)` were applied to the amended set. The check ran locally under `bayesnec`
3.0.0 (`bd160b83`) and `loo` 2.8.0 on 2026-11-20, by `analysis/part2_equivalence.R` on the
averages of the same machine; its numbers are in `data/part2/equivalence.rds`.

## Result

All four comparisons agreed exactly: the median and both interval limits of the range EC50,
and the median EC10, differed by 0, and the draw seed of each amended set equalled the one
the averaging stage used.

| Replicate | Rule | Equations kept of 15 | Range EC50 median | 95% interval | EC10 median | Reference (s) |
|---|---|---|---|---|---|---|
| `B_T1` 1 | zero | 5 | 0.276 | 0.044 to 0.559 | 0.107 | 395 |
| `B_T1` 1 | 0.25% | 7 | 0.272 | 0.042 to 0.567 | 0.106 | 483 |
| `B_T2` 1 | zero | 5 | 0.455 | 0.096 to 0.583 | 0.294 | 362 |
| `B_T2` 1 | 0.125% | 7 | 0.461 | 0.113 to 0.572 | 0.308 | 503 |

Concentrations are on the normalised scale; the true range EC50 is 0.207 (`B_T1`) and 0.214
(`B_T2`). The production averages are computed on the HPC under `loo` 2.10.1. On the pilot,
the per-equation tables of the HPC and local runs were identical. Of the 18 reweighted
averages (two replicates, two routes, up to five rules), 6 differed between the two runs, by
at most 0.009 in any summary on the normalised scale, although every draw seed was the same.
The Bayesian bootstrap weights therefore differ between the two `loo` versions, and the
averages are taken from the HPC only.
