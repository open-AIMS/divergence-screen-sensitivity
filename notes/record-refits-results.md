# Results of the record refits

The 51 records were refitted under both prior sets on 10 December 2026. Two
decisions are needed from RF: whether to run a further refit that would separate
two possible causes of the differences between the refits and the reanalysis's
fits, and whether the 20% limit on the divergent share stands, now that the
corrected `ecxll5` has changed the record evidence given for it in
`notes/divergence-ruling.md`.

## Background

The reanalysis fitted the 51 records (R01 to R51) at `bayesnec` commit
`873277eb`, each under its own prior set (38 under the default set and 13 under
the regularising set). We refitted every record under both prior sets at the
production commit (`d7dc65e8`), which corrects the curve of `ecxll5` (`bayesnec`
#600), so that the records are reported in the same way as the simulations.
Each refit kept the formula, response family and link, equation set, trials and
sampler settings of the reanalysis's fit, and any prior entry the reanalysis had
supplied (the prior on `top` of R38 and R47). Only the prior set and the seed
were changed. The reanalysis's fits, as tabulated in Part 1, were kept as a
check, and under the record's own prior set a refit was expected to differ from
them mainly through `ecxll5`.

## The production run

The pilot of 4 December refitted R05, R38 and R39 under both sets. The other 96
tasks were run as two arrays on the AIMS HPC, with a limit of 3 h for the longest
records (R16 and R21) and 1.5 h for the others. All 96 completed, the longest in
1 h 6 min, with a peak memory of 15.8 GiB. The 102 refits, pilot included, took
35.1 task-hours, within the estimate of 35 to 38 made from the pilot.

All equations of every record were fitted, on the data and response family of
the reanalysis's fit and with the seed set by the code. Under the record's own
prior set, the priors of each equation equal those of the reanalysis's fit.
Under the other set, the entries that differ are only those the set changes
(`b` entries for `top`, `bot`, `ec50`, `nec`, `d` and `f`), and the supplied
priors on `top` were kept. Six equations that failed to fit in the reanalysis
were fitted under both sets (`ecxll5` of R09, R43, R44 and R51, and
`ecxhormebc4` of R31 and R39).

An agent that wrote none of the code reviewed the collated tables against the
raw outputs, the logs and the task files, and found them complete and correctly
collated. It found four faults in the scripts that check and collate the results
(e.g. a check table that omitted the 12 rows of the six equations above), and
these were fixed without changing any collated table.

## Agreement with the reanalysis's fits

Under each record's own prior set, we compared the posterior medians of the NEC
or NSEC (the NEC of a threshold equation and the NSEC of a smooth one), the EC10
and the EC50 of each equation in the refit with those in the reanalysis's fit,
on the default route (the first fit, before any equation failing
`check_sampling()` is refitted). The 724 equations fitted in both were classed
by whether any of the three estimates differed by more than 10%, and by whether
both fits converged (Rhat at most 1.01, effective sample size at least 400 and
no divergent transitions).

The median difference is about 1% for the NEC or NSEC, 0.3% for the EC10 and
0.05% for the EC50. However, 73 equations in 25 records differ by more than 10%
in at least one estimate, mostly in the NEC or NSEC (54 equations) and less
often in the EC10 (30) or the EC50 (4). Thirteen differ by more than 25% in the
NEC or NSEC, nine in the EC10 and three in the EC50.

Of the 271 equations whose two fits both converged, 7 differ by more than 10%,
all in the NSEC and none by more than 1.4% in the EC10, whereas 66 of the other
453 equations differ by more than 10% (Table 1). The differences therefore appear
to be concentrated in poorly sampled fits. The rate also differs among response
families, from 5 of 302 equations in the binomial records to 30 of 110 in the
Gamma records, although the families also differ in how often their fits
converged (from 52% of the equations in the binomial records to 14% in the Gamma
records). `ecxll5` differs no more often than the other equations (7 of 47,
against 66 of 677).

**Table 1.** Equations of the refits under each record's own prior set that
differ from the reanalysis's fit by more than 10% in the NEC or NSEC, EC10 or
EC50, by response family and by whether both fits converged.

| Family | Records | Equations | Differ | Both fits converged | Differ, both converged | Differ, other |
|---|---|---|---|---|---|---|
| binomial | 23 | 302 | 5 | 156 | 1 | 4 of 146 |
| beta-binomial | 5 | 65 | 4 | 21 | 0 | 4 of 44 |
| Gaussian | 11 | 181 | 16 | 69 | 2 | 14 of 112 |
| negative binomial | 4 | 66 | 18 | 10 | 3 | 15 of 56 |
| Gamma | 8 | 110 | 30 | 15 | 1 | 29 of 95 |
| all | 51 | 724 | 73 | 271 | 7 | 66 of 453 |

The unscreened model averages (rule none) on the default route differ by less
than 1.6% in the NEC or NSEC and 0.9% in the EC10 for half of the records. However,
nine records differ by more than 10% in at least one estimate: six of the eight
Gamma records (R03, R27, R32, R38, R43 and R49), two of the four negative
binomial records (R20 and R33) and one of the five beta-binomial records (R07).
None of the 34 binomial and Gaussian records differs by this much. In each of
the nine, a different set of equations passed the Rhat and effective sample size
criteria in the refit than in the reanalysis's fit. The largest difference is in
R38, where one equation passed in the refit and five in the reanalysis's fit,
and the EC10 of the refit is 2.6 times that of the reanalysis's fit.

Two causes may explain these differences, and the present data cannot separate
them. First, each refit used a new seed, and in a posterior that the sampler
explores poorly (e.g. one with two modes) chains started from different points
can sample different regions, which would change the estimates and which
equations pass the convergence criteria. Second, each refit used a different
version of `bayesnec`. In the sample check of the `ecxll5` refits, the other
equations of the simulated datasets refitted in full had identical draws at
`bd160b83` and at the production commit, so any effect of the version arises
between `873277eb` and `bd160b83`. That interval contains 307 commits, among
them a change to how bounded priors are drawn, which may change the initial
values of the chains. Both causes are likely to act mainly on the poorly sampled
fits, which is where most of the differences were found. The seven converged
equations that differ only in the NSEC may reflect a third cause, the
sensitivity of the NSEC to small changes in the posterior near the control,
although this has not been tested.

### Decision on a further refit

The question is whether to refit the 25 records with an equation differing by
more than 10%, under their own prior set, to separate the effect of the seed from
that of the version. We need the answer because the refits (not the reanalysis's
fits) will be reported in the manuscript, and a difference caused by the version
would suggest that the package changed fits other than `ecxll5`. A difference
caused by the seed would instead suggest that poorly sampled fits give different
estimates from run to run, which would be relevant to the question of the study:
how screening fits on their divergent transitions changes the estimates.

Two runs are possible, each of 25 tasks and about 11 task-hours:

- a refit at the production commit with a second new seed, which measures the
  spread between seeds at one version. If the two refits differ from each other
  about as much as the first refit differs from the reanalysis's fit, the version
  is unlikely to have a detectable effect;
- a refit at the production commit with the seed of each stored fit, which would
  separate the version from the seed only if the reanalysis also fixed R's
  random number stream before each fit, because `bnec()` draws the initial
  values from that stream. Whether the stored fits record a seed has not been
  checked, although that can be done by reading the stored fits on the HPC,
  without fitting.

We recommend the refit with a second new seed, because it does not depend on how
the reanalysis set its seeds and it measures the run-to-run spread directly. The
refit at the stored seeds would be worth running only if a read-only check finds
a seed recorded in each stored fit, and even then a difference could be
attributed to the version only if the reanalysis also fixed R's random number
stream.

## The evidence for the divergence limit

We recomputed the record numbers of `notes/divergence-ruling.md` from the refits
for each prior set, with `analysis/ruling_evidence.R`, on the refit route to
which the ruling applies (after each equation failing `check_sampling()` at the
default settings was refitted with `adapt_delta = 0.99`). An equation is counted
where it fails only on divergent transitions (i.e. passes Rhat and effective
sample size but is more than 0.125% divergent).

The 20% limit was set from simulation-based calibration (SBC). Under the default
prior set, the coverage of the EC10, range EC50, NEC and NSEC was 92–95% up to
20% divergent and 90–93% above it. The refits do not change that evidence. The
records were used for a different purpose: to show how many real fits each limit
would affect. In particular, the note argues that a 40% limit "would drop only
`ecxll5`, in R29, R41 and R46", fits made before the correction of `ecxll5`.

With the corrected `ecxll5`, the divergent share of those fits on the refit
route (under the default set) decreased from 0.44 to 0.14 in R29, from 0.65 to
0.39 in R41 and from 0.41 to 0.32 in R46, and that of `ecxll5` in R16 from 0.54
to 0.30. No `ecxll5` fit is above 40% in any record under either prior set. Under
the records' own sets, only one equation is above 40% (`ecx4param` of R41, with a
model weight of 0.06). Under the other prior set, four hormesis equations of R16
(`nechorme`, `nechorme4`, `ecxhormebc4` and `ecxhormebc5`, with a combined weight
of 0.28) and `ecxwb1p3` of R23 (0.11) are above 40%. The note's statement was
also incomplete for the reanalysis's fits, in which `ecxll5` and `ecxhormebc4` of
R16 were above 40% as well.

**Table 2.** Records with an equation failing only on divergent transitions after
the refit, in the reanalysis's fits (Part 1) and in the refits, by prior set.
Own set: the set the reanalysis used for the record; other set: the set it did
not use. Kept: at least one such equation at or below 20%, which the ruling
keeps.

| Fits | Prior set | Records | Kept | Any above 20% | Any above 40% |
|---|---|---|---|---|---|
| Part 1 | default | 38 | 27 | 11 | 4 |
| Refits, own set | default | 38 | 30 | 5 | 1 |
| Refits, other set | default | 13 | 13 | 4 | 1 |
| Part 1 | regularising | 13 | 11 | 5 | 0 |
| Refits, own set | regularising | 13 | 12 | 6 | 0 |
| Refits, other set | regularising | 38 | 22 | 6 | 1 |

Under the records' own sets, the number of records with an equation above 20%
decreased from 11 to 5 under the default set and increased from 5 to 6 under the
regularising set (Table 2). In all, the ruling now keeps an equation failing only
on divergent transitions in 42 of the 51 records, against 38 in the reanalysis's
fits, and drops an equation above 20% in 11 records, against 16.

### Decision on the divergence limit

The question is whether the 20% limit stands on the corrected evidence. A ruling
is needed because the note's case against a 40% limit included the records, and
that part of the case has changed: with the corrected `ecxll5`, a 40% limit would
drop only one equation in the records under their own sets, where it previously
dropped `ecxll5` in four records. The choice between 20% and 40% therefore
appears to affect few records either way, at least for these 51 records.

We recommend that the 20% limit stands, because its basis is the fall in the
coverage of the EC estimates above 20% under the default prior set, which the
refits do not change. If it stands, the record paragraphs of
`notes/divergence-ruling.md` will be rewritten with the refit numbers for both
prior sets, including the correction for R16, and committed together with the
change to `analysis/ruling_evidence.R`.

## Provenance

The task files were split by time limit in commit `560465d`, and the collated
tables, the fixes to the scripts and the record of the run in both plans are in
commit `56eddfd`. The tables are in `data/records/records_tables.rds`, collated
by `analysis/records_collate.R` and checked by `analysis/records_check.R`, whose
output is in `ignore/records/check.log`. The counts by convergence and family
were computed from those tables and `data/part1/`. The change to
`analysis/ruling_evidence.R` that reads the refits is not yet committed, and its
output is in `ignore/records/ruling_evidence_full.log`. The full detail of the
run is in section 11 of `notes/plan/manuscript-claude.md`, the document written
for Claude, which is not needed for these decisions.
