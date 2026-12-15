# divergence-screen-sensitivity

Project-specific context, additional to `C:/Rworking/CLAUDE.md`, whose
conventions apply here.

## Repo type

Research compendium: package-like structure, Quarto reports in `analysis/`, no
GitHub Actions and no `R CMD check`. Private repository
(`open-AIMS/divergence-screen-sensitivity`). `DESCRIPTION` lists the packages
in scope. There is no `air.toml`.

The question is how the divergence screen of `bayesnec::check_sampling()` and
`screen_models()` (open-AIMS/bayesnec#597) changes NEC, EC10 and EC50, for a
single equation and for a model average. The plan is
`notes/plan/divergence-sensitivity-human.md`, and the specification is
`notes/plan/divergence-sensitivity-claude.md`. Read both before changing code.

## Anonymisation

Part 1 reads model fits made for a reanalysis whose repository is not public.
Those records appear here only under anonymised IDs `R01` to `R51`.

- The key linking an ID to its source record, file paths and SHA-256 hashes is
  `private/record_key.csv`. It is git-ignored. Copies are kept on the HPC
  under `/export/scratch/<user>/divsens/private/` and in the author's AIMS
  OneDrive under `divergence-screen-sensitivity-private/`. Update all three
  together. Never commit it, and never
  write a source record name, study code or source file name to a tracked
  file, a commit message, an issue or a pull request.
- Concentrations in tracked files are divided by the record's highest tested
  concentration. The scale factor is in the key only.
- Fits are read in place from the source repository or the HPC copy, through
  the key. They are never copied into this repository.

## bayesnec version

Production runs use commit `d7dc65e8` (the local `release-3.0.0` branch,
version 3.0.0, with the `ecxll5` fix of `bayesnec` #600), recorded as
`Config/bayesnec_sha` in `DESCRIPTION`. Parts 2–5 and the log-axis refit were
fitted at `bd160b83` (`Config/bayesnec_stored_sha`); their `ecxll5` results are
replaced by the refits of section 11 of `notes/plan/manuscript-claude.md`, and
the collation guards accept each commit only where that section allows it.
Both commits are on GitHub in branches of `open-AIMS/bayesnec`, although not on
`main`. HPC tasks install from a `git archive` of the local `bayesnec` checkout. The divergence rules are applied by this compendium to stored
diagnostics, so the result does not depend on the screen inside `bayesnec`.

## HPC

Fitting runs on the AIMS HPC, in the image used by the Hg_DGVs reanalysis.
Settings are in `hpc/local.conf` (git-ignored; copy `hpc/local.conf.example`).
Use short time limits so that tasks can start between long jobs, and keep
outputs under `/export/scratch/<user>/divsens/`.
