# HENDOS - to do

What we have said we will do but have not done yet, newest first within each
section. When something is done it comes off this list (the git history keeps
it), and the README that covers it says what was done.

## Files and ensembles (added 14 December 2026)

### Naming conventions
One set of rules for every file name HENDOS and its tools write, written down
in one place (the top-level README) and kept to by all of them: the C code,
the initial-conditions generator, the analysis tools and the benchmark
scripts. Today they nearly agree but not quite:
- members of an ensemble are `<name>_e001`, `_e002`, ... (`hermite`,
  `makeics`, `hendosensemble.py`), but the benchmark calls its members
  `<name>_s<seed>`;
- other suffixes have grown one at a time (`_sys` for the stars before
  `addmultiples.py`, `.systems`, `_ens_<analysis>`, `petar_dt<...>`,
  `nbody6_eta<...>`).

To settle: the order of the parts (run, member, time, kind of file), how
times and parameter values go into names, and which characters are allowed
(no spaces anywhere already; `runid` may use only letters, digits, - _ .).

### Subdirectories for ensembles
Today every member of an ensemble writes into the one data directory, so 20
members of a run with many snapshots make a very long listing. Proposed:
one directory per ensemble, with one subdirectory per member, e.g.
`data/<ensemble>/e001/`, and the collated results in `data/<ensemble>/`.

To settle: whether single runs keep the flat layout; how `makeics`,
`hermite`, `hendosensemble.py` and restarts find the members (they find them
from the file names now); and keeping the old layout readable.

### Ensemble metadata
One file per ensemble that says what it is, so that nothing has to be
inferred from file names. Each member's file headers already say which
ensemble and member it is. Proposed contents (human-readable, like the
namelists):
- the ensemble name, number of members, and the seed of each member (and
  the seed actually used, if the initial conditions had to be retried, as the
  benchmark does now);
- the parameter and initial-conditions namelists the members were made and
  run with, and the code version (git commit);
- the state of each member (not started, running, finished, failed) and its
  end time;
- free-form notes, so that physics switched on or off (stellar evolution,
  tides) and anything added later fits without a format change.

## Initial conditions
- A careful look at the whole generator, to give very fine control over every
  detail (3 December; see `src/ics/ICS_README.md`, "To do").
- Put the user's binary and triple routines (`makebinary.f90`) into the
  generator, and settle the points listed in `ICS_README.md`.

## Benchmarks
- Running over Christmas (from about 19 December, `benchmark/christmas.sh`):
  the rest of `multiples_nbody6`, `multiples_hendos_gg`, the PeTar tree-step
  scan and `multiples_petar`, then the multiples at 2k and 4k stars and to
  10 Myr. When it is back: read `results/christmas/status.txt` and
  `results/summary.txt`, and update `docs/comparisons.md`.
- NBODY6 on the multiples (`multiples_nbody6`, 19 clusters, ETAI 0.01 and
  0.0025): running since 11 December; then compare with `multiples_hendos`.
- Seed 12 of the multiples: its initial conditions failed on 11 December;
  run it with the new retry, for both `multiples_nbody6` and
  `multiples_hendos`.
- PeTar: the tree-step scan (`quick_petar`, tree step auto, auto/4, auto/16)
  and then `multiples_petar`.
- HENDOS's own cluster-relative error on the multiples, 1e-5 to 1e-4 in the
  first 0.125 Myr (about 5e-5 on seed 1): look at where it comes from (the
  278 groups set up at t = 0?).

## Code
- The code audit of 23 December 2026 (`docs/audit_2026-12-23/STATUS.md`):
  compile `makeics` and run its checks 12 and 13 (no gfortran where they were
  fixed); turn grouped systems' orientation with the rotating frame when a
  tide is on; the audit's six untested suspicions were looked at on 28 December
  (`docs/review_2026-12-28.md`): five fixed or reported, one documented.
- How sensitive the results are to `gfew`.
- The cost of setting up regularised groups (`arsetup`).
- A regularised group sees a nearby group as a point mass until the two are
  merged or split (README, "Known limits"). Since 14 December the merge is
  tried from `GGMERGE` = 0.1 `gfew`, which removed the largest error on seed 1
  of the multiples (see `regularisation_log.md`). The full cure, each group's
  stars resolved in the other's force (in the AR integration too), is a much
  bigger change; do it only if the multiples ensembles still show such
  jumps. Check `GGMERGE` on more seeds (`multiples_hendos`).
- With the tree at 16k stars, many groups are made: check why.
- Measure the break-even points of the neighbour scheme (200 stars) and of
  the regularised groups (`NFEWFAC`) on real timings.
- Slow-down (Mikkola & Aarseth 1996) for long-lived, weakly perturbed
  hierarchies that are not frozen.
