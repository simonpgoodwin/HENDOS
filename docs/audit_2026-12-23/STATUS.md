# The code audit of 23 December 2026: what was done

An independent review, by a chat that knew nothing of how HENDOS was written,
of the code as of c0301fb. Its report is `FINDINGS.md`, its suggested fixes
`FIXES.md`, and `check_findings.py` tests each finding:

```
cd HENDOS/run && make && cd ../..
python3 HENDOS/docs/audit_2026-12-23/check_findings.py HENDOS
```

Fixed on 24 December 2026 (commits 4e86d86 to c80e3e0). Each fix is checked by
`check_findings.py`, and by a test in `tests/run_tests.py` where a test can
catch it.

| No. | Finding | What was done | Check |
|---|---|---|---|
| 1 | Two mergers in one block stopped the run | a group left with one star drifts with its c.o.m. until opened (`arintegrate`) | OK; test `two_mergers_one_block` |
| 2 | A collision missed, depending on `tout` | a regularised pair with pericentre inside `rcoll` is never made a Kepler binary (`bincheck`) | OK; test `collision_any_tout` |
| 3 | Restart with another `tout` gave wrong times | restart files record `tout`, `kmax`, `fewbody`, `closebinaries`; a restart with any different is refused | OK; test `restart_changed_tout` |
| 4 | A full disk destroyed the restart file | the old file is replaced only if the new one was written in full; snapshot and analysis write errors are reported | OK; test `restart_full_disk` |
| 5 | Interrupted ensemble members counted as run | a member counts as run only if its log says it finished; unfinished ones are listed | OK; test `ensemble_unfinished` |
| 6 | Energy jump when a stretch ends at pericentre | `LANDTOL` 1e-6 to 1e-9 (3% dearer on the 1k multiples, no change in their error) | OK; test `pericentre_landing` |
| 7 | Groups do not feel the Galactic tide | with a tide, nothing is grouped if the tide across it is above `gclose`, and a group is opened above `gopen`; the tide's gamma is in every gamma | INFO: grouped and direct now give the same e; test `tide_wide_binary` |
| 8 | Q and dE/E include the binaries' internal energy | new header keys with each bound system as one body (`virial_ratio_systems`, `energy_error_cluster`, ...); old keys unchanged | INFO (the check reads the old keys) |
| 9 | Two different velocity dispersions | new keys `velocity_dispersion_3d_systems_km_s` and `_stars_km_s`; code and Python find systems the same way | INFO; test `systems_agree` |
| 10 | One star of an escaping binary counted bound | bound fraction and mass use systems as one body | OK; test `systems_agree` |
| 11 | Duplicate rows after a restart | rows after the restart time dropped from analysis and merger files; the ensemble tool keeps the last row per time | OK; test `restart_no_duplicates` |
| 12 | Seed 0 and negative seeds repeat members | seeds below 1 refused | **not compiled here (no gfortran)**: run the check |
| 13 | `makeics` exit status 0 after errors; misspelt section ignored | `ERROR STOP` everywhere; unknown sections refused | **not compiled here (no gfortran)**: run the check |
| 14 | The tree counted a star as its own pair's perturber | a leaf holding an excluded body is never accepted whole | OK |
| 15 | Snapshots < 100 yr apart overwrote each other | names get more decimals when needed (4 as before otherwise) | OK; test `eccentric_plunge` (66 yr apart) |
| 16 | `tend` silently rounded | WARNING giving the real end time | OK |
| 17 | Bad input stars not checked | repeated ids, negative or non-finite values, stars at one point refused; zero mass allowed | OK; test `input_checks` |
| 18 | Tests ran with collisions off | 10 new tests, 35 in all | all pass |

Also corrected: the parameter guide said verbose mode lists missing sections
(it now does) and that `runid` is at most 32 characters (now enforced); the
Makefile said only the Fortran code has the tree.

## The second look, 26 December 2026
The same reviewer, given the fixed code (c5d540b), found two things:
- **A hang I had brought in with fix 6.** LANDTOL 1e-9 could ask a group's
  landing for more than double precision can hold; the group then stopped a
  rounding error short and tried for ever (a 240-star cluster stopped just after
  0.02 Myr). Now the landing is never asked to be closer than 4 DBL_EPSILON of
  the stretch. The case finishes in 15 s with dE/E 6.6e-8 (as with LANDTOL
  1e-6). Test `landing_no_hang`, which fails on c5d540b.
- **Perturber lists after a group is opened.** Its stars other than the first
  take new slots and were missing from nearby groups' perturber lists (their
  tides and back-reaction) until those lists were next made. Now `opengroup`
  puts them on (`aradd`), and every list is marked out of date after a group is
  made (`arplstale`). Effect small: dE/E 6.6e-8 to 6.1e-8 on the 240-star case,
  4.1e-7 against 4.3e-7 on seed 1 of the 1k multiples (within the scatter).
- Its diff also set `NFEWFAC` to 0 (groups made however few bodies there are).
  First not taken (unexplained, and no change in its own case); then the
  reviewer explained it: the limit (a multiple of k stars only if the main
  integration has 2 k (k-1) bodies) was set for the old few-body integrator and
  costs accuracy with few bodies. Checked here on 20 bound triples and 20
  quadruples (100 AU, 5 onlookers): median energy error 1.1e-6 -> 2.4e-9
  (triples) and 2.3e-6 -> 1.1e-7 (quadruples), worst 4.8e-6 -> 2.6e-8 and
  3.7e-5 -> 1.1e-6, in about the same time (milliseconds either way). So
  `NFEWFAC` = 0 since 26 December; larger clusters are unchanged (they passed
  the limit already). Test `fewbody_small_n` now checks that the group forms.

The Christmas benchmarks (2b0d56d, LANDTOL 1e-6) cannot hang in this way.

## Left to do
- Compile `makeics` and run `check_findings.py --only 12 13` (needs gfortran).
- A group's orientation is held fixed in the rotating frame (with a tide), where
  it should turn at minus the frame's rotation (0.56 rad in 20 Myr, solar tide).
  Orbits are not affected.
- The audit's suspicions, not tested by it or here (see `FINDINGS.md`,
  "Suspected from reading"): `collcheck` with mergers off and a star near a
  binary's c.o.m.; the Coriolis jerk term in `arcorrect` with a tide; the active
  list after a merger; `acadded` dropping a neighbour silently when the list is
  full; tree multipoles ignoring softening; `collate_summary` columns.
