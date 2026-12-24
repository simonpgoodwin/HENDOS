# HENDOS code audit: the findings

Audit of 23 December 2026. Suggested fixes, and how to tell each one is done, are in `FIXES.md`. Line numbers refer to the source in `HENDOS_code_only.tgz`.

The core dynamics is sound: HENDOS builds cleanly, all 25 supplied tests pass, and direct-summation runs conserve energy to about 1e-9. The serious faults are around that core. One merger case stops the run, some collisions are missed, and a restart with a changed `tout` gives wrong times. The HENDOS source has not been changed.

## Findings at a glance

Every finding in this table was reproduced by running the code. Numbers 1 to 5 are the ones to fix before production runs.

| No. | Finding | Severity | Where |
| --- | --- | --- | --- |
| 1 | The run stops if a merged pair is not opened in the block where its step ends | High | `groups.c:1153`, `ar.c:879` |
| 2 | A pair with pericentre inside `rcoll` can become a Kepler binary and never collide | High | `groups.c:1251` |
| 3 | Restarting with a different `tout` gives wrong times and overwrites snapshots | High | `restart.c`, `main.c:391` |
| 4 | A full disk replaces a good restart file with a truncated one | High | `restart.c:130` |
| 5 | An interrupted ensemble member is later counted as already run | High | `main.c:100` |
| 6 | Regularised groups can lose energy if a stretch ends at pericentre | Medium, rare | `ar.c:458` |
| 7 | Groups do not feel the Galactic tide or Coriolis force internally | Medium for wide binaries | `ar.c`, `groups.c` |
| 8 | Energy error and virial ratio include the binaries’ internal energy | Medium | `io.c` |
| 9 | Velocity dispersion depends on which tool reports it | Medium | `io.c:315`, `hendosanalysis.py:98` |
| 10 | Members of escaping binaries can count as bound | Medium | `hendosanalysis.py:545` |
| 11 | Restarting after a crash duplicates rows in the analysis files | Medium | `io.c`, `hendosensemble.py:209` |
| 12 | Seed 0 and negative seeds repeat ensemble members | Medium | `makeics.f90:169` |
| 13 | `makeics` reports success after an error, and ignores a misspelt section | Medium | `makeics.f90` |
| 14 | The tree can count a star as its own binary’s perturber | Low | `tree.c:492` |
| 15 | Snapshots less than 100 yr apart overwrite each other | Low | `io.c:628` |
| 16 | `tend` is silently rounded to a multiple of `tout` | Low | `main.c:205` |
| 17 | Bad input stars are not checked | Low | `io.c` |
| 18 | The supplied tests run with collisions off | Coverage gap | `run_tests.py` |

## Fix before production runs

### 1. A merger can stop the run

Two equal-mass binaries (100 AU, pericentre 5 Rsun, `rcoll` 10 Rsun) that merge in the same block stop the run every time. The message is “the regularised integration of a group failed (step too small)”. One such binary on its own merges and carries on correctly. The same happened at 30 and 300 AU.

- **Cause:** after a merger the group holds one star, and `bincheck` should open it at the end of its step. Only one group is opened per block, so a second one is integrated again. With one star the potential U is zero, the step becomes NaN, and the code stops after 100 failed tries. An instrumented copy showed exactly this state.
- **How often:** with 200 thermal-eccentricity binaries (5 to 300 AU) and `rcoll` 100 Rsun, all three seeds stopped within the first 0.25 Myr. At 10 Rsun two seeds each had one merger and finished. A scratch copy that simply lets a lone star drift ran four seeds of the 100 Rsun case to 0.5 Myr.

### 2. Collisions can be missed

A 1+1 Msun binary at 100 AU with pericentre 5 Rsun and `rcoll` 10 Rsun merges if `tout` is P/2. It never merges in 10 periods if `tout` is P/4 or P/20. The same happened at 20 and 1000 AU, so whether two stars collide depends on the output interval.

- **Cause:** `pairstate` refuses to make a Kepler binary of a pair with pericentre inside `rcoll`. The regularised-to-Kepler branch in `bincheck` (`groups.c:1251`) has no such test. The pair is regularised, then converted at its next centre-of-mass step. `src/README.md:321` says this never happens.
- **How often:** the pair is lost only if its centre-of-mass step is shorter than the time to pericentre. In four 600-star runs (using the scratch copy from finding 1) with `rcoll` 100 Rsun, all 35 primordial pairs inside `rcoll` did merge. Wide, eccentric binaries in dense clumps are the ones at risk.

### 3. Restarting with a different `tout` gives wrong times

A run stopped at 1.0 Myr with `tout` 0.25 was restarted with 0.125. Its next output was labelled 0.625 Myr. The original 1.0 Myr snapshot was then overwritten by the state at 1.5 Myr: its positions match the unbroken run at 1.5 Myr to a median of 1e-8 pc.

- **Cause:** time is computed as `time0 + iout*tout`, and the restart file holds `iout` but not `tout`. Steps are stored in ticks, which also scale with `tout`.
- **Raising `tout`** from 0.25 to 0.5 is as bad. With `tend` 3 Myr the first output after the 1.0 Myr restart is labelled 2.5 Myr. With `tend` 2 Myr the run stops, saying wrongly that the file is already at the end time.
- `kmax` and `fewbody` are not stored or checked either, although the parameter guide says `fewbody` must match. I have not tested those two.
- With unchanged parameters a restart is exact: the final positions were identical to the unbroken run.

### 4. A full disk destroys the restart file

With file size capped at half the restart file, the run finished with exit status 0 and no warning. The good 99,968-byte file had been replaced by a 49,984-byte one that could not be read. `writerestart` never checks `fwrite` or `fclose` before renaming, although its comment says the previous file is always safe.

### 5. Interrupted ensemble members are never finished

I killed a three-member ensemble during member 2 and ran it again. Member 2 was reported as “already run” and skipped, leaving only its t = 0 snapshot. The final message said 1 of 1 members ran to the end. The test for “already run” is only that the log file exists, so any member that stops early, including through finding 1, is skipped in the same way.

## Physics to know about when interpreting results

### 6. Energy jump when a regularised stretch ends at pericentre

A 20 AU binary with pericentre 5 Rsun picks up a permanent dE/E of 1.2e-3 when an output falls exactly on pericentre. With `tout` = P/1.99 the error is 5e-12.

- **Cause:** the last piece of each stretch is a second-order Taylor step (`landfix`), allowed to be up to 1e-6 of the stretch (`LANDTOL`). At a very close pericentre that is not small. In a scratch copy the energy was good to 4e-9 before that step and 1.2e-3 after it. Reducing `LANDTOL` to 1e-9 kept the error below 1e-7.
- **How often:** rare, because the stretch must end within the brief pericentre passage. It grows steeply with eccentricity: at 20 AU with pericentre 20 Rsun the error is only 6e-9.

### 7. Groups do not feel the Galaxy internally

The tide and Coriolis force act on a group’s centre of mass but not on its members. I followed a 0.5+0.5 Msun binary with e = 0.5 for 20 Myr in the solar tide, grouped and then integrated directly.

| Semi-major axis (AU) | e, grouped | e, direct |
| --- | --- | --- |
| 1,000 | 0.5000 | 0.4998 |
| 3,000 | 0.5000 | 0.4987 |
| 10,000 | 0.5000 | 0.4985 |
| 20,000 | 0.5000 | 0.4982 |

- The changes are small over 20 Myr but systematic, so the disc tide cannot drive wide binaries in long runs. The perturbation gamma also omits the tide. By my estimate the tide alone exceeds `gclose` beyond about 1,300 AU at 1 Msun.
- The orbit’s orientation is also held fixed in the rotating frame, where it should turn by about 0.56 rad in 20 Myr.
- The energy check does not show any of this.

### 8. Energy error and virial ratio are diluted by binaries

In a 600-star test with 200 binaries, the reported virial ratio was 0.45. Treating each binary as one body it was 0.27, so a cold cluster looked close to equilibrium.

The total energy was 4.4 times that of the cluster alone, so dE/E understates the error in the cluster’s own dynamics by the same factor. For the tree, 1.1e-5 reported in 0.4 Myr is about 5e-5 of the cluster’s energy. Harder binaries would make this worse.

### 9. Two different velocity dispersions

For the same snapshot of that run the code reported 0.62 km/s and the Python tool 1.63 km/s. The code uses the centre of mass of each closed group, and Python uses every star, orbital motion included. The code’s value also jumps whenever a binary is opened or closed.

### 10. Bound fraction

A star’s potential includes its own companion. I sent a 50 AU binary out of a cluster with a centre-of-mass energy of +4.5 (km/s)^2 per unit mass. One member had +4.5 and the other -8.4, so one of the two was counted as bound. With a tide, energy below zero is also not the escape criterion.

## Fragile or misleading behaviour

- **11. Duplicate rows after a crash.** Restarting from an earlier restart file appends to `_ana_*.dat`. In a test, 55 rows held only 49 distinct times and time ran backwards once. The ensemble tool assumes times increase. By reading, `_mergers.dat` is appended to in the same way, so mergers would be counted twice.
- **12. Seeds.** The guide allows any whole number. Seed 0 makes members 1 and 2 identical. An ensemble of five starting at seed -2 contained only two distinct clusters.
- **13. `makeics` errors.** It returns exit status 0 after an error, so scripts cannot detect a failure. Writing `&fractl` for `&fractal` silently gave the standard fractal in place of the Larson one requested. `hermite` handles the same mistake properly.
- **14. Tree perturbation.** A star alone in its tree leaf is accepted before the exclusion list is checked, so a pair can be treated as perturbed by its own member. In 3,000 random placements this wrongly put gamma above 1e-3 for 4 pairs at 100 AU and 14 at 1,000 AU. The effect should be a delay in closing a binary.
- **15. Snapshot names** have four decimals in Myr, so finer output overwrites itself.
- **16. End time.** `tend` = 1.0 with `tout` = 0.3 finishes at 0.9 Myr without a warning. `tsnap` does give one.
- **17. Input checks.** Two stars with the same id are accepted. Two stars at the same position stop the run with the regularisation error from finding 1, which hides the real cause. A negative mass did the same in one test and was accepted in another.
- **18. Test coverage.** The tests set `rcoll` to 0 except in the merger tests, while the standard value is 10 Rsun. Nothing tests two mergers together or a restart with changed parameters. That is why findings 1 to 3 pass unseen.
- **Documentation.** The parameter guide says verbose mode lists missing sections, and that `runid` is limited to 32 characters. The code does neither.

## Suspected from reading, not tested

- With mergers off, `collcheck` may stop the run when a star passes close to a binary’s centre of mass, even if it is far from both stars.
- When a tide is on, the correction for regularised groups (`arcorrect`) is added after `tideadd`, so its Coriolis jerk term is missing. The effect should be small.
- After a merger, `startbody` overwrites the active list, so other groups in that block may be checked one step late.
- `acadded` drops a new neighbour without a message if the neighbour list is full.
- Tree multipoles ignore softening, while the energy includes it.
- `collate_summary` takes its columns from member 1, so they could misalign if another member gives a different set.

## What was checked and found correct

- **Build and tests:** one harmless compiler warning. All 25 tests pass in the normal build and with memory and undefined-behaviour checks on. `kepler_circular` passes with little margin (6.1e-8 against a limit of 1e-7).
- **Integrator, by derivation:** Hermite predictor and corrector, the Aarseth step, the neighbour scheme’s regular corrector, the Kepler solver, the Mardling-Aarseth criterion, and the solar tidal tensor and Coriolis signs.
- **Production-like runs:** 600 stars with 200 binaries for 0.4 Myr gave dE/E of 2e-9 direct and 3e-9 with the neighbour scheme. Results are identical on one and two threads, including the tree.
- **Tree force:** errors from a distant node fall as distance to the power -4, as they should with an octupole. The rms error on a clumpy 2,000-star set is 0.07% at `theta` 0.3 and 0.9% at 0.5. The guide quotes 0.02% and 0.2% for 100,000 stars.
- **Close passages:** regularised pairs kept regularised always collided at their first pericentre, for 10 to 300 AU and pericentres of 2 to 8 Rsun.
- **Initial conditions:** the Plummer half-mass radius is within 0.1% and the masses fit the Maschberger function at 20,000 stars. Larson velocities scale as the square root of separation. Fractals failed for 1 seed in 600.
- **Python tools:** the ensemble tool and viewer run on the supplied test data. The Q parameter and rank test were checked by reading.

## What was not covered

I did not run large-N or long production runs, compare against another N-body code, or use the viewer interactively.
