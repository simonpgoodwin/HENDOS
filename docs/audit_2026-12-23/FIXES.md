# HENDOS: suggested fixes and how to check them

Numbers match `FINDINGS.md`. These are suggestions. "Tried" means the change is in `candidate_fixes.diff` and was tested on a copy. Everything else is untested advice.

With the whole diff applied, findings 1, 2, 6 and 14 come out OK and all 25 supplied tests pass. Four 600-star runs with 200 binaries and `rcoll` 100 Rsun, which had stopped before for the seeds tried, ran to 0.5 Myr with dE/E below 3e-8. To apply it: `cd HENDOS && patch -p1 < ../candidate_fixes.diff`.

"Check N" means `check_findings.py HENDOS --only N` prints OK.

## Fix first

### 1. A merger can stop the run
- **Where:** `arintegrate` in `src/ar.c`; `bincheck` in `src/groups.c`.
- **Fix (tried):** at the start of `arintegrate`, if fewer than two stars have mass, let the survivor drift to the end of the stretch and return. The group is then opened at a later step.
- **Alternative:** let `bincheck` open every one-star group in the block. Opening moves bodies between slots, which is why the code allows only one per block, so this is riskier.
- **Done when:** check 1.

### 2. Collisions can be missed
- **Where:** `bincheck` in `src/groups.c`, the branch `mode == 2 && gorb < gclose`.
- **Fix (tried):** before `tokepler`, skip the pair if `rcoll > 0` and its pericentre is inside `rcolli`, the same test as in `pairstate`.
- **Watch for:** the cost of a pair with pericentre just outside `rcoll` is unchanged, but pairs inside it now stay regularised until they collide.
- **Done when:** check 2 gives one merger for every `tout`.

### 3. Restarting with a different `tout`
- **Where:** `writerestart` and `readrestart` in `src/restart.c`; `main.c`, where `time = time0 + iout*tout`.
- **Simplest fix:** store `tout`, `kmax` and `fewbody` in a new section of the restart file, and refuse to restart if they differ, naming the parameter. The format is made for new sections: unknown ones are skipped by older code. Decide what to do with old files that lack the section; a warning is reasonable.
- **Fuller fix:** allow a new `tout`. That needs the output count and time origin reset, and every step (`dtk`, `lev`, and `dtreg`, `levr` with the neighbour scheme) converted to the new ticks and block levels.
- **Done when:** check 3 (accepts correct times, or an ERROR line naming `tout`), and a restart with unchanged parameters still gives identical positions. The supplied restart tests cover that.

### 4. A full disk destroys the restart file
- **Where:** `writerestart` in `src/restart.c`.
- **Fix:** before the rename, check `ferror(f)`, `fflush`, `fsync` and the return of `fclose`. If any fails, delete the temporary file, keep the old one and print a clear warning.
- **Also:** snapshots and analysis files were not checked for this. Look at whether they ignore write errors too.
- **Done when:** check 4.

### 5. Interrupted ensemble members are skipped
- **Where:** `runensemble` in `src/main.c`, which tests only that the log file exists.
- **Fix:** count a member as done only if its log ends with the "finished at t" line that `endinfo` prints, or write a small marker file on success. List unfinished members by name.
- **Watch for:** rerunning one directly will hit `checkrunid`, because its old files exist. Either clear that member's own files or tell the user to restart or delete them. Do not delete results silently.
- **Done when:** check 5 (accepts a completed member, or a message containing "incomplete", "interrupted" or "unfinished").

## Then these

### 6. Energy jump at pericentre
- **Where:** `LANDTOL` and `landfix` in `src/ar.c`.
- **Fix (tried):** `LANDTOL` from 1e-6 to 1e-9. The error falls from 1.2e-3 to 9e-9 in the check.
- **Better:** compare the leftover time with the local dynamical time, sqrt(r^3/m) of the closest pair, as well as with the stretch. Update the comments that say this error is negligible.
- **Done when:** check 6.

### 10. Bound fraction and bound mass
- **Where:** `bound_fraction` and `bound_mass` in `analysis/hendosanalysis.py`.
- **Fix:** treat each bound multiple as one body, using its centre-of-mass velocity and the potential without its own members. `find_systems` and `system_energies` in the same file already find the multiples. State in the README that with a tide this is not an escape criterion.
- **Done when:** check 10, where neither star of the escaping binary should count.

### 11. Duplicate rows after a restart
- **Where:** `ana_init` in `src/io.c`, and the merger log in `groupmergelog`, `src/groups.c`.
- **Fix:** on a restart, drop rows later than the restart time before appending. Write the shortened file under a temporary name first.
- **Also:** make `collate_runtime` in `analysis/hendosensemble.py` sort times and remove duplicates, for files that already have them.
- **Done when:** check 11, and `_mergers.dat` has no repeated mergers after the same treatment. The script does not test the merger file.

### 12. Seeds
- **Where:** `src/ics/makeics.f90`, `idum=-ABS(seedmem)`.
- **Fix:** refuse seeds below 1, and correct the comment in `ics.nml` and the guide. This keeps every existing positive seed giving the same stars.
- **Done when:** check 12.

### 13. `makeics` errors
- **Where:** `src/ics/makeics.f90`.
- **Fix:** use `ERROR STOP`, or `STOP 1`, after every error, in all the files in `src/ics`. After reading, scan `ics.nml` for section names other than `ics`, `fractal` and `masses`, and stop if one is found. A deleted section must still be allowed.
- **Done when:** check 13.

### 14. Tree perturbation
- **Where:** `treeperturb` in `src/tree.c`.
- **Fix (tried):** never accept a leaf whole if it holds an excluded body. The comment claiming this already happens is wrong for a leaf with one star.
- **Watch for:** speed on large N. This was not timed.
- **Done when:** check 14.

### 15. Snapshot names
- **Where:** `snapname` in `src/io.c`.
- **Fix:** stop at the start with an error if the snapshot interval is below 0.0001 Myr. Adding decimals also works, but check the pattern in `analysis/hendosio.py`, `checkrunid` and the sorting of old and new names.
- **Done when:** check 15 (accepts all 11 files, or a refusal).

### 16. End time
- **Where:** `main.c`, `nout = lround((tend - time0)/tout)`.
- **Fix:** print a WARNING that names `tend` and gives the time the run will really end, as is done for `tsnap`.
- **Done when:** check 16.

### 17. Input checks
- **Where:** `readic` in `src/io.c`.
- **Fix:** refuse repeated ids, negative or non-finite masses, non-finite positions or velocities, and stars at the same position, naming the star. Zero mass ran correctly in a test, so ask Simon if massless particles are meant to be allowed.
- **Done when:** check 17.

### 18. Test coverage
- **Where:** `tests/run_tests.py`, where `DEFAULTS` sets `collisions.rcoll` to 0.
- **Fix:** add tests for two mergers in one block, collision at several values of `tout`, a stretch ending at pericentre, and restart with a changed `tout`. `checks/check_findings.py` has the set-up for each.

### Documentation
- The parameter guide says verbose mode lists missing sections and that `runid` is at most 32 characters. Make the code do both, or correct the guide.
- The Makefile says only the old Fortran code has the tree. The C code has it.

## Ask Simon first

### 7. Groups do not feel the Galactic tide
This is missing physics, so the choice depends on the science. The options are:
- document it as a limit on wide binaries;
- add the tide to gamma, so that wide binaries are not closed as Kepler orbits (the smallest change);
- add the tide and Coriolis terms to the regularised equations of motion as well.

If either change is made, compare grouped and direct runs with check 7, in both eccentricity and orientation.

### 8. Virial ratio and energy error
Ask if he wants cluster-only values, with each binary as one body, printed beside the present ones. That is safer than changing what the existing columns mean, since old runs use them.

### 9. Velocity dispersion
Ask which definition he wants by default: every star, or systems as single bodies. The second should use bound pairs found the same way each time. At present it depends on which pairs the integrator happens to have closed.
