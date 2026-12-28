# HENDOS regression tests

`run_tests.py` runs the `hermite` executable on small problems whose answers
are known and checks each result against a tolerance. Run it after every
change to the code and before trusting a production run.

```
cd HENDOS/run && make hermite  # the tests use run/hermite
cd ../tests
python3 run_tests.py                 # all the tests
python3 run_tests.py --list          # what the tests are
python3 run_tests.py --only merger   # tests whose name contains 'merger'
python3 run_tests.py --keep          # keep the working files (in tests/work)
python3 run_tests.py --dry           # write the input files, run nothing
python3 run_tests.py --hermite /path/to/another/hermite
python3 run_tests.py --hermite ../archive/fortran/run/hermite_fortran   # the archived Fortran
```

A test that needs something the executable does not have is reported as SKIP
rather than FAIL, and is not counted (the tree tests, with an executable that
has no tree).

It needs Python 3 with numpy, and uses `analysis/hendosio.py` to read the
snapshots. Each test makes its own initial conditions, so `makeics` is not
needed. Set `OMP_NUM_THREADS` as for a normal run. The whole set should take
a few minutes. The exit status is 0 if everything passed, so it can be used in
a script.

Each test prints PASS, FAIL or SKIP and, underneath, every number it checked with
its limit:

```
kepler_eccentric       PASS   0.4 s
    ok    energy error                                   -3.1e-07   (limit 1.0e-05)
```

If a test fails its working files (parameter file, initial conditions, screen
log, snapshots) are left in `tests/work/<test name>/` to look at.

## The tests

| Test | What it runs | What it checks |
|---|---|---|
| `kepler_circular` | two stars, circular orbit, 10 periods, integrated directly | energy; stars back where they started |
| `kepler_eccentric` | two stars, eccentricity 0.9, 10 periods, directly | energy |
| `binary_closed` | the same binary treated as one body | exact Kepler orbit: energy to 1e-10, position, one group |
| `pythagorean_direct` | Burrau's three-body problem to t = 10, directly | energy |
| `pythagorean_fewbody` | the same as a regularised group, with nine light distant stars so that there are the 12 bodies a group of three needs | energy; a group was formed |
| `fewbody_small_n` | the three stars alone | a group is formed (no lower limit on the number of bodies); energy |
| `triple_frozen` | a stable hierarchical triple, alone | frozen as two Kepler orbits even with three bodies; energy; inner orbit unchanged |
| `plummer_direct` | 256-star Plummer sphere, 2 Myr, direct | energy; virial ratio; number of stars |
| `plummer_neighbours` | the same with the neighbour scheme | energy |
| `plummer_tree` | the same with the tree | energy |
| `tree_threads` | 800-star Plummer sphere with the tree, run with one thread and with two | identical to the last digit (the parallel build gives the same tree as a serial one) |
| `restart_tree` | a tree run stopped half way and restarted | ends exactly where the unbroken run ends |
| `tree_binaries` | Plummer sphere with 20 hard binaries, with the tree and by direct sums | energy; binaries closed; half-mass radius agrees with direct |
| `plummer_tide` | the same in the solar tidal field | Jacobi energy; tidal keys in the header |
| `header_flexible` | a run started from a snapshot with an unknown header key and an extra column added | keys follow the physics; the changed file is read correctly |
| `merger` | two stars collide head on beside a third | one star fewer; mass and momentum conserved (energy to 2e-3, momentum to 1e-5: just before they meet the pair has about 700 times the system's total kinetic energy); merger file, screen alert and header count; id of the more massive kept |
| `merger_off` | the same with `mergers = .false.` | the run stops with the collision alert |
| `ensemble` | three sets of initial conditions run as one ensemble, all at once | every member finishes with its own snapshots, log and header labels; the members differ; when two members are added only those two are run |
| `restart` | a run stopped half way and restarted | ends where the unbroken run ends (positions to 1e-9 pc) |
| `restart_neighbours` | the same with the neighbour scheme | the same |
| `perturbed_flyby` | a star passes a binary (a = 1e-4 pc, e = 0.5) at 5 binary sizes and 10 km/s; the binary a regularised pair all the time, against a very accurate direct run with no binary treatment (the encounter is not chaotic: two accurate direct runs agree to 1e-9) | the binary's semi-major axis (1e-6; the C code gives 2e-10) and eccentricity afterwards, the passing star's velocity, energy |
| `triple_regularised` | a stable triple that is not frozen (gclose tiny), 20 outer orbits | regularised, not frozen; energy (1e-8; gives 2e-10); inner orbit kept |
| `eccentric_plunge` | a binary with e = 0.9999 (pericentre 2 Rsun) whose apocentre reaches towards a third star | regularised while it plunges; energy (1e-6; gives 1e-9). This found the need to cap the steps of bodies near a group (`src/ar.c`, TIMESTEPS) |
| `hyperbolic_plunge` | two stars on an unbound orbit pass within 2 Rsun | regularised as an unbound pair; energy; no steps held at kmax |
| `restart_regularised` | a cluster with 30 binaries (regularised groups) stopped half way and restarted | ends exactly where the unbroken run ends (to the last digit) |
| `two_mergers_one_block` | two binaries with pericentres inside `rcoll` merging in the same block | both merge and the run goes on |
| `collision_any_tout` | a binary with its pericentre inside `rcoll`, `tout` = P/4 and P/20 | it collides whatever `tout` is |
| `pericentre_landing` | a regularised 20 AU pair whose stretch ends exactly at its 5 Rsun pericentre | energy kept to 1e-6 |
| `restart_changed_tout` | a restart with a different `tout` | refused, naming `tout`; with the same `tout` it runs |
| `restart_full_disk` | a restart file that cannot be written in full (file size limit) | the old one is kept, works, and a warning is given |
| `ensemble_unfinished` | an ensemble member whose log shows it did not finish | reported as unfinished, not counted as run; new members still run |
| `restart_no_duplicates` | a restart from an earlier restart file | no repeated times in the analysis file, times in order |
| `input_checks` | repeated id, negative mass, two stars at one point; zero mass | the first three refused naming the problem; zero mass runs |
| `systems_agree` | 30 binaries and an escaping binary | header `virial_ratio_systems` and binary count agree with `hendosanalysis.py`; neither star of the escaping binary counted bound |
| `star_through_binary_com` | mergers off, fewbody off: a test particle flying through a 100 AU Kepler binary's centre of mass | the run is not stopped as a collision |
| `ensemble_summary` | an ensemble whose members give a quantity with different values | every row of the summary has one value per column; missing ones are nan |
| `landing_no_hang` | a 240-star cluster with many regularised groups (from the second audit) | finishes (it used to hang), energy good to 1e-6 |
| `tide_wide_binary` | a 3000 AU and a 100 AU binary in the solar tide | the first is not grouped, the second is |

`landing_no_hang` uses the initial conditions in `tests/data/`. The ten before it were added after the code audit of 23 December 2026, one for each
fault the tests had not caught: until then every test but the merger tests ran
with `rcoll` = 0.

The limits are deliberately loose enough not to fail for harmless reasons
(a different compiler or number of threads) and tight enough to catch a real
mistake. They were first set from tests of the algorithms in Python, and
have since been checked against runs of the C code (which passes all of them
with room to spare). Tighten any that pass with a lot to spare, and note the
values your build gives so that later changes can be compared with them.

## Adding a test

Write a function `test_<name>(t)` in `run_tests.py`; it is found and run
automatically. `t` is a `Tester`:

- `t.write_ics(fname, m, pos, vel, types=None)` writes initial conditions
  (Msun, pc, km/s).
- `t.run(runid, icfile, section__name=value, ...)` runs the code. Parameters
  not given take the values in `DEFAULTS` at the top of the file. It returns
  the run: `.last` is the last snapshot (a `hendosio.Snapshot`), `.snaps` the
  snapshot files, `.log` the screen output, `.file('_mergers.dat')` any other
  file of the run.
- `raise Skipped('why')` marks the test as skipped, for when the executable
  does not have what the test needs (see `tree_run`).
- `t.check(what, value, limit)` passes if |value| < limit;
  `t.check(what, value, expected, 'equal')` passes if they are equal.

Helpers for initial conditions: `binary(m1, m2, a, ecc)`, `plummer(n)`,
`pythagorean()`. The constants `G`, `TUNIT` and `VUNIT` are the code's units.

Add a test whenever something new goes into the code (stellar evolution,
primordial multiples), and whenever a bug is fixed: a test that fails with the
bug and passes without it stops the bug coming back.
