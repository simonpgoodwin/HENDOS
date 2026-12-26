<p align="center"><img src="HENDOS_logo.jpg" alt="HENDOS logo" width="420"></p>

# HENDOS - HErmite N-body Dynamics Of Systems

The Sheffield group's N-body code for stellar dynamics (named after
Henderson's Relish). This file is the overview; the other READMEs are

- `src/README.md` - what every function does and which file it is in
- `src/ics/ICS_README.md` - how to change the way initial conditions are made
- `src/ics/FRACTAL_README.md` - how the fractal generator works
- `run/PARAMS_README.md` - a full description of every parameter
- `analysis/README.md` - the viewer and the analysis tools
- `tests/README.md` - the regression tests
- `benchmark/README.md` - comparing HENDOS with PeTar, NBODY6 and Starlab's kira
- `archive/fortran/README.md` - the old Fortran version of the N-body code

**These READMEs are kept up to date with the code: any change to the code
that alters what they describe must update them in the same change.**

## Directory structure
```
HENDOS/
  README.md              this file
  src/                   all source code
    README.md            what each function does and where it is
    hendos.h, *.c        the N-body code (C)
    ics/                 the initial conditions generator (Fortran)
      makeics.f90        the program
      plummersubs.f90    Plummer sphere (routine makeplummer)
      fractalsubs.f90    box fractals (routines makefractal, larsonfractal)
      masssubs.f90       stellar masses (routine maschberger)
      usersubs.f90       YOUR OWN structure, masses and last changes
      icrandom.f90       random numbers (ran3, gasdev)
      ICS_README.md      how to change the generator
      FRACTAL_README.md  how the fractals are made
  run/                   where the code is built and run
    Makefile             builds the executables into this directory
    params.nml           parameter file for hermite
    ics.nml              parameter file for makeics
    PARAMS_README.md     description of every parameter
    data/                initial conditions, snapshots, analysis files
  analysis/              looking at a run (Python)
    README.md            how to use them
    hendosview.py        the viewer: 3D view, plots, images, movies
    hendosanalysis.py    analyses of snapshots - add your own
    hendosio.py          reads snapshots and run-time analysis files; finds ensembles
    hendosensemble.py    puts the results of an ensemble together
    maketestdata.py      test files for trying the viewer
  benchmark/             comparing with PeTar, NBODY6 and kira (Python and a shell script)
    run_benchmarks.sh    builds, checks and runs the whole benchmark
    ics/                 initial conditions of the benchmark tests
    README.md            how to run the comparison and read it
    bench.py             runs HENDOS and PeTar, NBODY6 and/or kira on the same stars
    nbody6_patch.py      makes a copy of NBODY6 with full-precision snapshots
    addmultiples.py      makes binaries and triples of a makeics file's stars
    starlabio.py         converts to and from Starlab's dyn format
  tests/                 regression tests (Python)
    README.md            what the tests are and how to add one
    run_tests.py         runs hermite on problems with known answers
  archive/fortran/       the old Fortran N-body code
    README.md            what it is, how to build it, what changed
    src/, run/Makefile   its source, routine guide and Makefile
  HENDOS_logo.jpg        the HENDOS logo
  docs/                  notes on the methods (LaTeX), the regularisation log, TODO.md,
                         comparisons.md (HENDOS against other codes so far)
    larson.tex, .pdf     how the Larson fractals match the size-linewidth relation
    tidal.tex, .pdf      the Galactic tidal field and how it is integrated
```

## Building and running (all from `HENDOS/run`)
```
cd HENDOS/run
make                                        (builds hermite (C) and makeics (Fortran) here)
./makeics ics.nml                           (initial conditions: writes data/plum1k.dat)
export OMP_NUM_THREADS=8
./hermite params.nml | tee data/test01.log  (params.nml is the default name)
```
`make hermite` needs only a C compiler with OpenMP (gcc, as standard), and
`make makeics` needs gfortran. The compilers and flags are at the top of
`run/Makefile`.
All run parameters are in `params.nml` (written as a Fortran namelist, commented). Sections
changed per run are at the top (`&run`, `&output`, `&analysis`, `&tides`,
`&tree`), standard settings below (`&binaries`, `&collisions`, `&integrator`,
`&computing`). Any parameter or section left out takes its standard value.
Keep one parameter file per run in `run/` (e.g. `params_run01.nml`).

## Ensembles
An ensemble is a set of runs that differ only in the random number seed of
their initial conditions. The same parameter, `nensemble`, is given to both
programs:
```
./makeics ics.nml          nensemble = 20 in &ics: writes data/plum1k_e001.dat ... _e020.dat
./hermite params.nml       nensemble = 20 in &run: runs them all, nparallel at a time
python ../analysis/hendosensemble.py data test01      puts the results together
```
Each member is a separate run with its own files: its runid is the `runid` of
the parameter file with `_e001`, `_e002`, ... added, its screen output goes to
`<datadir>/<runid>_e001.log`, and the headers of its files say which ensemble
and which member it is. `./hermite params.nml 7` runs member 7 alone.
Members can be added later: raise `nensemble` in both files (with `ensfirst`
set to the first new member in `ics.nml`) and run both programs again; the
members already run to the end are left alone (members that were started but
did not finish are listed as unfinished, not skipped as done). `hendosensemble.py` finds the members
from their file names, however many there are now, and writes, for
every analysis, the mean, scatter, median and percentiles over the members
against time, a plot of each, a one-line-per-member summary, and all the
mergers in one file. See `run/PARAMS_README.md` and `analysis/README.md`.

## Looking at a run
`python ../analysis/hendosview.py data` (from `run/`) opens the viewer on the
runs in `data/`: a rotatable 3D view of each snapshot with the stars coloured
by mass, type, speed, energy or timestep; plots against time of quantities
worked out from the snapshots; plots of the run-time analysis files; and
images and movies. It needs Python with numpy and matplotlib. The modules
behind it can be used in your own scripts, and a new analysis is one function
in `analysis/hendosanalysis.py`. See `analysis/README.md`.

## Benchmarking
`benchmark/run_benchmarks.sh` runs a set of standard tests (Plummer spheres
of 1000 and 4000 stars, with and without a mass spectrum, and a cool fractal
that forms binaries; cool fractals with primordial binaries and triples)
through HENDOS and another code - PeTar, Aarseth's NBODY6 (a patched copy) or
Starlab's `kira` - at several accuracy settings each, after first checking
that the other code reads the stars and that the two codes agree. It measures wall-clock time and energy error in the same way
for both, and plots time against error so the codes are compared at equal
accuracy. `./run_benchmarks.sh quick` tries it out in a few minutes. See
`benchmark/README.md`.

## Data directory
Snapshots and analysis files are written to the directory `datadir` in the
`&output` section. The default, `'data'`, is `HENDOS/run/data`. Any other path
can be given, relative to `run/` or in full (`'/scratch/me/run01'`,
`'~/nbody/run01'`); it is made if it does not exist, and the run stops at the
start if it cannot be written to. The initial conditions file `icfile` is given
with its own path (e.g. `'data/plum1k.dat'`).

## Initial conditions
One program, `makeics`, in `src/ics/`, built into `run/` and driven by the
parameter file `ics.nml` (described in `run/PARAMS_README.md`). In order it
1. makes the **structure** - a Plummer sphere or a box fractal - in model
   units with every mass set to unity;
2. gives each star a **mass** from the Maschberger (2013) IMF (or all equal);
3. scales the positions to the **radius** asked for: the half-mass radius of
   a Plummer sphere, the total radius of a fractal;
4. moves to the centre of mass;
5. scales the **velocities** so that the system, with the masses and size it
   now has, has exactly the virial ratio asked for;
6. calls `userfinal` for any changes of your own;
7. prints a summary and writes the file.

The one exception to step 5 is a **Larson fractal** (`velocities = 'larson'`):
its velocities are set to the observed size-linewidth relation in km/s
(coefficient `vlarson`), the virial ratio asked for is not used, and the
virial ratio that results is reported. It rises as radius squared over mass.

All stars are single and of type `star`; binaries and multiples are not made
yet. All random numbers come from `ran3`.

The generator is written to be changed. `src/ics/usersubs.f90` holds three
routines for your own code - your own structure (`distribution = 'user'`),
your own masses (`imf = 'user'`) and a last step that can alter anything -
and every place in `makeics.f90` you are likely to want to change is marked
`! >>> CHANGE HERE`. `src/ics/ICS_README.md` gives recipes.

Fractal velocity fields: `standard` (the original makefractal velocities),
`inherit`, `random` and `larson`. In tests of a Python copy of the routines
(N = 1000, fractal dimension 1.6, ten fractals each) the rms velocity
difference between stars rose with separation to the power 0.50 for `larson`,
0.8 for `inherit`, 0.1 for `standard` and 0.0 for `random`. See
`src/ics/FRACTAL_README.md`, and `docs/larson.tex` for the Larson velocities.

## Units
- Internally: G = 1, mass unit = 1 Msun, length unit = 1 pc
  (velocity unit 0.06558 km/s, time unit 14.91 Myr - never shown to the user).
- ALL input and output is physical: Msun, pc, km/s, Myr (timesteps in yr).

## Particle types
- Every particle has a type: `star` (default), `white_dwarf`, `neutron_star`,
  `black_hole`, `planet`. In files the type is this name (no spaces, any case).
- Internally an integer code `itype[i]` indexing the table `typename_` in
  `src/params.c` (named codes `TSTAR`, `TWDWARF`, `TNSTAR`, `TBHOLE`, `TPLANET`
  in `src/hendos.h`).
- To add a type: increase `NTYPES` in `src/hendos.h` and add the name to
  `typename_` in `src/params.c` (no spaces, at most 12 characters). Nothing
  else changes. The initial conditions generator writes type names as text,
  so it needs no change.
- Types are set by the initial-conditions generator, read by `readic` (unknown
  names stop the run with the list of known types), kept through binary
  closing/opening (`btype`), and written to every snapshot.
- Types are labels only at present: they do not change the dynamics.

## Files (Linux: no spaces anywhere; `runid` may only use letters, digits, - _ .)
- `<datadir>/<runid>_snap_<time>Myr.dat` snapshots, time zero padded so `ls`
  lists them in time order, e.g. `data/test01_snap_000012.2500Myr.dat` (four
  decimals; more if snapshots are less than 1e-4 Myr apart)
- `<datadir>/<runid>_ana_<name>.dat` in-run analysis
- `<datadir>/<runid>_mergers.dat` one line per stellar merger (made at the
  first merger)
- `<datadir>/<runid>_restart.bin` restart file, binary (if `trestart` > 0)
- For member 7 of an ensemble `<runid>` is the runid of the parameter file
  with `_e007` added, and `<datadir>/<runid>_e007.log` is its screen output.
  `hendosensemble.py` writes `<datadir>/<runid>_ens_<what>.dat` and `.png`.
- A new run (start time 0) refuses to start if files for its runid exist in
  the data directory.
- The `creator` header line of every file says which code wrote it:
  `HENDOS (C, src/main.c)`, or `HENDOS (hermite.f90)` for the archived Fortran.

## Snapshot format (NBODY-SNAPSHOT 2) - also the initial-conditions format
- Header of `# key = value` lines (format, creator, date, runid, parameter file,
  initial conditions, time_Myr, n, total mass, units, frame, particle_types
  (number of each type), tide, integrator settings, energies and energy error,
  Lagrangian radii, c.o.m., wall time, columns and their units), ending
  `# end_header`. Since 24 December 2026 the header also gives the cluster with each
  bound system as one body (`findsystems` in `src/io.c`, the same as
  `dynamical_systems` in `analysis/hendosanalysis.py`): `systems_binaries`,
  `systems_higher_order`, `virial_ratio_systems`,
  `velocity_dispersion_3d_systems_km_s`, `velocity_dispersion_3d_stars_km_s`
  (every star), `energy_cluster_initial`, and `energy_error_cluster` (the
  error of the total energy as a fraction of the cluster's own energy at the
  start) with its maximum `energy_error_cluster_max`. The existing keys are
  unchanged.
- Then one line per star, in id order: `id m x y z vx vy vz type phi dt`
  (type = particle type name, phi = gravitational + tidal potential per unit
  mass, dt = current timestep).
- All N stars always appear individually (binaries and regularised groups are
  invisible in output). After a merger there is one star fewer.
- **The header is meant to grow.** The rules that keep old and new files
  readable by the same programs: readers look keys up by name and ignore keys
  they do not know; a key that is missing means that physics was off; the key
  `physics` lists what was on (e.g. `gravity tide binaries few_body regularised mergers`);
  and columns are found by name from the `columns` key, with new columns added
  after the existing ones. The lines that depend on the physics are written by
  `hdrphysics` in `src/io.c`, one block per piece of physics, each written
  only when it is switched on - so a run without a tide has no tidal keys, and
  stellar evolution will add its own block when it is on. `hendosio.py` reads
  files this way already.
- Initial-condition generators write the same format (first 9 columns); the code
  reads the first 9 columns and the start time from `time_Myr`, so any snapshot
  restarts a run.
- Older files still work, with every particle a star: NBODY-SNAPSHOT 1 (same
  but no type column) and legacy files with lines `m x y z vx vy vz`
  (bigfractals). The version is the number after NBODY-SNAPSHOT in the header.
- The first 8 columns are numeric; column 9 is text, so e.g. in Python use
  `np.loadtxt(f, usecols=range(8))` for the numbers and
  `np.loadtxt(f, usecols=8, dtype=str)` for the types.

## Screen output (`screen` in `&output`)
- `standard`: short header (including the number of each particle type and the
  data directory), one line per `tout` (time, % done, dE/E, Q, r_h, wall time,
  time left), summary at the end.
- `verbose`: also parameters, initial-condition diagnostics, and a block per
  output (energy components, errors, Lagrangian radii, c.o.m. drift, steps,
  timestep-level histogram, groups, mergers, neighbour scheme, speed).
- Warnings in both modes: |dE/E| > `dewarn`, steps held at `kmax`.
- Energies (direct-N, expensive) are only computed for screen output and snapshots.

## In-run analysis (`&analysis`)
Each analysis has a switch, runs every `tana`, writes `<runid>_ana_<name>.dat`
with a metadata header. Example included: `lagrangian` (1-90% Lagrangian radii,
sigma_3D). How to add a new one is described in `src/io.c`, above `ananame`.

## Integrator
- 4th-order Hermite (Makino & Aarseth 1992), block timesteps in powers of two on
  an exact integer clock, all stars synchronised every `tout`.
- dt = min(Aarseth criterion, `etap` x shortest pairwise free-fall/flyby time).
  `etap` (standard 0.1) sets the accuracy of close encounters, so tighten it
  with `eta` (`etap` = 5 to 10 `eta`).
- Predictor uses each star's a2, a3 from its last step (keeps 4th order with the
  velocity-dependent Coriolis force of the tide).
- Smallest step `tout/2**kmax`; steps limited there are reported.

## Physics options
- **Galactic tide** (`&tides`): Hill's approximation in the rotating frame,
  'none', 'solar' (Oort A, B: Bovy 2017; rho0: McKee et al. 2015) or a user tensor.
  Energies are Jacobi energies. Full description: `docs/tidal.tex`.
- **Binaries** (`&binaries`): a bound pair that is unperturbed all round its
  orbit (gamma = 2 r_apo^3 sum m_k/d_k^3 / m_b < `gclose`) is replaced by one
  body with an exact Kepler orbit. When gamma > `gopen` it becomes a
  regularised pair (below). Binaries in the initial conditions are closed at
  the start. Candidates: stars with steps < `dtclose`. Requires eps = 0.
- **Regularised groups** (`fewbody` in `&binaries`, `src/ar.c`): a perturbed
  binary, a close two-body encounter (bound, or an unbound plunge whose
  pericentre is under a thousandth of its separation), or a compact group of
  up to 6 stars - a binary meeting a star or another binary - whose
  perturbation at its current size is below `gfew` (5 `gfew` for a group
  meeting another body) is replaced by one centre-of-mass body,
  and its stars are integrated by algorithmic regularisation: the
  logarithmic-Hamiltonian leapfrog (Mikkola & Tanikawa 1999) with
  Gragg-Bulirsch-Stoer extrapolation, accurate to `artol` per step and regular
  at any pericentre. The stars feel the tidal pull of their perturbers (bodies
  with their own gamma > `gpert`), predicted from their Taylor series, and the
  perturbers and the centre of mass feel the resolved stars rather than a
  point mass, so the whole system has one Hamiltonian and the energy check
  includes the difference. A group is integrated ahead, at the start of a
  block, to the end of the step of its centre of mass or of its strongest
  perturber, whichever comes first, and found at times in between by
  interpolation. A star passing close by takes steps set by its distance to
  the group's stars, not just its centre of mass. When gamma > 10 `gfew` the
  group takes its nearest body in, or is split up (what happens when a star
  is ejected); a neighbouring group is taken in as soon as it alone perturbs
  the group by more than `gfew`, or if that is not possible the group is split
  up, because two groups see each other only as point masses. A group of three that is a
  stable hierarchy (Mardling & Aarseth 2001) and unperturbed (gamma <
  `gclose`) is frozen as two nested Kepler orbits (no secular evolution).
  There is no lower limit on the number of bodies: a group is made however
  few stars are left (since 26 December 2026; before, a group of k stars
  needed 2 k (k-1) bodies in the main integration, which cost accuracy in
  small-N runs).
- **Stellar collisions and mergers** (`&collisions`): two stars that pass
  within `rcoll` (default 10 Rsun) have collided - checked from the
  closest-approach distance in the force loop plus the two-body pericentre, and
  inside regularised groups. With `mergers` on (the default) they are merged: total
  mass at the centre of mass, id of the more massive, type of the more compact,
  no mass loss. Each merger is announced on the screen (`** MERGER`), written to
  `<runid>_mergers.dat` and counted in the snapshot headers; the orbital energy
  removed is tracked so the energy check still works. With `mergers` off the run
  stops with an alert. The same `rcoll` is used for every particle type.
- **Neighbour scheme** (`&neighbours`): Ahmad-Cohen scheme for direct
  summation in its Hermite form. Each star has a neighbour list; the neighbour
  (irregular) force is summed every step and the rest (regular force) only on
  longer regular steps, being extrapolated linearly in between and corrected by
  a Hermite corrector over the regular step. Switched off (with a note on the screen) for fewer than 200 stars.
- **Restart files** (`trestart`, `restart`): the complete state in binary,
  written at output times, from which a run carries on exactly. The file is a
  list of named sections that a reader can skip, so new physics can add its own.
- **Barnes-Hut tree** (`&tree`, `src/tree.c`): an octree with monopole,
  quadrupole and octupole moments and opening angle `theta`; the jerk from the
  monopole plus the internal-motion quadrupole term. Rebuilt every
  `ntreebuild` block steps and at every output time, and restocked (moments
  recomputed) on the steps in between. With the tree no timestep is shorter
  than `etatree` |a|/|j|, because the small jumps in the tree force as boxes
  open and close would otherwise make the Aarseth steps far too short.
  The tree pays above about 10,000 stars (1.8 times faster than direct
  summation at 16,000 on two cores, about 3 times at 64,000). The tide works
  with the tree; energies stay direct.

## Parallelisation (OpenMP)
Every loop whose cost grows with N is parallel; the number of threads is set
with `OMP_NUM_THREADS` and printed at the start of a run.
- **Forces**: parallel over active stars for big blocks (>= `nompmin`) or over
  the j-sum with reductions for small blocks (N >= `nompj`); tree walks
  parallel over active stars.
- **Tree build**: shared out at the top level - the root's eight octants are
  built by separate threads, each looking through all the particles for those
  in its octant. 2, 4 or 8 threads share the octants evenly and no more than 8
  are used. The tree is identical to a serial build (a test checks that runs
  with one and two threads agree to the last digit).
- **Tree moments**: parallel over the leaves, then over the top-level subtrees
  for the internal nodes.
- **Each block**: block-time search, predictor, corrector, acceptance and new
  timestep levels.
- **Neighbour scheme**: big blocks share out the active stars; for small
  blocks each full sum and neighbour search is shared out; the list
  bookkeeping when bodies change is parallel.
- **Other**: starting timesteps, energies and potentials, and the O(N) sums in
  the binary routines (perturbation, nearest neighbour).

- **Regularised groups**: the groups that need integrating at the start of a
  block are integrated at the same time, one per thread; their corrections to
  the active bodies' forces are shared out like the forces.

Still serial, because they are cheap or rare: making the list of active
particles, the binary and collision bookkeeping between blocks, output and
the in-run analysis.

## The archived Fortran version
HENDOS was first written in Fortran, and that version is kept in
`archive/fortran`. It reads
and writes the same files as the C code (except restart files), so every tool
works with either. It has never been compiled. See
`archive/fortran/README.md`, which also lists the bugs that were found when
the code was translated to C, and fixed in both.

## Debugging aids
- `HENDOS_DEBUG=1 ./hermite params.nml` prints the change in total energy
  across every binary or group event: close, open, freeze, a group formed, a
  Kepler binary regularised or a regularised pair made Kepler.
  Each change should be about 1e-7 or smaller, so a big one points straight
  at the event that is wrong.
- `HENDOS_TRACE="t1 t2" ./hermite params.nml` (times in Myr) prints every block
  between t1 and t2 in which the total energy changed by more than 1e-7,
  with the stars that were active. It costs an O(N²) sum per block, so keep
  the window short.

## Testing
`tests/run_tests.py` runs `hermite` on 36 small problems with known answers
(two-body orbits, the Pythagorean problem, a frozen triple, a Plummer sphere
by direct sums, with the neighbour scheme, the tree and a tide, the tree with
binaries, with one and two threads and through a restart, a merger, restarts,
ensembles, header flexibility, and for the regularised groups a flyby
against a very accurate direct run, a regularised triple, an e = 0.9999
binary plunging past a third star, a hyperbolic near miss and a restart) and
checks each against a tolerance. Run it after every change. See
`tests/README.md`.

## Status
The N-body code (C) has been compiled with gcc 13 and run. It passes all 36
regression tests, also with gcc's address and
undefined-behaviour checks on, and it has been run on clusters with many
primordial binaries. The algorithms were also checked with Python models as
they were written (Hermite with block steps, the tide, binaries, the
neighbour scheme, the old few-body integrator); the regularised groups were
checked in C against very accurate direct integrations. The regression-test
limits were first set from those models, and some have since been set from
the C runs.
The break-even of the neighbour scheme (200 stars) has not yet been measured
on real timings.
HENDOS has been compared with kira, PeTar and NBODY6 (`benchmark/`); what we
know so far, and what is still to run, is in `docs/comparisons.md`.
What is still to be done is listed in `docs/TODO.md`.
The initial conditions generator (Fortran) and the archived Fortran N-body
code have not been compiled here, because there is no Fortran compiler in
this environment.

Known limits of the new parts:
- with a tide, binaries and groups feel it only at their centre of mass, so
  pairs the tide perturbs by more than `gclose` (wider than about 2000 AU at
  1 Msun in the solar tide) are not grouped but integrated directly; grouped
  systems keep their orientation fixed in the rotating frame (0.56 rad wrong
  after 20 Myr in the solar tide; orbits unaffected);
- only triples are frozen; stable quadruples (2+2, 3+1) stay regularised;
- frozen triples have no secular evolution; the small change in a triple's
  energy while it is frozen is booked in `energy_change_frozen_triples`. A
  long-lived, weakly perturbed hierarchy that is not frozen is integrated
  orbit by orbit, which is accurate but can be slow: the next step would be
  'slow-down' (Mikkola & Aarseth 1996), which follows such a system by its
  orbit-averaged motion, Kozai cycles and all;
- perturbations of a Kepler binary below `gopen` (now 1e-6) are ignored,
  which sets the accuracy of binaries that pass in and out of that range
  (about 1e-6 of the binary's energy in a flyby with the old 1e-5, 1e-8 with
  1e-6; the regularised treatment alone gets 1e-10);
- a regularised group sees another group nearby as a point mass, until
  the other's own perturbation passes 0.1 `gfew` and the two are merged (or,
  above `gfew`, one is split up); the interaction left out until then
  becomes error at the merge (a few 1e-7 of the energy in a cool fractal
  with primordial multiples; see `docs/regularisation_log.md`);
- perturber lists are found by an O(N) search, which with the tree at large N
  will cost more than the tree force for groups that step often;
- mergers conserve mass and momentum, with no mass loss, kick or change of
  radius - stellar evolution will supply those;
- in the neighbour scheme the predictor's higher-order terms are not corrected
  when a neighbour list changes (NBODY6 does this), and every block still
  predicts all N bodies.
