# Benchmarking HENDOS against PeTar, NBODY6 and Starlab's kira

Runs the same stars through HENDOS and another code and compares how long each
takes to reach a given accuracy, and whether they get the same answers. The
other code is PeTar (Wang et al. 2020; tree, Hermite and slow-down AR),
Aarseth's NBODY6 (Hermite, Ahmad-Cohen neighbours, KS, chain and merger
regularisation: the closest relative of HENDOS) or Starlab's kira. kira is fine for smooth clusters but cannot do cool fractals
with primordial binaries and triples (see "The multiples test"), so PeTar is
the comparison for what HENDOS is for. HENDOS can do the same problem in
several ways (direct sums, the neighbour scheme, the tree, with or without
regularised groups), so it is run in one or more *modes*, and each mode is a
curve of its own.

The results so far, code by code, are gathered in `../docs/comparisons.md`,
which is updated as new benchmarks come in.

**Keep this file up to date: if the scripts or what they measure change,
change this in the same edit.**

| File | What it is |
|---|---|
| `run_benchmarks.sh` | **start here**: builds everything, makes the stars, checks the other code against HENDOS, runs the whole set of tests |
| `ics/*.nml` | the initial conditions of the tests, for `makeics` |
| `bench.py` | runs the codes (HENDOS, and kira, PeTar and/or NBODY6) on one set of stars, times them, measures the energy errors, makes the table and plots |
| `nbody6_patch.py` | makes a copy of your NBODY6 that writes full-precision snapshots (OUT3D), which `bench.py` needs |
| `starlabio.py` | converts a HENDOS file to Starlab's `dyn` format, and reads `dyn` files (kira output) |

Needs Python 3 with `numpy` and `matplotlib`, the `analysis` directory next to
this one, a C compiler with OpenMP and gfortran (to build `hermite` and
`makeics`), and PeTar (with its `petar.init` beside it), NBODY6 (patched; see
"NBODY6") or Starlab's `kira`.

## The quick way
In bash; in tcsh write `env PETAR=... ./run_benchmarks.sh ...` and `>&` for
`> file 2>&1`.
```
cd HENDOS/benchmark
PETAR=/path/to/petar ./run_benchmarks.sh quick_petar
                                 one small test against PeTar (a few minutes)
PETAR=/path/to/petar ./run_benchmarks.sh multiples_petar
                                 cool fractals with primordial multiples, PeTar (days)
NBODY6=/path/to/nbody6_bench/Ncode/nbody6 ./run_benchmarks.sh quick_nbody6
                                 one small test against NBODY6 (a few minutes)
NBODY6=/path/to/nbody6_bench/Ncode/nbody6 ./run_benchmarks.sh multiples_nbody6
                                 cool fractals with primordial multiples, NBODY6 (days)
./christmas.sh                   all the outstanding sets, several at once, unattended
                                 (see "A fortnight unattended")
./run_benchmarks.sh multiples_hendos
                                 the same with HENDOS alone (days)
KIRA=/path/to/kira, with:
./run_benchmarks.sh quick        one small test against kira (a few minutes)
./run_benchmarks.sh              the standard set (an hour or so)
./run_benchmarks.sh big          the standard set and 16,000 stars (many hours)
KIRA=/path/to/kira SEEDS="1 2 3" ./run_benchmarks.sh
./run_benchmarks.sh multiples    cool fractals with primordial binaries and triples,
                                 an ensemble of 20 (days on one core - see below)
```
The script builds `hermite` and `makeics`, makes the initial conditions of
every test, runs the check described below, and stops there if the check
fails. Then it runs `bench.py` on every test. Each test gets its own
directory, `results/<test>_s<seed>/`, and all the tables are collected in
`results/summary.txt`. Settings (kira's path, the seeds, threads) are given in
front of the command and are listed at the top of the script, as are the
tests:

| Test | Stars | To (Myr) | HENDOS modes | What it tests |
|---|---|---|---|---|
| `plummer_eq_1k` | 1000 equal-mass, Plummer, r_h = 1 pc | 10 | direct, neighbours | the basic integrators |
| `plummer_imf_1k` | 1000 from the Maschberger IMF, Plummer | 10 | direct, neighbours | the same with a mass spectrum |
| `fractal_cool_1k` | 1000, box fractal D = 1.6, Q = 0.3 | 5 | direct, neighbours, nofew, nobin | binaries and multiples forming, and what the binary and few-body treatments are worth |
| `plummer_eq_4k` | 4000 equal-mass, Plummer | 4 | direct, neighbours | where the neighbour scheme starts to pay |
| `plummer_eq_16k` (big only) | 16,000 equal-mass, Plummer | 1 | direct, neighbours, tree | large N, and the tree |

**Stopped part way?** Run the same command again. A test that has finished
(it has `results/<test>_s<seed>/results.json`) is not run again, the initial
conditions already made are kept, and a test that was cut off is started
again from the beginning. `REDO=1` runs finished tests again.

Each runs for a few crossing times. Single runs vary a lot (the first
benchmarks showed a factor of ten between runs that differed only in `eta`),
so the script runs **three seeds by default** (`SEEDS="1 2 3"`); give more for
anything you quote, or one (`SEEDS=12345`) for a quick look. The fractal fails to build for
roughly one seed in ten (see `src/ics/FRACTAL_README.md`); the script reports
that and skips the test for that seed.

## The kira command line and the check
The kira command is one line near the top of `bench.py`:
```
KIRA_CMD = '{kira} -t {tend} -d {dt} -D {dt} -a {eta} -e 0 -u'
```
The options are as `kira_init.C` of Starlab 4.4 reads them: `-t` the length of
the run, `-d` the interval between log outputs, `-D` (with a number) the
interval between snapshots, `-a` the accuracy parameter eta, `-e` the
softening (0, as in HENDOS) and `-u` to switch on kira's unperturbed binary
motion (HENDOS treats unperturbed binaries specially too, so this is the like
for like comparison). Times are in N-body units, converted by the script.

The options were read from the Starlab source, but kira itself has not been
run with them here (there was no kira where this was written). So **run the
check first** - the script does it for you, or by hand:
```
cd HENDOS/run
python ../benchmark/bench.py data/plum1k.dat --tend 5 --check
```
It runs kira and HENDOS for one output interval on the stars and checks that
kira ran, wrote snapshots that can be read, kept every star, reached the end
time (which shows the units are converted correctly) and conserved energy;
that HENDOS did the same; and that the two codes agree on where the stars are
after the interval. It ends with "All is well" or says what failed.

The scripts, the check and the driver were tested end to end here with a
stand-in for kira (a small leapfrog integrator that reads and writes dyn files
and takes kira's options), including all five HENDOS modes, two seeds, the
tables, the plots and the summary.

## Running bench.py by hand
For your own initial conditions:
```
cd HENDOS/run
./makeics ics.nml                                   (writes data/plum1k.dat)
python ../benchmark/bench.py data/plum1k.dat --tend 5 --check
python ../benchmark/bench.py data/plum1k.dat --tend 5
python ../benchmark/bench.py data/plum1k.dat --tend 5 --modes direct neighbours
```
Options:

| Option | Meaning | Standard |
|---|---|---|
| `--tend` | end time (Myr) | must be given |
| `--nout` | number of outputs and snapshots over the run | 20 |
| `--modes` | the ways HENDOS is run, one curve each (see below) | direct |
| `--eta-hendos` | HENDOS `eta` values to run in every mode | 0.04 0.02 0.01 |
| `--eta-kira` | kira `-a` values to run | 0.2 0.1 0.05 |
| `--hermite` | the HENDOS executable | `../run/hermite` |
| `--threads` | OpenMP threads for HENDOS | 1 |
| `--out` | directory for everything | `bench_<ic file name>` |
| `--skip-kira`, `--skip-hendos` | run only one of the codes | |
| `--kira` | the kira executable | `kira` (on your path) |
| `--check` | only run the check described above, then stop | |

## The HENDOS modes
| Mode | Forces | Kepler binaries | Regularised groups | Compare with kira? |
|---|---|---|---|---|
| `direct` | direct sums | on | on | yes - the like-for-like comparison |
| `neighbours` | direct sums with the Ahmad-Cohen neighbour scheme | on | on | yes |
| `tree` | Barnes-Hut tree | on | on | not like for like: the forces are approximate |
| `nofew` | direct sums | on | off | shows what regularisation gains (perturbed binaries and close encounters integrated directly) |
| `nobin` | direct sums | off | off | shows what the whole binary treatment gains |

kira treats unperturbed binaries and multiples specially too, so `direct` and
`neighbours` are the fair comparisons with it. `nofew` and `nobin` are there
to compare HENDOS with itself. In `neighbours` mode the regular-force
parameter `etar` is set to a quarter of `eta` in every run, so the two are
tightened together (`ETAR_OVER_ETA` in the script). With half of `eta`, a
1000-star Plummer sphere (10 Myr, `eta` = 0.01) gave 2e-6 against 5e-8 with
direct summation; with a quarter, 6e-8 in 24 s against direct's 37 s.

The modes are the table `HENDOS_MODES` near the top of `bench.py`; to add
one (a different `theta` for the tree, say), add a line there and, if it needs
a parameter that is not yet in it, a line to `HENDOS_PARAMS` just above.

## What it does
1. Converts the HENDOS initial conditions to a `dyn` file in standard N-body
   units (G = 1, total mass 1, virial radius 1), which is what kira expects,
   and saves the units so that kira's output can be put back into Msun, pc,
   km/s and Myr.
2. Runs kira, and HENDOS in each mode asked for, once for every accuracy value
   given, timing each run.
3. Works out the energy error of every run **in the same way for both
   codes**: by direct summation over the stars of the initial conditions and
   of every snapshot. Neither code's own energy report is used. The figure
   plotted is the **largest** |dE/E| at any snapshot; the error at the end is
   given too, but on its own it is a poor measure, because the error can
   change sign during a run and a run can end with a tiny error by luck
   (both codes did so in the first benchmarks).
4. For every HENDOS run, takes from the header of its last snapshot what the
   binary and few-body machinery did (binaries closed, few-body groups formed,
   triples frozen) and HENDOS's own energy error, and checks that the number
   of stars has not changed.
5. Writes a table and two plots.

HENDOS has two timestep parameters besides `eta`: `etap` (the pairwise
free-fall and flyby limit) and, with neighbours, `etar`. The script ties both
to `eta` (`etap` = 5 `eta`, `etar` = 0.25 `eta`; `ETAP_OVER_ETA` and
`ETAR_OVER_ETA` in `bench.py`) so that all three tighten together. In the
first benchmarks `etap` was left at 0.2, and the close encounters then set a
floor to the accuracy: cutting `eta` from 0.04 to 0.01 reduced the error only
three times, where it should have been a hundred.

HENDOS is run with the collision check off (`rcoll = 0`), so there are **no
mergers**: kira without stellar radii does not merge stars, and a merger
removes orbital energy from the stars, which would spoil an energy comparison
made from the snapshots. Restart files are off. It uses one thread unless told
otherwise, because kira is a serial code.

## What you get
In the output directory:

| File | What |
|---|---|
| `results.txt`, `results.json` | wall-clock time, largest and final energy error of every run |
| `bench_time_error.png` | wall-clock time against largest energy error, one curve for kira and one for each HENDOS mode |
| `bench_halfmass.png` | half-mass radius against time for every run: the most accurate of each code or mode thick, the others thin |
| `ic.dyn`, `ic.dyn.units.json` | the stars in Starlab format, and the units |
| `kira_eta<..>.dyn`, `.log` | kira's snapshots and log for each run |
| `hendos_<mode>_eta<..>/` | HENDOS parameter file, log (verbose) and snapshots for each run |

## Reading the result
- **Compare at equal accuracy, not equal parameters.** `eta` does not mean the
  same thing in the two codes. On `bench_time_error.png` pick an energy error
  and read off the time for each code: the lower curve is faster at that
  accuracy. That is why several accuracy values are run.
- **Check the physics agrees.** The half-mass radius curves should lie on
  top of each other at first and then drift apart, as any two N-body runs of
  the same stars do. After a cold collapse, or once hard binaries form, the
  drift is chaotic and fast, so compare the *spread* of one code's curves (its
  runs at different `eta`) with the spread of the other's, and the averages
  over seeds - not one curve with one curve. A difference larger than both
  spreads, in every seed, would be worth looking into; a large difference
  from the very start means the two codes were not given the same problem.
- **Check every run reached the end.** The table says so if one did not.
- **Compare the two energy errors of each HENDOS run.** The table gives the
  error measured here from the snapshots and, in the notes, HENDOS's own
  (`own dE/E`). They should be close: HENDOS's own figure includes the
  internal energy of every group and its interaction with its perturbers,
  which the snapshots (all the stars) include too. A Kepler binary ignores
  perturbations below `gopen`, which shows up here as a small difference.
- **Look at what the binary machinery did.** The notes give the number of
  Kepler binaries closed, regularised groups formed and triples frozen. A run
  that is slow with none of these has not found its binaries. A cool fractal
  makes thousands of regularised groups in a few Myr (each close encounter
  is one, briefly), which is as it should be.

## The multiples test: what we want HENDOS for
```
cd HENDOS/benchmark
KIRA=/path/to/kira nohup ./run_benchmarks.sh multiples > multiples.log 2>&1 &
```
The collapse and virialisation of a cool fractal with primordial binaries
and triples, compared with kira over an ensemble. Each member:

- `makeics` makes 570 systems in a box fractal (D = 1.6, R = 1 pc, Q = 0.3,
  masses 0.1-50 Msun; `ics/fractal_mult_1k.nml`), and `addmultiples.py` makes
  45 per cent of them binaries and 15 per cent triples - about 1000 stars -
  with line-by-line ports of the user's `makesimbinary` and `maketriple`
  (the distributions are at the top of `addmultiples.py`), then scales the
  systems' velocities to Q = 0.3 with the companions' mass included. It also
  writes `<ic>.systems` (the system and place of every star) and `<ic>.orbits`
  (the elements drawn).
- HENDOS (direct) and kira run it to 5 Myr, with 40 snapshots each.

**kira cannot do this problem.** In the check on the first member (7 December)
kira at `eta` = 0.1 lost 4 per cent of the cluster's own energy in the first
0.125 Myr - its own energy check in its log agrees - and took 1 h 54 min
(4.7e8 steps), where HENDOS took 2 min with an error of 8e-5. kira treats a
binary as unperturbed only below a perturbation of 1e-7; in the knots of a
cool fractal most primordial binaries are above that, and kira integrates them
orbit by orbit with plain Hermite. So for now the ensemble is run with HENDOS
alone, as a convergence test, and the comparison with another code waits for
NBODY6 (KS and chain regularisation):
```
cd HENDOS/benchmark
nohup ./run_benchmarks.sh multiples_hendos > multiples_hendos.log 2>&1 &
```
(tcsh: `nohup ./run_benchmarks.sh multiples_hendos >& multiples_hendos.log &`).
Pass 1 is HENDOS at `eta` = 0.02 into `results/fractal_mult_1k_s<seed>_hendos/`,
pass 2 at 0.01 into `..._hendos_tight/`; there is no kira and no check.

**PeTar** (Wang et al. 2020: tree, Hermite and slow-down algorithmic
regularisation, SDAR) is the comparison code instead:
```
PETAR=~/petar/bin/petar nohup ./run_benchmarks.sh multiples_petar > multiples_petar.log 2>&1 &
```
(tcsh: `env PETAR=~/petar/bin/petar nohup ./run_benchmarks.sh multiples_petar >& multiples_petar.log &`).
It runs the same members from the same files: pass 1 with the tree step
PeTar chooses itself, into `results/fractal_mult_1k_s<seed>_petar/`; pass 2
with a quarter of that tree step (and its AR integrator tighter, energy error
1e-10), into `..._petar_tight/`; after a check of one output interval against
HENDOS.

Two things about PeTar matter for a fair comparison (found 10 December on
the quick test):
- **Its G.** PeTar's own unit set (`-u 1`: Msun, pc, Myr) has a G 4.3e-5
  smaller than HENDOS's (different constants for the parsec, the year or G).
  The two codes would then integrate slightly different equations, and an
  energy measured with HENDOS's G wanders by 4.3e-5 of every change in the
  potential energy. So PeTar is run with `-u 0 -G` HENDOS's G in
  pc^3/(Msun Myr^2), and the velocities are converted here (1 km/s =
  1.0227121650537 pc/Myr).
- **What sets its accuracy.** Long-range forces come from the tree as kicks
  once per tree step, and the energy wobbles from one tree step to the next by
  an amount set by the tree step. Its energy error on the 1k Plummer spheres
  was 1e-5 whatever `--hermite-eta` (0.2 to 0.05) or the opening angle (0.3 to
  0.05). So the setting scanned is the tree step (`--petar-dtsoft` in
  `bench.py`: `auto`, `auto/4`, or Myr); `quick_petar` scans `auto`, `auto/4` and
  `auto/16`. PeTar's output interval is also made a power of two, as it can
  stop only after whole tree steps.

How the stars are given to PeTar (`run_petar` in `bench.py`): `petar.init` makes
its input from a 7-column file (Msun, pc, pc/Myr). PeTar wants its primordial
binaries as the first 2 n_bin stars, each pair together (`-b n_bin`): the
binaries and the inner pairs of the triples go first and everything else
after; SDAR finds the triples itself. `petar_to_hendos_id.txt` in each run's
directory maps PeTar's ids back to ours, and the snapshots (`data.<n>`) are read
and put back in HENDOS id order, in km/s. PeTar removes no escapers by
default, so every star is kept, as in the other codes.

With kira, `multiples` runs in two passes, so that whatever has finished when
it is stopped is useful:

1. the ensemble: every member (seeds 1-20) with one run of each code, HENDOS
   at `eta` = 0.02 and kira at 0.1, into `results/fractal_mult_1k_s<seed>/`;
2. once pass 1 is finished, the same members with HENDOS at 0.01 and kira at
   0.05, to check that the answers have converged, into
   `results/fractal_mult_1k_s<seed>_tight/`.

Each member is finished before the next is started, and `results/summary.txt`
is rewritten after each. Change the number of members with `SEEDS="1 2 3 ..."`.

Cost: HENDOS took about 22 minutes per Myr at `eta` = 0.02 on one core for a
cluster like this through the collapse, so about 2 hours per member; kira's
cost with primordial multiples has not been measured.

Energy errors. With primordial multiples the total energy is dominated by
the multiples' own binding (50 times the cluster's own energy in a test
cluster), so a relative error of the total flatters both codes. When the
`.systems` file is there `bench.py` gives errors relative to the
**cluster's own energy** - the systems as points: their centre-of-mass
motions and mutual potential - with that of the total in the notes. The
`.systems` file is also used for kira's units: the N-body length unit
G M^2 / 2|W| is taken from the systems, as from the stars it would be set by
the binaries (0.008 pc instead of 0.5 pc).

The comparison of the two ensembles - structure, mass segregation, the
multiples, escapers and energy through the collapse - is done afterwards from
the snapshots, which are all kept (kira's in `kira_eta*.dyn`, HENDOS's in
`hendos_direct_eta*/data/`); bring them back with the `.systems` and
`.orbits` files of the initial conditions (`run/data/bench_fractal_mult_1k_s*`).

**NBODY6 on the multiples** (11 December, the check on seed 1). Two things:

1. Its t = 0 snapshot had 9 of its 332 primordial pairs at another phase of
   the same orbit (energy and angular momentum the same to 1e-12, centre of
   mass the same, or moved on by about 5e-7 N-body time units). NBODY6 writes
   some KS binaries at their own KS time, not the output time. The check now
   accepts such pairs (orbit the same to 1e-9, centre of mass to 1e-6) and
   says how many there were; every other star must still be exact.
2. It lost 1.8e-4 of the total energy (4e-3 of the cluster's own) in the first
   0.125 Myr, against HENDOS's 2e-6 of the total; NBODY6's own check
   (DETOT in its log) agrees with ours to all the digits it prints, so this is
   NBODY6's and not our reading. Its log is busy with chains, chain escapes,
   recoils, a KSRECT warning and floating-point exceptions. `mscan_nbody6`
   changes one setting at a time over that first 0.125 Myr: ETAI 0.005 and
   0.0025, ETAU 0.05, no slow-down, Aarseth's GMIN 1e-6, no triple, quad,
   chain or merger search (`KZ(15)=0`), and all the accuracy settings at once.

   Result (seed 1, the first 0.125 Myr; errors relative to the cluster's own
   energy, HENDOS about 5e-5):

   | NBODY6 run | error | wall time |
   |---|---|---|
   | ETAI 0.01 (the defaults) | 4.3e-3 | 46 s |
   | ETAI 0.005 | 5.1e-3 | 69 s |
   | ETAI 0.0025 | 2.2e-4 | 83 s |
   | ETAU 0.05 | 2.1e-2 | 97 s |
   | no slow-down | 5.2e-2 | 83 s |
   | GMIN 1e-6 (Aarseth's) | 2.1e-1 | 26 s |
   | `KZ(15)=0` | 4.3e-3, identical to the defaults | 45 s |
   | ETAI 0.005, ETAU 0.05, no slow-down | 1.7e-2 | 186 s |

   The error does not fall steadily with any setting: it is set by a few
   close encounters going well or badly, so one seed can mislead. GMIN 1e-9
   matters most (Aarseth's 1e-6 is fifty times worse); more KS accuracy and no
   slow-down made it worse here, which I cannot explain from outside NBODY6.
   `KZ(15)=0` changed nothing at all (chains still come in through `KZ(30)`).
   So `multiples_nbody6` runs ETAI 0.01 and 0.0025 with the defaults.

## A fortnight unattended: `christmas.sh`
Every set above runs one run after another on one core. `christmas.sh` runs
a whole list of them, several at once (`NJOBS`, standard 4: one core each),
most important first, for as long as they take, without anyone watching. It
was written for the Christmas break of 2026. In tcsh:
```
cd HENDOS/benchmark
nohup ./christmas.sh >& christmas.log &
cat results/christmas/status.txt          every job: waiting, running, done, failed, timeout
cat results/christmas/driver.log          what happened, and when
```
What it does, in order:
1. builds the code once, makes every test's initial conditions, and runs
   each other code's check once. A code that cannot be found, does not run,
   or whose units or snapshots are wrong loses its jobs; one that fails the
   check only on accuracy is written in the log as a WARNING and its jobs
   still run (an inaccurate code is a result, not a fault);
2. works down its job list (`jobs_list` at the top of the script; or
   `JOBSFILE=file` of lines `set test seed hours`), one call of
   `run_benchmarks.sh` per test and seed, `NJOBS` at a time;
3. kills a job that runs longer than its limit (the last number of its
   line), so a stuck run cannot hold a core for a fortnight, and marks it
   `timeout` (not tried again unless `TRYTIMEOUTS=1`).

The list (December 2026), most important first:
- `quick_petar`: PeTar's tree step on the quick Plummer spheres (minutes);
- seed by seed, 1-20: `multiples_nbody6` (the rest of it),
  `multiples_hendos_gg` at eta 0.02 (HENDOS with GGMERGE, into new
  directories, `_hendos_gg`), `multiples_petar` with PeTar's own tree step;
- then the tight settings: HENDOS at eta 0.01, PeTar at a quarter of the
  tree step;
- the multiples cluster with twice and four times as many systems
  (`mult2k_*`, 10 seeds; `mult4k_*`, 5 seeds; HENDOS with neighbours,
  PeTar), from `ics/fractal_mult_2k.nml` and `_4k.nml` (same radius, so
  denser);
- `long_hendos`: the 1k multiples to 10 Myr (10 seeds).

It can be stopped and started again: the same command carries on, and
nothing finished is run again (a run stopped part way starts again). It does
not restart itself after a reboot. Only one copy runs at once.

If the older `multiples_nbody6` (started by hand, in the old copy of HENDOS,
`OLD`, standard `/local/spg/backed_up_on_astro3/hendos/HENDOS`) is still
running, `christmas.sh` leaves it alone, uses one core fewer, starts no
NBODY6 multiples jobs until it has stopped, and then takes in its finished
results and the initial conditions they used (only those of the 1k multiples
of NBODY6 and of the older HENDOS, and never over anything already there), so
nothing is run twice and every code has the same stars.

Settings: `NJOBS`, `PETAR` and `NBODY6` (standard: the paths on the Sheffield
machine), `OLD`, `NICE` (10), `MAKE=0` (use the executables already built),
`JOBSFILE`, `POLL` (seconds between looks, 60), `TRYTIMEOUTS`. With several
runs at once each is a little slower than alone (shared memory and caches):
the same for every code, so comparisons stand, but quote absolute times from
these runs with care.

`run_benchmarks.sh` has three settings for it, usable by hand too:
`ONLY=ics` (stop after the initial conditions), `ONLY=check` (stop after
the check), `CHECK=0` (no check), and `TESTNO=n` (only the n-th test of
the set). Each set's check now goes in `results/check_<set>`.

## Initial conditions that fail
A fractal fails for about one seed in ten at `fdim` = 1.6: too few stars are
left once the sphere is cut out (see `src/ics/FRACTAL_README.md`).
`run_benchmarks.sh` then tries `makeics` again with its seed + 1000, + 2000,
... (`ICTRIES`, default 5), and says so; the seed used is in
`results/ics_<name>_s<seed>.seed`. Every code reads the same file, so all get
the same stars, and `addmultiples.py` always uses the test's own seed. The
generator itself is not changed, so the seeds that worked before give the same
stars as before.

## NBODY6

Classic NBODY6 (Aarseth 1999, 2003; the version in `nbody6.tar.gz`, not
NBODY6++, whose README says it is inefficient below about 50k-100k stars).
It is the code closest to HENDOS: Hermite with block steps, the Ahmad-Cohen
neighbour scheme, KS regularisation of binaries, chain regularisation of
small groups and stable hierarchies merged. So it is the natural yardstick
for HENDOS's neighbour mode and its groups.

**First make a patched copy and build it** (your own NBODY6 is not touched;
tcsh):
```
set D = /local/spg/backed_up_on_astro3
cd $D/hendos/HENDOS/benchmark
python3 nbody6_patch.py $D/nbody6 $D/nbody6_bench
cd $D/nbody6_bench/Ncode
make >&! make.log
```
NBODY6's snapshot file OUT3 is single precision, which knows a position of
1 pc only to about 1e-7 pc - a 10 au binary's separation (5e-5 pc) would then
be wrong by a few parts in a thousand, and its binding energy with it. The
patch makes OUT3's arrays double precision and writes every star, with all KS
pairs, hierarchies and chain members resolved, to a text file OUT3D at full
precision (N-body units), the chain members again under their own names.
Only `output.f` and `Nchain/chdata.f` change; the script stops without doing
anything if they are not as expected.

Then
```
env NBODY6=$D/nbody6_bench/Ncode/nbody6 ./run_benchmarks.sh quick_nbody6
env NBODY6=$D/nbody6_bench/Ncode/nbody6 nohup ./run_benchmarks.sh multiples_nbody6 >& multiples_nbody6.log &
```
`quick_nbody6` scans ETAI = 0.04, 0.02, 0.01 on the 1k Plummer spheres;
`multiples_nbody6` runs the multiples members at ETAI = 0.02 and 0.01, into
`results/fractal_mult_1k_s<seed>_nbody6/`, after the check of one output
interval against HENDOS.

How the stars are given to NBODY6 (`run_nbody6` in `bench.py`):
- **Unscaled** (`KZ(22) = 3`): the stars are written to `fort.10` already in
  N-body units (G = 1, total mass 1), so NBODY6 does not rescale them to its
  standard energy. The length unit is near the virial radius of the systems
  as points, nudged so that the time unit is a power of two in Myr (then a
  power-of-two output interval in Myr is one in N-body units, and the output
  times are hit exactly). The centre of mass is put at rest at the origin and
  put back on reading. `units.json` in the run directory has the units.
- **Primordial binaries**: as for PeTar, the binaries and the inner pairs of
  the triples go first (`NBIN0` pairs, `KZ(8) = 2`: in the data, no
  `BINPOP`); NBODY6 regularises those closer than RMIN at the start and
  finds the rest, and the triples, itself.
- **Accuracy**: ETAI is the setting scanned (`--eta-nbody6`, at most 0.08);
  ETAR = ETAI/2 (`--nbody6-etar`, a multiple), ETAU = 0.2 (`--nbody6-etau`),
  GMIN = 1e-9 (`--nbody6-gmin`; see "NBODY6's energy floor").
  The energy tolerance QE is 1, so NBODY6 never halts or changes its etas
  (`KZ(17) = 0`); its errors are measured here, from the snapshots, as for
  the others.
- **The rest**: no tidal field, no stellar evolution, no escaper removal, no
  c.m. correction, no growing output intervals; triples, quads, chains and
  mergers on (`KZ(15) = 2`, `KZ(30) = 1`), slow-down of KS binaries
  (`KZ(26) = 2`) and RMIN, DTMIN updated (`KZ(16) = 1`) as in Aarseth's
  standard input. All the options are in `nbody6_input` in `bench.py`, at its
  `>>> CHANGE HERE`; `nbody6.inp` in each run directory is the input used.
- **Output times**: an output made at an energy adjustment has its stars
  predicted to the adjustment time, but NBODY6's TTOT can still be the later
  block time (found 10 December: the first real check read 0.0626221 for
  0.0625 Myr, while the positions agreed with HENDOS at 0.0625 to 1e-9).
  So a time within 1% of a whole number of output intervals is put on it
  (the check says how many), and the patch now writes TIME + TOFF.
- `nbody6_to_hendos_id.txt` maps NBODY6's names back to ours. A snapshot in
  which not every star is found once is skipped and counted (the table says
  so).

**NBODY6's energy floor** (`quick_nbody6`, 10 December): at its standard
settings NBODY6 is 3-6 times faster than HENDOS on the 1k Plummer spheres,
but its error stops at about 1.3e-6 over 2 Myr however small ETAI (0.04:
6e-6 to 1.5e-5; 0.02 and 0.01: 1.3e-6 to 3e-6), where HENDOS reaches 1e-9.
NBODY6's own running total of its energy error (ERRTOT in its log) agrees
with ours, so the floor is NBODY6's and not our reading of it; and its
error per interval is already 1e-7 before any KS binary exists, so it is
not the KS binaries. `scan_nbody6` changes one setting at a time (ETAI
0.005, ETAR = ETAI/2, ETAU 0.05, no slow-down, no force-polynomial
corrections, NNBMAX 200 and 640 with no neighbour control) to find what sets
it; `--nbody6-kz j=value` and `--nbody6-nnbmax` change any option by hand.
The scan (seed 1, ETAI 0.01, 2 Myr): **ETAR is what sets it.** ETAR = ETAI/2
took the error from 1.4e-6 to 1.0e-7 (1.9 s); ETAU 0.05, no slow-down and
no force-polynomial corrections changed nothing; NNBMAX 200 or 640 helped a
little (5e-7); ETAI 0.005 with ETAR = ETAI gave 3.4e-7. Aarseth's standard
input has ETAR = ETAI/2 (0.02, 0.01), which we did not copy. `etar_nbody6`
runs ETAI 0.02, 0.01, 0.005 with ETAR = ETAI/2, /4 and /8, so NBODY6's
best time at each accuracy can be set against HENDOS's.
Result (seeds 1-3): ETAR below ETAI/2 does not help much. Every
combination stays at 1e-7 to 1.5e-6, worst on seed 3 (the sphere with the
most close pairs: HENDOS regularised 6-9 there, 0-1 on the others); the best
runs reach 1e-7 in 1.9-3.4 s, where HENDOS neighbours reach 1e-7 in 3 s and
2e-9 to 1e-8 in 6-7.5 s. So a second floor, set by something else: the
table now shows NBODY6's own running energy error (from its log) beside
ours, `--nbody6-gmin` sets GMIN, and `floor_nbody6` changes the KS settings
one at a time (ETAU 0.05, no slow-down, GMIN 1e-9, all three, NNBMAX 200).

Result (11 December, ETAI 0.01, ETAR/4, seeds 1-3): NBODY6's own running
error (from its log) agrees with ours to 10%, so the floor is NBODY6's.
ETAU 0.05 and no slow-down changed nothing; NNBMAX 200 made seed 3 worse
(1.2e-6). **GMIN 1e-9** (unperturbed KS treatment only below 1e-9, not 1e-6)
helped: 3.4e-7, 2.0e-7, 6.7e-7 became 1.2e-7, 2.0e-7, 1.9e-7, at no cost
(2.5 s). That is as far as NBODY6's settings go: **its practical limit on
these spheres is about 1e-7 to 2e-7 over 2 Myr, in 2-2.5 s**; HENDOS
neighbours reaches 1e-7 in about 3 s and 2e-9 to 1e-8 in 6-7.5 s.

So the defaults are now ETAR = ETAI/2 (Aarseth's standard input; the first
runs had ETAR = ETAI, my mistake, which gave 1.4e-6) and GMIN 1e-9; ETAU
stays 0.2. ETAR/2 with GMIN 1e-9 together is first run by `quick_nbody6`.

The first check with the real NBODY6 (10 December, 1k Plummer): the first
snapshot gives back the initial conditions to 1e-15, energy error 4e-8 over
one interval, positions agree with HENDOS to 1e-9 of the rms radius.

## A fair set of tests
- An equal-mass Plummer sphere (`imf = 'equal'`) at N = 1000, 4000 and 16000
  with `--modes direct neighbours`: no binaries to speak of, so this compares
  the basic integrators, and shows where the neighbour scheme starts to pay.
- The same with the standard mass function.
- A cool fractal (`distribution = 'fractal'`, `qvir = 0.3`), which forms
  binaries and multiples quickly, with `--modes direct nofew nobin`: this
  tests how each code copes with them, and shows what the binary treatment
  and regularisation in HENDOS are worth.
- A cool fractal with primordial binaries and triples (`multiples`, above):
  the case the regularised groups and frozen triples were written for, and
  what HENDOS is for.
- For HENDOS also try `--threads` equal to your number of cores, and
  `--modes tree` at large N, noting that neither is like for like with serial
  kira.

Run each test a few times with different seeds: single runs vary.

## The converter on its own
```
python starlabio.py <HENDOS file> <dyn file>
```
writes the dyn file and `<dyn file>.units.json`. In a script:
```python
from starlabio import hendos_to_dyn, read_dyn, Units
units, snap = hendos_to_dyn('data/plum1k.dat', 'plum1k.dyn')
out = [s.to_physical(units) for s in read_dyn('kira_output.dyn')]
```
`read_dyn` returns single stars in the frame of the whole system even where
kira has written binaries and multiples as nested groups.
