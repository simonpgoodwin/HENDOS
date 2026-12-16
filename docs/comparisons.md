# HENDOS against other codes - what we know so far

*Last updated 16 December 2026. Kept up to date as the
benchmarks come in: each update changes the text, and adds a line to the
history at the end.*

All the comparisons use energy conservation as the measure of accuracy.
That is necessary but not sufficient (see "What we don't know yet"). The
details of how each benchmark is run are in `benchmark/README.md`.

## The short version
- **Plummer spheres (the easy case):** HENDOS is about 4 times faster than
  kira at the same accuracy. NBODY6 is a little faster at loose accuracy,
  but it stops at about 1e-7, while HENDOS goes on to 1e-9.
- **Cool fractals with primordial multiples (the case we care about):**
  HENDOS is the only code we have tested that keeps the error below 1e-4
  of the cluster's own energy. It is 1-3 orders of magnitude better than
  NBODY6, at 2-3 times NBODY6's cost.
- **PeTar** hasn't had a fair go yet.

## Plummer spheres

### kira (Starlab)
Results are at equal energy error, with HENDOS using neighbours at eta 0.01
(0.02 at 16k) and kira at eta 0.05:

| Stars | HENDOS | kira |
|---|---|---|
| 1k | 28 s | 106 s |
| 4k | 380 s | 1650 s |
| 16k | 47 min for 3.1e-9 | 5.3 h for 6.2e-9 |

Direct summation at 16k converges to 3e-10 (eta 0.01, 4.5 h). (7 December.)

### NBODY6 (classic, patched for full-precision snapshots)
These are for 1k stars over 2 Myr:
- **NBODY6:** about 1e-7 at best, in 2-2.5 s.
- **HENDOS with neighbours:** about 1e-7 in 3 s, and 2e-9 to 1e-8 in
  6-7.5 s.

NBODY6's floor is set by its regular-force accuracy and its KS settings:
- 1.4e-6 as first run, with ETAR = ETAI, which was my mistake;
- 1-2e-7 with ETAR = ETAI/2 and GMIN = 1e-9 (Aarseth's 1e-6 is worse).

Nothing else we tried lowered it: ETAU, slow-down, KZ(38) and more
neighbours, NNBMAX 200 being worse. NBODY6's own energy check agrees with
ours, and at the start of a run the two codes' positions agree to 1e-9.
(10-11 December.)

### PeTar
- PeTar sits at about 1e-5 whatever its Hermite eta, so its tree forces set
  its accuracy here. The opening angle made no difference.
- Positions agree with HENDOS to about 1.5e-7.
- PeTar's default units have G 4.3e-5 below HENDOS's. It is now run with
  HENDOS's G (`-u 0 -G`).
- **Not yet run:** the scan of its tree step (`quick_petar`: auto, auto/4,
  auto/16). (10 December.)

## Cool fractals
### Without primordial multiples
| Code | Error | Note |
|---|---|---|
| HENDOS | 1e-6 to 2.3e-5 | every mode, every eta |
| kira | 1e-4 to 1.4e-2 | two runs stopped early |

(4 and 7 December.)

### With primordial binaries and triples (the `multiples` sets)
The test cluster is a fractal of 1000 stars (dimension 1.6, virial ratio
0.3) with primordial binaries and triples. The errors here are relative to
the **cluster's own energy**, with each multiple counted as a point mass;
otherwise the hard binaries' binding energies hide everything.

**Over 0.125 Myr, seed 1:**

| Code and settings | Cluster-relative error | Time |
|---|---|---|
| kira | 4e-2 | 1 h 54 min |
| NBODY6, standard settings (ETAI 0.01) | 4.3e-3 | 46 s |
| NBODY6, ETAI 0.0025 (its best) | 2.2e-4 | 83 s |
| HENDOS, before GGMERGE | 4.6e-5 | 133 s |
| HENDOS, 95e61d3 (GGMERGE 0.1) | about 8e-6 | 131 s |

What else NBODY6 did on this interval:
- ETAI 0.005 gave 5.1e-3.
- ETAU 0.05 gave 2.1e-2.
- No slow-down gave 5.2e-2.
- GMIN 1e-6 gave 2.1e-1.
- All the accuracy settings together gave 1.7e-2.
- KZ(15)=0 made no difference.

Its error does not fall steadily with any setting: it is dominated by a few
bad events. (11 December.)

Before GGMERGE, HENDOS's other seeds were at 1e-5 to 1e-4 over the same
interval. On seed 1, 94% of its error came from a single merger of two
regularised groups: hard binaries of 89 and 25 Msun, which had met as point
masses. GGMERGE now merges such groups earlier (see
`regularisation_log.md`, 14 December). (14 December.)

**Over 5 Myr, NBODY6 (maximum cluster-relative error; seeds 1-8 of 19 done
on 14 December):**

| Seed | ETAI 0.01 | ETAI 0.0025 |
|---|---|---|
| 1 | 0.87 | 0.18 |
| 2 | 6.8 | 0.16 |
| 3 | 1.65 | 0.24 |
| 4 | 6.6e-3 | 17.9 |
| 5 | 0.15 | 0.36 |
| 6 | 85 | 0.14 |
| 7 | 8.5 (6.7e-3 at the end) | 0.14 |
| 8 | 1.1e-2 | 0.16 |

Wall times were 500-5300 s per run. **Seed 9 stalled**: by 16 December its
log had not changed for several days (which ETAI, and at what time, still to
be seen). Seeds 9-20 are rerun over Christmas with a 12-hour limit per seed,
so a seed that hangs again is recorded as a timeout. NBODY6's own energy check agrees, so
these errors are not an artefact of how we read its output.

Is that a fair fight? Probably not entirely. NBODY6 was built for
Plummer-like clusters, and a fractal whose fragments are all collapsing at
once, full of hard binaries, may be well outside what it was tuned for. But
we have scanned ETAI, ETAR, ETAU, GMIN, slow-down and KZ(15), which is a
fair go.

**HENDOS over 5 Myr: not yet available** (`multiples_hendos`, to be run
with 95e61d3).

## Running over Christmas (from about 19 December)
`benchmark/christmas.sh` runs, four at a time for about a fortnight, most
important first (see `benchmark/README.md`):
1. the PeTar tree-step scan on the Plummer spheres;
2. the 1k multiples, seeds 1-20, at the loose settings of each code: the
   rest of `multiples_nbody6`, HENDOS with GGMERGE at eta 0.02
   (`_hendos_gg`) and PeTar with its own tree step;
3. the same at tight settings: HENDOS at eta 0.01, PeTar at a quarter of the
   tree step;
4. the multiples cluster at 2k (10 seeds) and 4k (5 seeds) stars, HENDOS
   with neighbours and PeTar;
5. the 1k multiples to 10 Myr, HENDOS, 10 seeds.

My rough guess at the total is 800 core-hours against the 1300 or so
available. That is very rough, because PeTar's cost on this problem is
unknown, so 4 and 5 may not finish. Items 1-3 cover gaps 1-3 below.

## What we don't know yet
1. **HENDOS over 5 Myr on the multiples.** We have no numbers to put
   beside NBODY6's table, and none since GGMERGE. This is the biggest gap.
2. **PeTar:** the tree-step scan, then `multiples_petar`. As the modern,
   regularised, maintained code, it is the comparison referees will ask
   about.
3. **Seed 12** of the multiples (its initial conditions failed; now retried
   automatically), for both NBODY6 and HENDOS.
4. **Do the outcomes agree?** Binary fraction, multiplicity, Q and
   Lambda_MSR at 5 Myr should agree between codes to within the scatter
   between seeds. HENDOS's statistics converge between its standard and
   tight settings (1 and 3 December), but they have not yet been compared
   with another code's.
5. **Larger N.** Only Plummer spheres have been compared above 1k stars
   (kira, 4k and 16k). With the tree at 16k, HENDOS makes 900-2000 groups,
   against 9-27 with direct summation or neighbours (unexplained; see
   `TODO.md`).

## Working conclusion
For a few thousand stars in a cool, clumpy cluster with primordial
multiples, HENDOS is the only code tested so far that keeps the energy to
better than 1e-4 of the cluster's. On Plummer spheres it is comparable to
the established codes: faster than kira, and slower than NBODY6 at loose
accuracy, but able to go much further. Items 1 and 4 above would turn this
into a claim we could put in a paper.

## History of this document
- 16 December 2026: what runs over Christmas added; NBODY6 seed 9 stalled.
- 14 December 2026: written, from the benchmarks of 27 November to
  14 December (kira, NBODY6 Plummer and multiples seeds 1-8, PeTar quick
  set, HENDOS seed 1 with GGMERGE).
