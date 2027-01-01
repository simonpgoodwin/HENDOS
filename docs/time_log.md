# HENDOS - time log

How much time has gone into HENDOS: yours in the chats, and mine (Claude's)
writing and testing the code. Started on 26 November 2026, at your request.
The partner SPH code, SAUCE (first called GRAVY), has its own log,
`SAUCE/docs/time_log.md` (only its chat writes there, only this chat here);
the two are to be added together later.

## How it's kept
From now on, in every HENDOS session I note:
- the time each of your messages arrives (its timestamp), and
- when I start and finish working on it (from the clock, at the start and
  end of each piece of work).

Each session gets a line in the table below.

Two cautions about what the numbers mean:
- **"Claude working"** is wall-clock time from starting a request to
  finishing it, including waiting for test runs. It is not time in the
  sense of a person's hours: much of it is the computer running
  simulations.
- **"Your time"** I can't measure. I see when your messages arrive, not how
  long you spent reading my replies or thinking before writing. The table
  gives the span from your first to your last message in a session, which
  is only a rough guide. If you tell me how long a session took you, I'll
  put that in instead.

## Before 26 November: what the records show
Nothing measured durations before now. Neither chat keeps timestamps for
most messages, so for the past I can give only the days on which work was
done, and, from the git commits, a *lower bound* on how long I was
working on some of those days. The span from first to last commit of the
day is a lower bound, because work starts before the first commit. Your
time on these days is unknown.

| Dates | Chat | What was done | Claude working (lower bound, from commits) |
|---|---|---|---|
| to 9 Nov | 1st chat ("Fortran Hermite code optimization") | Fortran code from your hermite.f90: block steps, physical units, namelist, Galactic tide, output, OpenMP, Kepler binaries, collisions, tree | not recorded |
| 10 Nov | this chat | project set up; IC generator, docs (project files dated 10 Nov) | not recorded |
| 11 Nov | this chat | first commit to GitHub (17:42) | - |
| 12 Nov | this chat | 6 commits, 09:08-09:57 and 20:11 | 0.8 h |
| 13 Nov | this chat | 9 commits, 12:04-15:28 | 3.4 h |
| 15 Nov | this chat | 2 commits, 19:45-19:46 | - |
| 16 Nov | this chat | 2 commits, 10:21-10:27 (C version, Fortran archived) | 0.1 h |
| 17 Nov | this chat | tree in the C code (14:10) | - |
| 18 Nov | this chat | kira benchmark set up (09:04) | - |
| 23-24 Nov | this chat | benchmark fixes, etap = 0.1 (23 Nov 10:12); regularised groups, `src/ar.c`, finished 24 Nov 09:22 | 23.2 h span between those commits, mostly simulation and test runs |
| 24 Nov | this chat | you asked me to pause (09:25); log written and pushed by about 09:30 | about 5 min after your message |
| 26 Nov | this chat | your messages 09:34 and 09:35; kira benchmark prepared and fixed, tarball sent about 09:46 | about 11 min |

### Best guesses (you asked for these, as neither of us can remember)
These are guesses, not measurements, so treat them as order-of-magnitude
figures (good to a factor of two or so, I'd say).

How I made them:
- **Your time:** about 15 to 20 minutes for each request you made. That
  covers writing it, reading my reply, and looking at what came back:
  code, plots or a tarball. Running things on your own machine, such as
  the kira benchmarks, isn't counted.
- **My time:** from how much was built and tested in each stretch, checked
  against the commit times where there are any. Most of it is test and
  simulation runs, not writing.

| Stretch | What | Your requests (roughly) | Your time (guess) | Claude working (guess) |
|---|---|---|---|---|
| to 9 Nov | 1st chat: the Fortran code | 15 | 4 h | 12 h |
| 10-13 Nov | IC generator, analysis tools, neighbour scheme, mergers, restarts, ensembles, tests, kira benchmark scripts | 20 | 5 h | 20 h |
| 15-18 Nov | C version, eta = 0.01, Fortran archived, tree in C, benchmark tarball | 7 | 2 h | 12 h |
| 18-23 Nov | your first kira benchmarks, and going through the results | 4 | 1 h | 2 h |
| 23-24 Nov | benchmark fixes, etap, regularised groups | 2 | 0.5 h | 20 h |
| 24 and 26 Nov | pause log, what next, benchmark prepared, this log | 5 | 0.5 h | 0.5 h |
| **Total to 26 Nov** | | **about 50** | **about 13 h** (perhaps 8-20) | **about 65 h** (perhaps 45-90) |

To put the 65 hours in context: they are wall-clock hours, and most of them
the machine was running simulations and test suites, not "writing" in any
human sense.

## Sessions from 26 November on
| Date | Your messages (first-last) | Claude working | What was done |
|---|---|---|---|
| 26 Nov | 16:39-16:42 | 16:39-16:44 | set up this log, with best guesses for the past |
| 27 Nov | 08:08 | 08:08-08:09 | how to send the benchmark results |
| 27 Nov | 08:13 | 08:13-08:40 | benchmark results analysed; Plummer energy floor traced to a wide binary flickering in and out of regularisation, and fixed (2e-7 -> 5e-8) |
| 27 Nov | 09:01-10:24 | 09:01-12:42 | neighbour scheme in fractal sub-clumps: clumps fine, but a list bookkeeping bug (stars felt group members twice) found and fixed; NACMIN 200; a wider group-group test tried and taken out (mostly test runs) |
| 27 Nov | 12:48 | 12:48-22:29 | multiples and sub-groups in clumpy clusters: five faults in the group logic found and fixed (group-group tests across blocks and against every group, wider group gives way, merging threshold for groups, growable perturber lists, no interpolated groups taken in); nine-seed tests; parked group growing (mostly test runs, about 10 h) |
| 27 Nov | 22:32 | 22:32-22:34 | new tarball for the benchmark |
| 1 Dec | 09:57-09:59 | 09:57-13:31 | tests of cool fractals with primordial binaries and triples: crash found and fixed (NaN from zero-length dense-output interval); convergence of outcome statistics (standard vs tight, 6 clusters); binary-single scattering against an independent integrator; Kepler thresholds lowered to 1e-7/1e-6 (mostly test runs) |
| 3 Dec | 08:25 | 08:25-08:27 | new tarball for the benchmark (789ee84) |
| 3 Dec | 09:08 | 09:08-09:14 | Allison & Goodwin multiple-system finder ported into the analysis tools and checked against a literal transliteration; standard vs tight convergence rechecked with it (converged); log addenda |
| 3 Dec | 09:11 | 09:11-09:15 | Fortran subroutines for Q (Cartwright & Whitworth) and Lambda_MSR (Allison et al. 2009), with a shared Prim MST; checked by transliteration against scipy (no Fortran compiler here) |
| 3 Dec | 09:24 | 09:24-09:28 | makesimbinary added to the user's makebinary.f90 (random phase, isotropic orientation, c.o.m. frame, pc and km/s); checked by transliteration; Kepler-loop and orientation problems in the existing routines found and reported |
| 3 Dec | 09:28 | 09:28-09:30 | maketriple and drawval added to makebinary.f90 (four element distributions, outer pericentre >= fstab x inner apocentre, two rejection modes); checked by transliteration |
| 3 Dec | 09:39 | 09:39-09:41 | note added (ICS README, memory) to go through the IC generator carefully for fine user control when we get to it |
| 3 Dec | 09:39 | 09:41-09:43 | Kepler loop fixed in makeobsbinary and getskysep (ABS, start at pi for e > 0.8, iteration cap, 1e-12); checked by transliteration |
| 3 Dec | 09:41 | 09:41-09:44 | all problems in makebinary.f90 fixed: routines rebuilt on one orbit routine (orbitrel); a fourth fault found (getskysep projected with sin i for cos i: sky separations 15% too large); checked by transliteration |
| 4 Dec | 09:09-09:14 | 09:09-09:15 | rankstat.f90 ported into the analysis tools (rank-sum test, permutation p, bootstrap, global test; local surface density; r_Sigma quantity), checked against scipy and null tests; rankstat.tex deleted at the user's request; commands to send the short/medium benchmark results |
| 4 Dec | 09:20-09:53 | 09:15-10:05 | short/medium kira benchmark results analysed; neighbour-scheme energy jumps reproduced, traced to the regular-force correction after a long regular step in a close fly-by, and fixed (ACRATIO); Anders et al. 2009 read for benchmark ideas; new tarball |
| 4 Dec | 10:09-10:11 | 10:11-10:33 | multiples benchmark built: addmultiples.py (ports of makesimbinary/maketriple), systems file for kira units and cluster-relative energy errors, two-pass restartable ensemble driver; tested with a fake makeics and kira; HENDOS timed at ~22 min/Myr; tarball for the weekend |
| 7 Dec | 09:37 | 09:37-09:40 | benchmark run killed by accident: driver made to carry on where it stopped for every set (REDO=1 to rerun); how to restart |
| 7 Dec | 09:42 | 09:42-09:46 | big-set results read (neighbour fix confirmed, 16k results, tree group count flagged); advice on what to run next |
| 7 Dec | 12:04-12:06 | 12:06-12:15 | multiples check failure diagnosed: kira itself loses 4% of the cluster's energy in 0.125 Myr (its own energy check agrees with ours) and took 1 h 54 min against HENDOS's 2 min; reader and units cleared |
| 7 Dec | 12:09 | 12:10-12:16 | multiples_hendos set added (HENDOS-only convergence ensemble, no kira, no check), tested end to end; user to get a new NBODY6 for the comparison |
| 9 Dec | 08:53-09:05 | 08:53-09:08 | PeTar install helped through (tcsh rehash, failed first install); PeTar added to the benchmark (multiples_petar set: converter with primordial pairs first, id map, snapshot reader, check), tested with stand-in PeTar programs; tarball |
| 9 Dec | 12:11 | 12:11-12:16 | 'benchmarking against kira': only the messages said kira (PeTar is what runs, re-tested); messages fixed |
| 9 Dec | 12:14-12:15 | 12:16-12:22 | the user had run the quick (kira) set; quick_petar set added (Plummer 1k, HENDOS against PeTar), tested with stand-ins |
| 9 Dec | 12:17 | 12:17-12:18 | tarball of the whole of HENDOS (17cb8d7) for a reinstall |
| 9 Dec | 12:33 | 12:33-12:37 | benchmark README rewritten to lead with PeTar; clearer 'cannot find PeTar' message (broken link after a move?) |
| 10 Dec | 08:11-08:20 | 08:11-08:21 | PeTar install from scratch (tcsh steps, in /local/spg/backed_up_on_astro3); full HENDOS tarball (faa93a3) |
| 10 Dec | 08:23 | 08:23-08:27 | quick_petar crash: the reader took PeTar's data.group.0/data.esc.0 for snapshots; fixed and tested with them present |
| 10 Dec | 08:25 | 08:25-08:31 | PeTar check: stopped at 0.0977 not 0.1 Myr (its tree step is a power of two); PeTar output intervals made powers of two; tested |
| 10 Dec | 08:27 | 08:27-08:33 | bench_kira.py renamed bench.py, references updated; full tarball |
| 10 Dec | 08:29-08:41 | 08:41-08:45 | PeTar stellar evolution question (BSE, Banerjee et al. 2020 update; off in our build); quick_petar results: PeTar 1e-5 whatever --hermite-eta (tree-limited), positions agree to 1.5e-7; plan a scan of PeTar's tree settings |
| 10 Dec | 09:00-09:01 | 09:00-09:06 | opening angle made no difference; PeTar's files examined: its unit set has G 4.3e-5 below HENDOS's, and its energy wobbles with the tree step; PeTar now run with HENDOS's G (-u 0 -G) and its tree step scanned (auto, auto/4, auto/16); tested with a new stand-in; tarball (183678a) |
| 10 Dec | 09:12-09:14 | 09:14-09:34 | NBODY6 chosen over NBODY6++ (classic, closest to HENDOS); its source read (input, data, scale, start, output, adjust, check); nbody6_patch.py (full-precision OUT3D snapshots), --nbody6 in bench.py (unscaled KZ(22)=3 input, power-of-two time unit, pairs first), quick_nbody6 and multiples_nbody6 sets, READMEs; tested with a stand-in; tarball (c4e49c7) |
| 10 Dec | 09:44-09:50 | 09:44-09:53 | NBODY6 setup: tarball was in Downloads; make.log shows an unpatched output.f was built; nbody6_patch.py now checks before copying and after patching |
| 10 Dec | 09:54-09:56 | 09:54-09:58 | NBODY6 not built: tcsh noclobber - an old make.log copied into the patched tree made 'make >& make.log' refuse to run (and the make.log sent earlier was the old one); patch script no longer copies make.log |
| 10 Dec | 13:16 | 13:16-13:18 | first real NBODY6 check: ICs back to 1e-15, energy 4e-8, positions agree with HENDOS to 1e-9; only failure a time label (TTOT is the block time when ADJUST sets TIME back to TADJ); reader puts times on the output interval, patch writes TIME + TOFF |
| 10 Dec | 13:23 | 13:23-13:26 | quick_nbody6 results: NBODY6 3-6x faster than HENDOS but its energy error stops at about 1.3e-6 whatever ETAI (HENDOS 1e-9); asked for NBODY6's own log to tell whether the floor is in NBODY6 or in our measurement of its KS pairs |
| 10 Dec | 13:25 | 13:25-13:36 | NBODY6 logs read: its own ERRTOT agrees with our errors (floor is NBODY6's, not our reading), and it is there before any KS binary; --nbody6-kz, --nbody6-nnbmax and a scan_nbody6 set (one setting at a time) added, tested with the stand-in |
| 10 Dec | 13:30 | 13:30-13:34 | scan_nbody6 read: ETAR sets NBODY6's floor (ETAR=ETAI/2: 1.4e-6 -> 1e-7; ETAU, slow-down, KZ38 no effect; more neighbours a little); etar_nbody6 set added |
| 10 Dec | 14:02 | 14:02-14:10 | etar_nbody6 read: ETAR below ETAI/2 barely helps, NBODY6 stays at 1e-7 to 1.5e-6 (worst on the sphere with most close pairs); NBODY6's own running error now read from its log into the table; --nbody6-gmin; floor_nbody6 set (KS settings) |
| 11 Dec | 09:16 | 09:16-09:20 | floor_nbody6 read: NBODY6's own error agrees with ours; ETAU, slow-down no effect, NNBMAX 200 worse, GMIN 1e-9 helps (to 1-2e-7); NBODY6's practical limit about 1e-7 in 2-2.5 s against HENDOS 1e-7 in 3 s, 1e-9 to 1e-8 in 6-7.5 s; defaults now ETAR = ETAI/2 and GMIN 1e-9 |
| 11 Dec | 09:46 | 09:46-09:48 | told that the GRAVY chat also writes to this log: log re-read from the project and merged (GRAVY section kept) before writing; will re-read before every write from now on |
| 11 Dec | 09:47 | 09:47-09:50 | GRAVY rows moved to GRAVY/docs/time_log.md of their own, at the user's request (to be added together later) |
| 11 Dec | 09:49 | 09:49-09:52 | multiples_nbody6 started; seed 12's ICs failed: the fractal left fewer than 570 stars in the sphere (the documented one-seed-in-ten failure at fdim 1.6, coresize 0), so 19 members |
| 11 Dec | 09:50 | 09:50-09:55 | run_benchmarks.sh retries a failed fractal with makeics seed + 1000, + 2000 ... (ICTRIES 5), seed recorded; tested with a stand-in makeics failing on 12 and 1012 (got 2012); README |
| 11 Dec | 09:52 | 09:52-09:56 | multiples_nbody6 check failed: NBODY6's t = 0 snapshot is not the ICs for some stars (1.1e-5 pc, 21 km/s - a binary's size and orbital speed: components swapped or at another phase?) and energy error 1.8e-4 of the total; asked for the check directory and IC files to diagnose |
| 11 Dec | 09:59 | 09:59-10:03 | NBODY6 check files read: 9 of 332 primordial pairs written at another phase of the same orbit at t = 0 (energy, angular momentum, c.m. unchanged) - NBODY6 writes some KS pairs at their own time; the t = 0 check now accepts that. NBODY6's 1.8e-4 (4e-3 of the cluster) energy loss in 0.125 Myr is genuine (its own DETOT agrees to all digits); mscan_nbody6 set added (one setting at a time on that interval) |
| 11 Dec | 10:06 | 10:06-10:10 | estimate of the energy and water used by Claude on HENDOS so far (Fermi estimate from the log and published per-prompt figures) |
| 11 Dec | 10:23 | 10:23-10:28 | mscan_nbody6 read: NBODY6's error on the multiples erratic (2e-4 to 2e-1 of the cluster energy in 0.125 Myr), not falling steadily with any setting; GMIN 1e-9 matters most, KZ(15)=0 changes nothing; multiples_nbody6 now ETAI 0.01 and 0.0025; README |
| 11 Dec | 10:38 | 10:38-10:40 | multiples_nbody6 running; noted that rm, cp and mv are aliased to -i in his .cshrc (use \\rm, \\cp, \\mv) |
| 14 Dec | 09:14 | 09:14-09:19 | to-do list started (docs/TODO.md, also in the project): naming conventions, subdirectories for ensembles, ensemble metadata, with what each needs settled; the open items so far gathered in from the READMEs and earlier sessions |
| 14 Dec | 09:59 | 09:59-10:03 | what to do while multiples_nbody6 runs: options set out (progress check, HENDOS's own multiples error here on seed 1, naming and ensemble design on paper); SAUCE log pointer updated |
| 14 Dec | 10:03 | 10:03-10:35 | multiples_nbody6 seeds 1-8 summarised; HENDOS's own multiples error (seed 1, 0.125 Myr) traced: 94% from one merge of two massive hard binaries (89 and 25 Msun) that had met as point masses - the quadrupole-quadrupole energy left out until the merge (-1.67e-6 computed, -1.68e-6 seen); merging two groups earlier (at 0.1-0.3 of gfew, opening still at gfew) cuts the error 4-6x (1.9e-6 -> 3-4e-7 of the total) at no cost; first try thrashed (open/close loop), fixed; experimental only, not committed |
| 14 Dec | 11:02 | 11:02-11:07 | GGMERGE = 0.1 made standard in groups.c (merge of two groups tried from 0.1 gfew, opening still at gfew); seed 1 reproduced (3.4e-7), 25 tests pass; READMEs, TODO and regularisation log updated (stale project copies of the READMEs and groups.c replaced); 95e61d3, tarball |
| 14 Dec | 11:51 | 11:51-11:52 | 95e61d3 built on the user's machine: 25/25 tests pass there too |
| 14 Dec | 16:50 | 16:50-16:53 | summary of how HENDOS compares with kira, PeTar and NBODY6 so far (Plummer spheres, fractals, multiples), with what is still to run |
| 14 Dec | 16:55 | 16:55-17:00 | docs/comparisons.md written (also a project doc, linked from the READMEs): HENDOS against kira, NBODY6 and PeTar so far, gaps, working conclusion; to be kept up to date (ce9a5f4) |
| 16 Dec | 10:11-10:13 | 10:11-10:24 | Christmas benchmarks: benchmark/christmas.sh (priority queue of single-seed jobs, 4 at once, time limit per job, status file, restartable, leaves a running old multiples_nbody6 alone and takes in its results), new sets multiples_hendos_gg, mult2k/4k, long_hendos; run_benchmarks.sh ONLY/CHECK/TESTNO; tested with stand-ins (kill, restart, hand-over); READMEs, comparisons, TODO; 6f466bf, tarball |
| 16 Dec | 12:05 | 12:05-12:07 | multiples_nbody6 seemingly stalled on seed 9: commands to tell slow from stalled from dead, and how to stop the old run cleanly so christmas.sh redoes seeds 9-20 with its time limit |
| 16 Dec | 12:06 | 12:06-12:09 | NBODY6 seed 9 confirmed stalled (log unchanged for days): how to stop the old run; christmas.sh NBODY6 job limit 30 -> 12 h; noted in comparisons.md; 2b0d56d, tarball |
| 16 Dec | 12:07 | 12:07-12:08 | NBODY6 seed 9: process still running, log unchanged for days (step collapse?); save the log tail, stop the old run, start christmas.sh |
| 17 Dec | 11:03 | 11:03-11:06 | reboot for a security update: how to stop christmas.sh and its jobs cleanly and restart it (>>& because of noclobber), and an optional @reboot crontab line so it restarts itself over Christmas |
| 23 Dec | 09:09 | 09:09-09:12 | how to get an independent review by a chat that knows nothing of the project (incognito chat, or a new Project with separate memory); code-only tarball (src, run, tests, analysis, READMEs; no docs, benchmarks or archive) and a neutral opening prompt |
| 24 Dec | 09:30 | 09:30-10:03 | independent audit (18 findings) checked: all reproduced on the current code; benchmarks shown unaffected (rcoll 0, no restarts/ensembles/tide/tree; LANDTOL fix no change on seed 1). Fixed 1-18 with the user's choices (tide in the grouping criteria; cluster-only Q, sigma, dE/E as new header keys with one shared systems rule in C and Python, agreeing to 1e-15; changed tout refused; zero mass allowed); 10 new tests (35 pass); every audit check passes but 12-13 (Fortran, no gfortran here); docs/audit_2026-12-23; one wrong commit message corrected; 6f79222, tarball |
| 26 Dec | 12:51 | 12:51-12:53 | code-only tarball of c5d540b (with the audit fixes) for the independent chat to recheck |
| 26 Dec | 16:11 | 16:11-16:29 | second audit read: a hang brought in by my LANDTOL 1e-9 (fix 6) reproduced and fixed (landing tolerance >= 4 DBL_EPSILON; test landing_no_hang, shown to fail on c5d540b); perturber lists after opening fixed (aradd, arplstale; small gain); its NFEWFAC = 0 not taken (unexplained, no effect); 36 tests pass; audit status updated; fe99cef, full and code-only tarballs |
| 26 Dec | 17:02 | 17:02-17:12 | NFEWFAC: the reviewer's case checked independently (20 bound triples and 20 quadruples, 5 onlookers: median dE/E 1.1e-6 -> 2.4e-9 and 2.3e-6 -> 1.1e-7, same cost); set to 0 (no lower limit on bodies for a group); tryfew comment, READMEs, guide, test fewbody_small_n updated; 36 tests pass; 36a40f1, tarballs |
| 27 Dec | 22:23-22:24 | 22:23-22:44 | NFEWFAC limit taken out of tryfew (dead with 0: block, constant, unused copies; 1e90d60); search for other unwanted code (compiler, linker symbol tables, Python AST, hooks, stray files, docs): nothing else dead; 7 file-only symbols made static, 3 unused imports removed; 36 tests pass with every number identical; 2054650, tarballs |
| 28 Dec | 16:44 | 16:44-16:59 | full review of the code (sanitizers on all tests, gcc static analyser, compiler warnings, reading aimed at the first audit's six untested suspicions): five real faults fixed or reported (collision check with mergers off stopped runs at a group's c.o.m., test fails before; active list after a collision event; Coriolis jerk in the group correction; dropped neighbours now counted and warned; ensemble summary columns, test), tree softening documented; 38 tests pass, also under ASan/UBSan; docs/review_2026-12-28.md; 9902f80, tarballs |
| 1 Jan | 16:56 | 16:56-16:59 | what to do before checking the Christmas runs: nothing needed from me; checklist for the return (status, new install beside the Christmas copy, tests, audit checks 12-13, results to send) |
