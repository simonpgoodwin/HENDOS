"""
HENDOS - HErmite N-body Dynamics Of Systems
Benchmark HENDOS against PeTar (--petar), NBODY6 (--nbody6) and/or Starlab's
kira on the same initial conditions (kira unless --skip-kira; HENDOS unless
--skip-hendos). NBODY6 must be a copy patched by nbody6_patch.py.

    python bench.py <HENDOS ic file> --tend 5 [options]

HENDOS can do the same problem in several ways, so it is run in one or more
MODES (--modes), each of which is compared with the other code separately:
    direct       direct summation, binaries and few-body groups on [standard]
    neighbours   the same with the Ahmad-Cohen neighbour scheme
    tree         Barnes-Hut tree (approximate forces)
    nofew        direct, binaries on but few-body groups off
    nobin        direct, every star integrated directly (no binaries/groups)
The modes are the table HENDOS_MODES below - add your own there.

For the other code and for each HENDOS mode it runs the same stars to the same time
at several settings of the accuracy parameter, and for every run records
    wall-clock time
    energy error  |E_end - E_start| / |E_start|
Both are worked out here, in the same way for both codes: the time by
timing the run, the energy by direct summation over the stars of the first
and last snapshots. Neither code's own report is used for the comparison.

The fair comparison is at EQUAL ACCURACY, not equal parameters (eta means
different things in the two codes), so the result is a curve for kira and
for each HENDOS mode: time taken against energy error reached. The lower
curve is faster at that accuracy.

It also plots the half-mass radius against time for the most accurate run
of each, as a check that they are doing the same physics, and for every
HENDOS run it records what the binary and few-body machinery did (groups
closed, few-body groups formed, triples frozen), HENDOS's own energy error
and whether the number of stars changed.

Mergers are switched off in HENDOS for the comparison (rcoll = 0): kira
without stellar radii does not merge stars, and a merger removes energy,
which would spoil the energy comparison. Restart files are off too.

Everything goes in a new directory (--out, default bench_<ic file name>):
    ic.dyn, ic.dyn.units.json     the stars in Starlab format and the units
    kira_eta<..>.dyn / .log       kira output and log for each run
    hendos_<mode>_eta<..>/        HENDOS parameter file, log and snapshots
    petar_dt<..>/                 PeTar input, log and snapshots
    nbody6_eta<..>/               NBODY6 input (nbody6.inp, fort.10), log, OUT3D
    results.txt, results.json     the table
    bench_time_error.png          wall-clock time against energy error
    bench_halfmass.png            half-mass radius against time

BEFORE THE FIRST RUN check the two command lines just below against your
installation (kira --help). They are the only places that know how the
codes are run.

Needs numpy and matplotlib, and the HENDOS analysis directory next to this
one.
"""
import argparse
import json
import re
import os
import shlex
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'analysis'))
sys.path.insert(0, HERE)
import hendosanalysis as ha                                   # noqa: E402
from hendosio import Run                                      # noqa: E402
from starlabio import (G_PHYS, Units, hendos_to_dyn, kinetic_energy,   # noqa: E402
                       potential_energy, read_dyn, system_points)

# ----------------------------------------------------------------------
# HOW THE CODES ARE RUN - check these against your installation
# ----------------------------------------------------------------------
# kira reads a dyn file on standard input, writes snapshots to standard
# output and its log to standard error. All in N-body units. The options,
# as kira_init.C of Starlab 4.4 reads them:
#   -t  length of the run (delta_t)       -d  interval between log outputs
#   -D  interval between snapshots (a number; 'all', 'x<n>' etc. mean
#       other things)                     -a  accuracy parameter eta
#   -e  softening (0, as HENDOS)          -u  switch unperturbed binary
#                                             motion on (HENDOS does the same)
# Run  python bench.py <ic file> --check  first: it runs kira for one
# output interval on the stars and checks that what comes back makes sense.
KIRA_CMD = '{kira} -t {tend} -d {dt} -D {dt} -a {eta} -e 0 -u'

# HENDOS is run in its own directory with the parameter file written below.
HERMITE_CMD = '{hermite} params.nml'

HENDOS_PARAMS = """&run
  runid  = 'bench'
  icfile = '{icfile}'
  tend   = {tend}
  tout   = {dt}
  eps    = 0.0
  restart = .false.
/
&output
  datadir = 'data'
  screen  = 'verbose'
  tsnap   = {dt}
  trestart = 0.0
/
&analysis
  tana = 0.0
/
&integrator
  eta  = {eta}
  etap = {etap}
/
&binaries
  closebinaries = {closebinaries}
  fewbody = {fewbody}
/
&neighbours
  useac = {useac}
  etar  = {etar}
/
&tree
  usetree = {usetree}
/
&collisions
  rcoll = 0.0
/
"""
# rcoll = 0: kira (without stellar radii) does not merge or stop for
# collisions, so HENDOS must not either - and a merger removes energy.

# THE WAYS HENDOS IS RUN. Each mode is one curve on the plots. To add one,
# add a line here (and a parameter to HENDOS_PARAMS above if it needs one).
#   label           name on the plots and in the table
#   colour, marker  how it is drawn (colours checked for colour-blind readers;
#                   the markers and the labels on the curves back them up)
#   the rest        values for the {..} places in HENDOS_PARAMS
# HENDOS has two timestep parameters as well as eta: etap, the pairwise
# free-fall/flyby limit, and (neighbour scheme) etar. Both are tied to eta in
# every run so that all three tighten together - with etap held fixed the
# close encounters set a floor to the accuracy and smaller eta buys nothing
# (found in the first benchmarks: with etap = 0.2 cutting eta from 0.04 to
# 0.01 only reduced the error 3 times; with etap = 5 eta it is 100 times).
HENDOS_MODES = {
    'direct':     dict(label='HENDOS direct', colour='#2a78d6', marker='o',
                       closebinaries=True, fewbody=True, useac=False, usetree=False),
    'neighbours': dict(label='HENDOS neighbours', colour='#1baf7a', marker='^',
                       closebinaries=True, fewbody=True, useac=True, usetree=False),
    'tree':       dict(label='HENDOS tree', colour='#eda100', marker='D',
                       closebinaries=True, fewbody=True, useac=False, usetree=True),
    'nofew':      dict(label='HENDOS no few-body', colour='#e87ba4', marker='v',
                       closebinaries=True, fewbody=False, useac=False, usetree=False),
    'nobin':      dict(label='HENDOS no binaries', colour='#6250d6', marker='P',
                       closebinaries=False, fewbody=False, useac=False, usetree=False),
}
ETAR_OVER_ETA = 0.25   # 0.5 left the neighbour runs 40x worse than direct on a smooth Plummer sphere
ETAP_OVER_ETA = 5.0
KIRA_STYLE = dict(label='kira', colour='#eb6834', marker='s')
PETAR_STYLE = dict(label='PeTar', colour='#555555', marker='X')
NBODY6_STYLE = dict(label='NBODY6', colour='#8a5a00', marker='h')

# PeTar (Wang et al. 2020): tree + Hermite + slow-down AR (SDAR) for
# multiples.
# Units: Msun, pc, Myr and pc/Myr, but with HENDOS's G (-u 0 -G ...), not
#   PeTar's own unit set (-u 1), whose G is 4.3e-5 smaller than HENDOS's: with
#   it the two codes would integrate slightly different equations, and an
#   energy measured with HENDOS's G would wander by 4.3e-5 of every change in
#   the potential energy. Velocities are converted here (km/s * PCMYR_PER_KMS).
# Accuracy: PeTar's energy error comes mostly from its splitting of the
#   forces - long-range forces are kicks once per tree step - and it is set by
#   the tree step (-s), not by --hermite-eta or the opening angle. So the
#   setting scanned here is the tree step (--petar-dtsoft): 'auto' is PeTar's
#   own choice, 'auto/4' a quarter of it, or a number in Myr (made a power of
#   two). --hermite-eta stays at --eta-petar (PeTar's default 0.1).
# Primordial binaries (-b) must be the first 2 n_bin stars, each pair
# together: the pairs of every multiple (a triple's inner pair) are put first
# and the rest after; SDAR finds the triples itself.
PETAR_CMD = ('{petar} -u 0 -G {G!r} -b {nbin} -t {tend!r} -o {dt!r} {sopt}--hermite-eta {eta} '
             '-f data {opts} input')
PCMYR_PER_KMS = 1.0227121650537077   # 1 km/s in pc/Myr (Julian year, IAU parsec)

# NBODY6 (Aarseth 1999, 2003): Hermite + Ahmad-Cohen neighbours + KS, chain
# and hierarchical (merger) regularisation - the closest relative of HENDOS.
# It must be a copy patched by nbody6_patch.py, which writes full-precision
# snapshots (OUT3D); the usual OUT3 is single precision, too coarse for
# binaries.
# Units: N-body units (G = 1, total mass 1) made here: the length is near the
#   virial radius of the systems as points, nudged so that the time unit is
#   a power of two in Myr - then a power-of-two output interval in Myr is one
#   in N-body units too. The stars go in on fort.10 unscaled (KZ(22) = 3).
# Accuracy: ETAI = eta (the value scanned), ETAR = eta * --nbody6-etar
#   (default 0.5, as Aarseth's standard input), ETAU (KS) --nbody6-etau
#   (default 0.2, Aarseth's standard), GMIN --nbody6-gmin (default 1e-9, not
#   Aarseth's 1e-6: see the benchmark README, "NBODY6's energy floor").
# Primordial binaries: the pairs of every multiple first (NBIN0 of them, as
#   for PeTar); NBODY6 regularises them at the start and finds the triples
#   itself.
# The options (KZ) and the other input lines are in nbody6_input below.
NBODY6_CMD = '{nbody6}'          # reads the input on standard input, in its run directory

# header keys of the last HENDOS snapshot kept in the results (if present)
HENDOS_KEYS = ('groups_as_one_body', 'binaries_closed', 'binaries_opened',
               'few_body_groups_formed', 'few_body_groups_opened', 'triples_frozen',
               'mergers')

TEXT, TEXT2, GRID, SURFACE = '#0b0b0b', '#52514e', '#dddcd6', '#fcfcfb'


def fbool(value):
    return '.true.' if value else '.false.'


def run_timed(command, cwd=None, stdin=None, stdout=None, stderr=None, env=None):
    """Run a command and return (wall-clock seconds, return code)."""
    t0 = time.perf_counter()
    result = subprocess.run(shlex.split(command), cwd=cwd, stdin=stdin, stdout=stdout,
                            stderr=stderr, env=env)
    return time.perf_counter() - t0, result.returncode


def total_energy(m, pos, vel, g):
    return kinetic_energy(m, vel) + potential_energy(m, pos, g)


def half_mass_curve(snaps):
    return (np.array([s.time for s in snaps]),
            np.array([ha.half_mass_radius(s) for s in snaps]))


# ----------------------------------------------------------------------
def run_kira(out, units, tend, dt, eta, kira='kira'):
    """One kira run. Returns a dictionary of results, and the snapshots in physical units."""
    tag = 'kira_eta%g' % eta
    command = KIRA_CMD.format(kira=kira, tend=repr(tend / units.time), dt=repr(dt / units.time),
                              eta=eta)
    dyn_out = os.path.join(out, tag + '.dyn')
    with open(os.path.join(out, 'ic.dyn')) as fin, open(dyn_out, 'w') as fout, \
            open(os.path.join(out, tag + '.log'), 'w') as flog:
        wall, code = run_timed(command, stdin=fin, stdout=fout, stderr=flog)
    result = dict(code='kira', series='kira', eta=eta, wall_s=wall, ok=(code == 0),
                  command=command)
    snaps = [s.to_physical(units) for s in read_dyn(dyn_out)] if code == 0 else []
    return result, snaps


def run_hendos(out, icfile, hermite, tend, dt, eta, threads, mode):
    """One HENDOS run in the given mode. Returns results and the snapshots."""
    opts = HENDOS_MODES[mode]
    tag = 'hendos_%s_eta%g' % (mode, eta)
    rundir = os.path.join(out, tag)
    datadir = os.path.join(rundir, 'data')
    os.makedirs(datadir, exist_ok=True)
    for name in os.listdir(datadir):
        os.remove(os.path.join(datadir, name))            # HENDOS will not overwrite a run
    with open(os.path.join(rundir, 'params.nml'), 'w') as f:
        f.write(HENDOS_PARAMS.format(
            icfile=os.path.abspath(icfile), tend=tend, dt=dt, eta=eta,
            etar=ETAR_OVER_ETA * eta, etap=ETAP_OVER_ETA * eta, closebinaries=fbool(opts['closebinaries']),
            fewbody=fbool(opts['fewbody']), useac=fbool(opts['useac']),
            usetree=fbool(opts['usetree'])))
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    command = HERMITE_CMD.format(hermite=os.path.abspath(hermite))
    with open(os.path.join(rundir, 'hermite.log'), 'w') as flog:
        wall, code = run_timed(command, cwd=rundir, stdout=flog, stderr=subprocess.STDOUT,
                               env=env)
    result = dict(code='HENDOS', series=mode, eta=eta, etap=ETAP_OVER_ETA * eta, wall_s=wall,
                  ok=(code == 0), command=command, threads=threads)
    snaps = []
    if code == 0:
        run = Run(datadir, 'bench')
        snaps = [run.snapshot(i) for i in range(run.nsnap)]
        if snaps:
            last = snaps[-1]
            result['own_energy_error'] = last.value('energy_error')
            result['physics'] = last.header.get('physics', '')
            for key in HENDOS_KEYS:
                if key in last.header:
                    result[key] = int(float(last.header[key]))
    return result, snaps


def dyadic(x):
    """The largest power of two (in Myr) not greater than x. PeTar's tree step
    is a power of two, and it can stop or write a snapshot only after a whole
    number of tree steps, so its output interval must be a power of two."""
    return float(2.0 ** np.floor(np.log2(x * (1.0 + 1e-12))))


def petar_tree_step(log):
    """The tree step PeTar chose, from its log, or None."""
    try:
        for line in open(log):
            if 'Tree time step' in line:
                return float(line.split('=')[-1])
    except OSError:
        pass
    return None


def pairs_first(ic, icfile):
    """An order of the stars with the pairs first - places 1 and 2 of every
    system of 2 or more, from <icfile>.systems - and the rest after, as
    PeTar (-b) and NBODY6 (NBIN0) want primordial binaries. Returns the
    order (indices into ic) and the number of pairs."""
    order, nbin = [], 0
    path = icfile + '.systems'
    if os.path.exists(path):
        d = np.loadtxt(path, dtype=int, comments='#', ndmin=2)
        where = {int(i): k for k, i in enumerate(ic.id)}
        sysof = {int(r[0]): (int(r[1]), int(r[2])) for r in d}
        members = {}
        for i in ic.id:
            sy, place = sysof[int(i)]
            members.setdefault(sy, {})[place] = where[int(i)]
        for sy in sorted(members):
            if 1 in members[sy] and 2 in members[sy]:
                order += [members[sy][1], members[sy][2]]
                nbin += 1
        order += sorted(set(range(ic.n)) - set(order))
    else:
        order = list(range(ic.n))
    return np.array(order), nbin


def run_petar(out, icfile, tend, dt, eta, petar='petar', opts='', threads=1, dtsoft='auto'):
    """One PeTar run from a HENDOS initial conditions file, with the tree step
    dtsoft ('auto', 'auto/N' or Myr). Returns results and the snapshots (Msun,
    pc, km/s, Myr; stars in the order of the HENDOS ids)."""
    import resource
    import shutil
    from hendosio import read_snapshot
    tag = 'petar_dt%s' % str(dtsoft).replace('/', 'over')
    rundir = os.path.join(out, tag)
    if os.path.isdir(rundir):
        shutil.rmtree(rundir)                    # PeTar appends to old files otherwise
    os.makedirs(rundir)
    ic = read_snapshot(icfile)
    order, nbin = pairs_first(ic, icfile)
    with open(os.path.join(rundir, 'ic.txt'), 'w') as f:
        for k in order:
            f.write('%.16e %.16e %.16e %.16e %.16e %.16e %.16e\n'
                    % (ic.m[k], *ic.pos[k], *(ic.vel[k] * PCMYR_PER_KMS)))
    # PeTar's id (line number) -> HENDOS id
    np.savetxt(os.path.join(rundir, 'petar_to_hendos_id.txt'),
               np.c_[np.arange(1, ic.n + 1), ic.id[order]], fmt='%d',
               header='petar_id hendos_id')
    exe = shutil.which(petar) or petar
    init = os.path.join(os.path.dirname(os.path.abspath(exe)), 'petar.init')
    if not os.path.exists(init):
        init = shutil.which('petar.init') or 'petar.init'
    with open(os.path.join(rundir, 'init.log'), 'w') as flog:
        _, code = run_timed('%s -f input ic.txt' % init, cwd=rundir,
                            stdout=flog, stderr=subprocess.STDOUT)
    dt = dyadic(dt)          # PeTar's snapshots: every power-of-two interval
    G = G_PHYS * PCMYR_PER_KMS ** 2           # HENDOS's G in pc^3 / (Msun Myr^2)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_STACKSIZE='128M')

    def unlimit():
        try:
            resource.setrlimit(resource.RLIMIT_STACK,
                               (resource.RLIM_INFINITY, resource.RLIM_INFINITY))
        except (ValueError, OSError):
            pass
    # the tree step
    auto = None
    if str(dtsoft).startswith('auto'):
        # PeTar's own choice: a run of no length prints it
        probe = PETAR_CMD.format(petar=exe, G=G, nbin=nbin, tend=0.0, dt=float(dt), sopt='',
                                 eta=float(eta), opts=opts)
        os.makedirs(os.path.join(rundir, 'probe'), exist_ok=True)
        shutil.copy(os.path.join(rundir, 'input'), os.path.join(rundir, 'probe', 'input'))
        with open(os.path.join(rundir, 'probe', 'petar.log'), 'w') as flog:
            subprocess.run(shlex.split(probe), cwd=os.path.join(rundir, 'probe'), stdout=flog,
                           stderr=subprocess.STDOUT, env=env, preexec_fn=unlimit,
                           timeout=600)
        auto = petar_tree_step(os.path.join(rundir, 'probe', 'petar.log'))
        if auto is None:
            print('   (could not find PeTar\'s own tree step; see %s/probe/petar.log)' % rundir)
            if dtsoft != 'auto':
                code = 1
        fac = float(str(dtsoft).split('/')[1]) if '/' in str(dtsoft) else 1.0
        step = None if (auto is None or dtsoft == 'auto') else dyadic(auto / fac)
    else:
        step = dyadic(float(dtsoft))
    sopt = '' if step is None else '-s %r ' % float(step)
    command = PETAR_CMD.format(petar=exe, G=G, nbin=nbin, tend=float(tend), dt=float(dt),
                               sopt=sopt, eta=float(eta), opts=opts)
    result = dict(code='PeTar', series='petar', eta=float(step or auto or 0.0), wall_s=0.0,
                  ok=False, command=command, threads=threads, n_primordial_binaries=nbin,
                  dtsoft_asked=str(dtsoft), dtsoft_auto=auto, hermite_eta=float(eta))
    if code != 0:
        return result, []
    t0 = time.perf_counter()
    with open(os.path.join(rundir, 'petar.log'), 'w') as flog:
        code = subprocess.run(shlex.split(command), cwd=rundir, stdout=flog,
                              stderr=subprocess.STDOUT, env=env, preexec_fn=unlimit).returncode
    result['wall_s'] = time.perf_counter() - t0
    result['ok'] = (code == 0)
    snaps = read_petar_snapshots(rundir, exe, ic.id[order]) if code == 0 else []
    return result, snaps


def read_petar_snapshots(rundir, exe, hendos_id):
    """PeTar's ASCII snapshots data.<i> in rundir, as snapshots in Msun, pc,
    km/s, Myr with the stars in HENDOS id order. Uses PeTar's own Python
    module (from <prefix>/include, beside its bin) to read the columns, or
    failing that the documented first columns: m, x, y, z, vx, vy, vz,
    bin_stat, r_search, id."""
    import glob
    from starlabio import DynSnapshot
    inc = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(exe))), 'include')
    if os.path.isdir(inc) and inc not in sys.path:
        sys.path.append(inc)
    try:
        import petar
    except ImportError:
        petar = None
    import re
    # only the snapshots, data.<number> - not data.group.0, data.esc.0, ...
    files = [f for f in glob.glob(os.path.join(rundir, 'data.*'))
             if re.fullmatch(r'data\.\d+', os.path.basename(f))]
    files.sort(key=lambda f: int(f.rsplit('.', 1)[1]))
    nreal = len(hendos_id)
    snaps = []
    for f in files:
        with open(f) as fh:
            head = fh.readline().split()
        if len(head) < 3:
            continue                                # not a snapshot after all
        t = float(head[2])
        got = False
        if petar is not None:
            try:
                import warnings
                with warnings.catch_warnings():
                    warnings.simplefilter('error')      # a column mismatch is an error here
                    p = petar.Particle(interrupt_mode='none', external_mode='none')
                    p.loadtxt(f, skiprows=1)
                m, pos, vel, pid = p.mass, p.pos, p.vel, p.id
                got = True
            except Exception:
                got = False
        if not got:
            d = np.loadtxt(f, skiprows=1, ndmin=2)
            m, pos, vel, pid = d[:, 0], d[:, 1:4], d[:, 4:7], d[:, 9]
        pid = np.asarray(pid).astype(int)
        real = (pid >= 1) & (pid <= nreal)          # no artificial particles
        hid = hendos_id[pid[real] - 1]
        k = np.argsort(hid)
        snaps.append(DynSnapshot(t, hid[k], np.asarray(m)[real][k], np.asarray(pos)[real][k],
                                 np.asarray(vel)[real][k] / PCMYR_PER_KMS))
    return snaps


def nbody6_units(m, pos, systems):
    """N-body units for NBODY6 (G = 1, total mass 1): the length near the
    virial radius of the systems as points (of the stars if there are no
    systems), nudged so that the time unit is a power of two in Myr.
    Returns a dict: mass (Msun), length (pc), time (Myr), velocity (km/s),
    and rvir (pc), the virial radius it started from."""
    mtot = float(m.sum())
    if systems is not None:
        ms, ps, _ = system_points(m, pos, np.zeros_like(pos), systems)
    else:
        ms, ps = m, pos
    w = -potential_energy(ms, ps, G_PHYS)              # Msun (km/s)^2
    rvir = G_PHYS * mtot ** 2 / (2.0 * w)
    gm = G_PHYS * PCMYR_PER_KMS ** 2 * mtot            # pc^3 / Myr^2
    tunit = 2.0 ** round(np.log2(np.sqrt(rvir ** 3 / gm)))
    length = (gm * tunit ** 2) ** (1.0 / 3.0)
    return dict(mass=mtot, length=length, time=tunit,
                velocity=length / tunit / PCMYR_PER_KMS, rvir=rvir)


def nbody6_input(n, nbin, etai, etar, etau, deltat, tcrit, rbar, zmbar, q, mmax, mmin,
                 nnbmax, rmin, dtmin, smax, kz_set=None, gmin=1.0e-6):
    """NBODY6's input (standard input), for stars read unscaled from
    fort.10. The lines and options are those of Ncode/input.f, data.f and
    scale.f of the NBODY6 version this was written against (Aarseth's
    Docs/input for the rest)."""
    kz = [0] * 51                          # kz[j] = KZ(j); kz[0] unused
    # >>> CHANGE HERE: NBODY6's options
    kz[3] = 1      # snapshots at every output (OUT3, and OUT3D with the patch)
    kz[7] = 1      # half-mass radius (RSCALE) at output
    kz[8] = 2      # primordial binaries are in the data (no BINPOP), regularised at start
    kz[15] = 2     # triples, quads, chains and mergers of stable hierarchies
    kz[16] = 1     # RMIN, DTMIN and ECLOSE updated as the cluster evolves
    kz[21] = 1     # extra output
    kz[22] = 3     # m, x, v read from fort.10 and NOT scaled
    kz[26] = 2     # slow-down of weakly perturbed KS binaries and in the chain
    kz[30] = 1     # chain regularisation
    kz[38] = 1     # force polynomial corrections
    kz[40] = 3     # neighbour number control
    for j, v in (kz_set or {}).items():      # --nbody6-kz overrides
        kz[j] = v
    # off on purpose: 2 (restarts), 14 (no tidal field), 17 (eta must stay
    # as given), 19 (no stellar evolution), 23 (no escaper removal),
    # 31 (no c.m. correction), 32 (no growing output intervals), 35 (no time offset)
    f = lambda x: repr(float(x))
    lines = ['1 1.0E+06',                                         # KSTART TCOMP
             '%d 1 10 10000 %d 1' % (n, nnbmax),                  # N NFIX NCRIT NRAND NNBMAX NRUN
             ' '.join(f(x) for x in (etai, etar, 0.3, deltat, deltat, tcrit, 1.0,
                                     rbar, zmbar)),
             # ETAI ETAR RS0 DTADJ DELTAT TCRIT QE RBAR ZMBAR (QE 1: never halts)
             ]
    for row in range(5):
        lines.append(' '.join('%d' % kz[j] for j in range(1 + 10 * row, 11 + 10 * row)))
    lines += [' '.join(f(x) for x in (dtmin, rmin, etau, 1.0, gmin, 1.0e-3)),
              # DTMIN RMIN ETAU ECLOSE GMIN GMAX
              '2.3 %s %s %d 0 0.02 0.0 %s' % (f(mmax), f(mmin), nbin, f(deltat)),
              # ALPHAS BODY1 BODYN NBIN0 NHI0 ZMET EPOCH0 DTPLOT
              '%s 0.0 0.0 10.0 %s' % (f(q), f(smax))]
    # Q VXROT VZROT RTIDE SMAX
    return '\n'.join(lines) + '\n'


def nbody6_kz(items):
    """--nbody6-kz j=value ... as a dict {j: value}."""
    out = {}
    for item in items:
        j, v = item.split('=')
        if not 1 <= int(j) <= 50:
            raise SystemExit('--nbody6-kz: option %s is not 1 to 50' % j)
        out[int(j)] = int(v)
    return out


def run_nbody6(out, icfile, tend, dt, eta, nbody6='nbody6', etar_ratio=0.5, etau=0.2,
               nnbmax=None, kz_set=None, gmin=1.0e-9):
    """One NBODY6 run (a copy patched by nbody6_patch.py) from a HENDOS
    initial conditions file, with ETAI = eta. Returns results and the
    snapshots (Msun, pc, km/s, Myr; stars in the order of the HENDOS ids)."""
    import resource
    import shutil
    from hendosio import read_snapshot
    rundir = os.path.join(out, 'nbody6_eta%g' % eta)
    if os.path.isdir(rundir):
        shutil.rmtree(rundir)                    # NBODY6 opens OUT3 as a new file
    os.makedirs(rundir)
    ic = read_snapshot(icfile)
    order, nbin = pairs_first(ic, icfile)
    m, pos, vel = ic.m[order], ic.pos[order], ic.vel[order]
    systems = read_systems(icfile, ic.id[order])
    # centre of mass at rest at the origin (NBODY6 does this too); put back on reading
    mtot = m.sum()
    rcm = (m[:, None] * pos).sum(0) / mtot
    vcm = (m[:, None] * vel).sum(0) / mtot
    pos, vel = pos - rcm, vel - vcm
    u = nbody6_units(m, pos, systems)
    mn, xn, vn = m / u['mass'], pos / u['length'], vel / u['velocity']
    with open(os.path.join(rundir, 'fort.10'), 'w') as fh:
        for k in range(ic.n):
            fh.write('%.16e %.16e %.16e %.16e %.16e %.16e %.16e\n' % (mn[k], *xn[k], *vn[k]))
    np.savetxt(os.path.join(rundir, 'nbody6_to_hendos_id.txt'),
               np.c_[np.arange(1, ic.n + 1), ic.id[order]], fmt='%d',
               header='nbody6_name hendos_id')
    # Q only sets NBODY6's starting energy E0 (crossing time, diagnostics):
    # chosen so that E0 is the cluster's own energy, not the binaries'
    pot = -potential_energy(mn, xn, 1.0)
    if systems is not None:
        ecl = cluster_energy(m, pos, vel, systems) / (G_PHYS * u['mass'] ** 2 / u['length'])
    else:
        ecl = kinetic_energy(mn, vn) - pot
    q = 1.0 + ecl / pot
    if not 0.0 < q < 1.0:
        q = 0.5
    dt = dyadic(dt)                       # a power of two in Myr, so also in N-body units
    nout = int(np.ceil(tend / dt - 1e-9))
    deltat = dt / u['time']
    tcrit = (nout + 0.5) * deltat         # NBODY6 stops at the first output past TCRIT - DTADJ
    rmin = 2.0 / ic.n                     # Aarseth's 4 RSCALE / N, RSCALE about 1/2
    dtmin = 0.04 * np.sqrt(eta / 0.02) * np.sqrt(rmin ** 3 * ic.n)
    if not nnbmax:
        nnbmax = int(min(400, max(30, 3.0 * np.sqrt(ic.n))))
    smax = min(0.125, dyadic(deltat))
    etar = eta * etar_ratio
    text = nbody6_input(ic.n, nbin, eta, etar, etau, deltat, tcrit, u['length'],
                        u['mass'] / ic.n, q, m.max(), m.min(), nnbmax, rmin, dtmin, smax,
                        kz_set, gmin)
    with open(os.path.join(rundir, 'nbody6.inp'), 'w') as fh:
        fh.write(text)
    with open(os.path.join(rundir, 'units.json'), 'w') as fh:
        json.dump(dict(u, rcm_pc=rcm.tolist(), vcm_kms=vcm.tolist(), q=q,
                       deltat_nbody=deltat, tcrit_nbody=tcrit), fh, indent=1)
    exe = shutil.which(nbody6) or os.path.abspath(nbody6)
    command = NBODY6_CMD.format(nbody6=exe) + ' < nbody6.inp'
    result = dict(code='NBODY6', series='nbody6', eta=float(eta), etar=float(etar),
                  etau=float(etau), wall_s=0.0, ok=False, command=command,
                  n_primordial_binaries=nbin, nnbmax=nnbmax, threads=1,
                  kz_set={str(k): v for k, v in (kz_set or {}).items()},
                  time_unit_Myr=u['time'], length_unit_pc=u['length'])

    def unlimit():
        try:
            resource.setrlimit(resource.RLIMIT_STACK,
                               (resource.RLIM_INFINITY, resource.RLIM_INFINITY))
        except (ValueError, OSError):
            pass
    t0 = time.perf_counter()
    with open(os.path.join(rundir, 'nbody6.inp')) as fin, \
            open(os.path.join(rundir, 'nbody6.log'), 'w') as flog:
        try:
            code = subprocess.run(shlex.split(NBODY6_CMD.format(nbody6=exe)), cwd=rundir,
                                  stdin=fin, stdout=flog, stderr=subprocess.STDOUT,
                                  preexec_fn=unlimit).returncode
        except OSError as err:
            flog.write('could not run %s: %s\n' % (exe, err))
            code = 1
    result['wall_s'] = time.perf_counter() - t0
    with open(os.path.join(rundir, 'nbody6.log')) as fh:
        log = fh.read()
    # NBODY6's own energy check: DE at each ADJUST is the change of the total
    # energy (binaries included) over the interval, relative to
    # max(ZKIN, |E|); their running sum is its ERRTOT (adjust.f)
    own = [float(x.replace('D', 'E')) for x in
           re.findall(r'ADJUST:\s+TIME =\s*\S+\s+Q =\s*\S+\s+DE =\s*(\S+)', log)]
    if own:
        cum = np.cumsum(own)
        result['own_dE_max'] = float(np.abs(cum).max())
        result['own_dE_end'] = float(cum[-1])
    result['gmin'] = gmin
    if 'CALCULATIONS HALTED' in log:
        result['halted'] = True
    path = os.path.join(rundir, 'OUT3D')
    snaps, bad = [], 0
    if os.path.exists(path):
        snaps, bad, shifted = read_nbody6_snapshots(path, ic.n, ic.id[order], u, rcm, vcm,
                                                    deltat)
        result['time_labels_corrected'] = shifted
    elif code == 0:
        print('   NBODY6 wrote no OUT3D: is it the copy patched by nbody6_patch.py?')
    result['bad_snapshots'] = bad
    result['ok'] = (code == 0 and len(snaps) > 0)
    return result, snaps


def read_nbody6_snapshots(path, n, hendos_id, u, rcm, vcm, deltat=None):
    """The snapshots in OUT3D (from a NBODY6 patched by nbody6_patch.py), in
    Msun, pc, km/s, Myr with the stars in HENDOS id order. Every star (NAME
    1 to n) must be there once with its mass; the chain members, written
    again under their own names, replace what is in their slots. A snapshot
    without every star is skipped and counted. Returns (snapshots, number
    skipped).

    Output times: an NBODY6 output made from ADJUST has its stars predicted
    to the adjust time (TIME = TADJ), but TTOT, which the unpatched OUT3
    writes, can still be the later block time (intgrt.f sets TTOT before
    TIME is put back). The first patch wrote TTOT; the patch now writes
    TIME + TOFF. Either way, as every output here is at a whole number of
    output intervals (deltat, N-body units), a time within 1% of one is put
    on it. Returns (snapshots, number skipped, number of times corrected)."""
    from starlabio import DynSnapshot
    blocks, cur = [], None
    with open(path) as fh:
        for line in fh:
            if line.startswith('# T'):
                w = line.split()
                cur = dict(t=float(w[4]), rows=[], chain=[])
                blocks.append(cur)
                target = cur['rows']
            elif line.startswith('# CHAIN'):
                target = cur['chain']
            elif line.strip() and cur is not None:
                target.append(line)
    snaps, bad, said, shifted = [], 0, False, 0
    for b in blocks:
        rows = np.loadtxt(b['rows'], ndmin=2) if b['rows'] else np.zeros((0, 8))
        name = rows[:, 0].astype(int)
        keep = (name >= 1) & (name <= n) & (rows[:, 1] > 0.0)
        data = np.full((n, 7), np.nan)
        counts = np.bincount(name[keep] - 1, minlength=n)
        data[name[keep] - 1] = rows[keep, 1:]
        if b['chain']:
            ch = np.loadtxt(b['chain'], ndmin=2)
            cname = ch[:, 0].astype(int)
            ok = (cname >= 1) & (cname <= n)
            data[cname[ok] - 1] = ch[ok, 1:]
            counts[cname[ok] - 1] = 1
        missing = np.isnan(data[:, 0]).sum()
        twice = int((counts > 1).sum())
        if missing or twice:
            bad += 1
            if not said:
                print('   NBODY6 snapshot at T = %g (N-body) skipped: %d stars missing, %d '
                      'twice (further ones are only counted)' % (b['t'], missing, twice))
                said = True
            continue
        tn = b['t']
        if deltat:
            k = round(tn / deltat)
            if tn != k * deltat and abs(tn - k * deltat) < 0.01 * deltat:
                tn = k * deltat
                shifted += 1
        t = tn * u['time']
        m = data[:, 0] * u['mass']
        pos = data[:, 1:4] * u['length'] + rcm + vcm * PCMYR_PER_KMS * t
        vel = data[:, 4:7] * u['velocity'] + vcm
        k = np.argsort(hendos_id)
        snaps.append(DynSnapshot(t, hendos_id[k], m[k], pos[k], vel[k]))
    return snaps, bad, shifted


def nbody6_first_snapshot(n0, h0, icfile):
    """Compare NBODY6's t = 0 snapshot (n0, in HENDOS id order) with the
    initial conditions (h0). Every star must be where it was put, except the
    two stars of a primordial pair that NBODY6 writes at another phase of
    the same orbit (its unperturbed and slowed-down KS binaries are written
    at their own KS time, seen 11 Dec): for those the pair's relative energy
    and angular momentum must agree to 1e-9 and its centre of mass to 1e-6.
    Returns (ok, largest position and velocity differences - of the stars
    that fail if any do, else of all but those pairs - and the number of
    pairs at another phase)."""
    k0 = np.argsort(h0.id)
    m, x, v = h0.m[k0], h0.pos[k0], h0.vel[k0]
    dx = np.abs(n0.pos - x).max(1)
    dvv = np.abs(n0.vel - v).max(1)
    xs, vs = np.abs(x).max(), np.abs(v).max()
    bad = (dx > 1e-9 * xs) | (dvv > 1e-9 * vs) | (np.abs(n0.m - m) > 1e-12 * m.max())
    nphase = 0
    phased = np.zeros(len(m), bool)
    path = icfile + '.systems'
    if bad.any() and os.path.exists(path):
        d = np.loadtxt(path, dtype=int, comments='#', ndmin=2)
        where = {int(i): k for k, i in enumerate(n0.id)}
        pair = {}
        for star, sy, place in d:
            if place in (1, 2):
                pair.setdefault(int(sy), {})[int(place)] = where[int(star)]
        for sy, pp in pair.items():
            if len(pp) != 2:
                continue
            i, j = pp[1], pp[2]
            if not (bad[i] or bad[j]):
                continue
            mi, mj = m[i], m[j]
            mt = mi + mj
            cm0 = (mi * x[i] + mj * x[j]) / mt
            cm1 = (mi * n0.pos[i] + mj * n0.pos[j]) / mt
            cv0 = (mi * v[i] + mj * v[j]) / mt
            cv1 = (mi * n0.vel[i] + mj * n0.vel[j]) / mt
            r0, r1 = x[j] - x[i], n0.pos[j] - n0.pos[i]
            u0, u1 = v[j] - v[i], n0.vel[j] - n0.vel[i]
            e0 = 0.5 * u0 @ u0 - G_PHYS * mt / np.sqrt(r0 @ r0)
            e1 = 0.5 * u1 @ u1 - G_PHYS * mt / np.sqrt(r1 @ r1)
            h0v, h1v = np.cross(r0, u0), np.cross(r1, u1)
            # the centre of mass may have moved on a little too, if the pair's
            # own time is a little past 0 (one pair: 5e-7 N-body units)
            same = (np.abs(cm1 - cm0).max() < 1e-6 * xs and np.abs(cv1 - cv0).max() < 1e-6 * vs
                    and abs(e1 - e0) < 1e-9 * abs(e0)
                    and np.abs(h1v - h0v).max() < 1e-9 * np.sqrt(h0v @ h0v))
            if same:
                bad[i] = bad[j] = False
                phased[i] = phased[j] = True
                nphase += 1
    rest = bad if bad.any() else ~phased
    d0 = float(dx[rest].max())
    dv0 = float(dvv[rest].max())
    return (not bad.any()), d0, dv0, nphase


def read_systems(icfile, ids):
    """The system number of each star of an initial conditions file with
    multiples (the file <icfile>.systems written by addmultiples.py), in
    the order of ids; None if there is no such file."""
    path = icfile + '.systems'
    if not os.path.exists(path):
        return None
    d = np.loadtxt(path, dtype=int, comments='#', ndmin=2)
    sysof = dict(zip(d[:, 0], d[:, 1]))
    return np.array([sysof[int(i)] for i in ids])


def cluster_energy(m, pos, vel, systems):
    """The cluster's own energy: the systems as points (their c.o.m. motions
    and mutual potential), without the binding of the multiples."""
    ms, ps, vs = system_points(m, pos, vel, systems)
    vs = vs - (ms[:, None] * vs).sum(0) / ms.sum()
    return kinetic_energy(ms, vs) + potential_energy(ms, ps, G_PHYS)


def finish(result, snaps, e0, tend, n0, ecl0=None):
    """Add the energy errors and end time to a result, from the snapshots.

    energy_error_end  |E - E0| / |E0| at the last snapshot
    energy_error      the largest |E - E0| / |E0| at any snapshot - the one
                      used in the plots and table. The error at the end alone
                      is noisy: it can change sign during a run, so a single
                      run can by chance end with a tiny error (both codes did
                      in the first benchmarks).
    """
    if not snaps:
        result['ok'] = False
        return
    de = [abs(total_energy(s.m, s.pos, s.vel, G_PHYS) - e0) for s in snaps]
    errs = [d / abs(e0) for d in de]
    if ecl0 is not None:
        # with primordial multiples E is dominated by their binding, so the
        # error relative to the cluster's own energy is the fair measure
        result['energy_error_total'] = max(errs)
        result['energy_error_total_end'] = errs[-1]
        errs = [d / abs(ecl0) for d in de]
        result['energy_measure'] = 'cluster'
    last = snaps[-1]
    result['energy_error_end'] = errs[-1]
    result['energy_error'] = max(errs)
    result['t_end_Myr'] = float(last.time)
    result['n_end'] = int(last.n)
    result['n_changed'] = bool(last.n != n0)
    result['reached_end'] = bool(abs(last.time - tend) < 1e-3 * tend)


def series_style(series):
    if series == 'kira':
        return KIRA_STYLE
    if series == 'petar':
        return PETAR_STYLE
    if series == 'nbody6':
        return NBODY6_STYLE
    return HENDOS_MODES[series]


# ----------------------------------------------------------------------
def make_plots(out, results, curves, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    def style(ax):
        ax.set_facecolor(SURFACE)
        ax.grid(True, color=GRID, lw=0.6, which='both')
        ax.set_axisbelow(True)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        for side in ('left', 'bottom'):
            ax.spines[side].set_color(GRID)
        ax.tick_params(colors=TEXT2, which='both')

    order = []
    for r in results:
        if r['series'] not in order:
            order.append(r['series'])

    # wall-clock time against energy error
    fig, ax = plt.subplots(figsize=(8.0, 5.8), facecolor=SURFACE)
    for series in order:
        st = series_style(series)
        rows = sorted((r for r in results if r['series'] == series and r['ok']
                       and r.get('energy_error', 0) > 0), key=lambda r: r['energy_error'])
        if not rows:
            continue
        x = [r['energy_error'] for r in rows]
        y = [r['wall_s'] for r in rows]
        ax.plot(x, y, color=st['colour'], lw=2, marker=st['marker'], ms=8, mec=SURFACE,
                mew=1.5, label=st['label'])
        ax.annotate('  ' + st['label'], (x[-1], y[-1]), color=TEXT2, va='center',
                    fontsize=9)
        for r in rows:
            ax.annotate('%g' % r['eta'], (r['energy_error'], r['wall_s']),
                        textcoords='offset points', xytext=(0, 9), ha='center',
                        fontsize=8, color=TEXT2)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.margins(x=0.22)
    ax.set_xlabel('largest relative energy error during the run   (numbers on the points: eta)',
                  color=TEXT2)
    ax.set_ylabel('wall-clock time (s)', color=TEXT2)
    ax.set_title(title, color=TEXT, loc='left', fontsize=11)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, labelcolor=TEXT)
    style(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'bench_time_error.png'), dpi=150, facecolor=SURFACE)

    # half-mass radius against time, every run: the most accurate run of each
    # code or mode thick, the others thin. After a cold collapse, or once
    # binaries form, runs diverge chaotically - so compare the spread of the
    # curves of one code with that of the other, not one curve with one curve.
    fig, ax = plt.subplots(figsize=(8.0, 5.0), facecolor=SURFACE)
    for series in order:
        runs = sorted((key for key in curves if key[0] == series), key=lambda key: key[1])
        st = series_style(series)
        for i, key in enumerate(runs):
            t, rh = curves[key]
            best = (i == 0)
            ax.plot(t, rh, color=st['colour'], lw=2 if best else 0.9,
                    alpha=1.0 if best else 0.55,
                    label=('%s (%s=%s)' % (st['label'], 'tree step' if series == 'petar' else 'eta',
                                           ', '.join('%g' % k[1] for k in runs))
                           if best else None))
            if best:
                ax.annotate('  ' + st['label'], (t[-1], rh[-1]), color=TEXT2, va='center',
                            fontsize=9)
    ax.margins(x=0.18)
    ax.set_xlabel('time (Myr)', color=TEXT2)
    ax.set_ylabel('half-mass radius (pc)', color=TEXT2)
    ax.set_title(title, color=TEXT, loc='left', fontsize=11)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, labelcolor=TEXT)
    style(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'bench_halfmass.png'), dpi=150, facecolor=SURFACE)


def check(a, out, units, ic, e0, dt):
    """Run kira and HENDOS (direct) for one output interval on the stars and
    check that both read them, reach the end, keep every star and conserve
    energy, and that the two agree on where the stars are. Returns 0 if all
    is well."""
    import shutil
    good = True

    def report(ok, text):
        print('   %s  %s' % ('ok  ' if ok else 'FAIL', text))
        return ok

    if a.petar or a.nbody6:
        dt = dyadic(dt)      # a time PeTar can stop at (see dyadic), and NBODY6 likes
    print('\nCHECK: one output interval (%.4g Myr) with each code' % dt)
    ksnaps = []
    cname = 'kira'
    if a.skip_kira:
        pass
    elif shutil.which(a.kira) is None and not os.path.exists(a.kira):
        report(False, 'cannot find kira (%s) - put it on your path or give --kira' % a.kira)
        good = False
        ksnaps = []
    else:
        kres, ksnaps = run_kira(out, units, dt, dt / 2, a.eta_kira[-1], a.kira)
        print('   kira command:  %s' % kres['command'])
        good &= report(kres['ok'], 'kira ran (log: %s)' % os.path.join(out, 'kira_eta%g.log'
                                                                     % a.eta_kira[-1]))
        good &= report(len(ksnaps) > 0, 'kira wrote snapshots that could be read (%d)'
                       % len(ksnaps))
        if ksnaps:
            last = ksnaps[-1]
            good &= report(last.n == ic.n, 'kira kept every star (%d of %d)' % (last.n, ic.n))
            good &= report(abs(last.time - dt) < 1e-3 * dt,
                           'kira reached the end (%.6g of %.6g Myr) - so its time units '
                           'are being converted correctly' % (last.time, dt))
            e1 = total_energy(last.m, last.pos, last.vel, G_PHYS)
            good &= report(abs(e1 - e0) < 1e-3 * abs(e0),
                           'kira energy error %.2e (should be small)' % (abs(e1 - e0) / abs(e0)))
    hres, hsnaps = run_hendos(out, a.icfile, a.hermite, dt, dt / 2, a.eta_hendos[-1],
                              a.threads, 'direct')
    good &= report(hres['ok'] and len(hsnaps) > 0, 'HENDOS ran (log: %s)'
                   % os.path.join(out, 'hendos_direct_eta%g' % a.eta_hendos[-1], 'hermite.log'))
    if hsnaps:
        last = hsnaps[-1]
        e1 = total_energy(last.m, last.pos, last.vel, G_PHYS)
        good &= report(abs(e1 - e0) < 1e-3 * abs(e0),
                       'HENDOS energy error %.2e (should be small)' % (abs(e1 - e0) / abs(e0)))
        if a.petar:
            pres, psnaps = run_petar(out, a.icfile, dt, dt / 2, a.eta_petar[0], a.petar,
                                     a.petar_opts, a.threads, a.petar_dtsoft[-1])
            print('   PeTar command:  %s' % pres['command'])
            rd = os.path.join(out, 'petar_dt%s' % str(a.petar_dtsoft[-1]).replace('/', 'over'))
            good &= report(pres['ok'] and len(psnaps) > 0,
                           'PeTar ran and wrote snapshots that could be read (%d; logs: %s)'
                           % (len(psnaps), rd))
            if psnaps:
                pl = psnaps[-1]
                good &= report(pl.n == ic.n, 'PeTar kept every star (%d of %d)' % (pl.n, ic.n))
                good &= report(abs(pl.time - dt) < 1e-3 * dt,
                               'PeTar reached the end (%.6g of %.6g Myr)' % (pl.time, dt))
                ep = total_energy(pl.m, pl.pos, pl.vel, G_PHYS)
                good &= report(abs(ep - e0) < 1e-3 * abs(e0),
                               'PeTar energy error %.2e of the total (should be small)'
                               % (abs(ep - e0) / abs(e0)))
                ksnaps = psnaps
                cname = 'PeTar'
        if a.nbody6:
            nres, nsnaps = run_nbody6(out, a.icfile, dt, dt / 2, a.eta_nbody6[-1], a.nbody6,
                                      a.nbody6_etar, a.nbody6_etau,
                                      a.nbody6_nnbmax, nbody6_kz(a.nbody6_kz),
                                      a.nbody6_gmin)
            rd = os.path.join(out, 'nbody6_eta%g' % a.eta_nbody6[-1])
            print('   NBODY6 command:  %s   (in %s)' % (nres['command'], rd))
            good &= report(nres['ok'],
                           'NBODY6 ran and wrote snapshots that could be read (%d; log: %s)'
                           % (len(nsnaps), os.path.join(rd, 'nbody6.log')))
            if nres.get('time_labels_corrected'):
                print('   note  %d NBODY6 output time(s) put back on the output interval '
                      '(its TTOT was the block time; see read_nbody6_snapshots)'
                      % nres['time_labels_corrected'])
            if nres.get('bad_snapshots'):
                good &= report(False, 'NBODY6 snapshots without every star: %d'
                               % nres['bad_snapshots'])
            if nres.get('halted'):
                good &= report(False, 'NBODY6 says CALCULATIONS HALTED (see its log)')
            if nsnaps:
                nl = nsnaps[-1]
                good &= report(nl.n == ic.n, 'NBODY6 kept every star (%d of %d)' % (nl.n, ic.n))
                good &= report(abs(nl.time - dt) < 1e-3 * dt,
                               'NBODY6 reached the end (%.6g of %.6g Myr)' % (nl.time, dt))
                from hendosio import read_snapshot
                h0 = read_snapshot(a.icfile)
                n0, k0 = nsnaps[0], np.argsort(h0.id)
                if n0.time == 0.0 and n0.n == h0.n:
                    ok0, d0, dv, nphase = nbody6_first_snapshot(n0, h0, a.icfile)
                    good &= report(ok0, "NBODY6's first snapshot is the initial conditions "
                                   '(largest differences %.1e pc, %.1e km/s) - so the units '
                                   'go in and come out correctly' % (d0, dv))
                    if nphase:
                        print('   note  %d binary(ies) at another phase of the same orbit at '
                              't = 0 (same energy and angular momentum to 1e-9, centre of '
                              'mass to 1e-6): NBODY6 writes some KS binaries at their own '
                              'KS time, not the output time' % nphase)
                en = total_energy(nl.m, nl.pos, nl.vel, G_PHYS)
                good &= report(abs(en - e0) < 1e-3 * abs(e0),
                               'NBODY6 energy error %.2e of the total (should be small)'
                               % (abs(en - e0) / abs(e0)))
                if not ksnaps:
                    ksnaps = nsnaps
                    cname = 'NBODY6'
                else:
                    # NBODY6 against the code already compared
                    k2, h2 = nsnaps[-1], last
                    if k2.n == h2.n:
                        size = np.sqrt((ic.pos ** 2).sum(1).mean())
                        a2 = k2.pos[np.argsort(k2.id)]
                        b2 = h2.pos[np.argsort(h2.id)]
                        diff2 = np.median(np.sqrt(((a2 - b2) ** 2).sum(1))) / size
                        good &= report(diff2 < 1e-2, 'NBODY6 and HENDOS agree on the positions '
                                       'after one interval (median difference %.1e of the '
                                       'rms radius)' % diff2)
        if ksnaps:
            # the same stars in the same order: compare positions, relative
            # to the size of the system
            k, h = ksnaps[-1], last
            if k.n == h.n:
                size = np.sqrt((ic.pos ** 2).sum(1).mean())
                ik = np.argsort(k.id) if hasattr(k, 'id') else np.arange(k.n)
                ih = np.argsort(h.id)
                kp = k.pos[ik] - (k.m[:, None] * k.pos).sum(0) / k.m.sum()
                hp = h.pos[ih] - (h.m[:, None] * h.pos).sum(0) / h.m.sum()
                diff = np.median(np.sqrt(((kp - hp) ** 2).sum(1))) / size
                good &= report(diff < 1e-2, '%s and HENDOS agree on the positions after '
                               'one interval (median difference %.1e of the rms radius)'
                               % (cname, diff))
    print('\nAll is well: run the benchmark.' if good else
          '\nSomething is wrong: look at the logs above before running the benchmark.')
    return 0 if good else 1


def main():
    p = argparse.ArgumentParser(description='Benchmark HENDOS against PeTar, NBODY6 and/or '
                                            'Starlab kira.')
    p.add_argument('icfile', help='HENDOS initial conditions file (from makeics)')
    p.add_argument('--tend', type=float, required=True, help='end time (Myr)')
    p.add_argument('--nout', type=int, default=20,
                   help='number of outputs and snapshots over the run [20]')
    p.add_argument('--modes', nargs='+', default=['direct'], choices=sorted(HENDOS_MODES),
                   help='the ways HENDOS is run, one curve each [direct]')
    p.add_argument('--eta-hendos', type=float, nargs='+', default=[0.04, 0.02, 0.01],
                   help='HENDOS eta values to run [0.04 0.02 0.01]')
    p.add_argument('--eta-kira', type=float, nargs='+', default=[0.2, 0.1, 0.05],
                   help='kira -a values to run [0.2 0.1 0.05]')
    p.add_argument('--hermite', default=os.path.join(HERE, '..', 'run', 'hermite'),
                   help='the HENDOS executable [../run/hermite]')
    p.add_argument('--threads', type=int, default=1,
                   help='OpenMP threads for HENDOS [1, as kira is serial]')
    p.add_argument('--out', default=None, help='directory for everything [bench_<ic name>]')
    p.add_argument('--skip-kira', action='store_true', help='do not run kira')
    p.add_argument('--kira', default='kira', help='the kira executable [kira, on your path]')
    p.add_argument('--check', action='store_true',
                   help='only check that kira and HENDOS run on these stars and agree '
                        'for one output interval, then stop')
    p.add_argument('--skip-hendos', action='store_true', help='do not run HENDOS')
    p.add_argument('--petar', default=None,
                   help='the PeTar executable: run PeTar too [not run]')
    p.add_argument('--eta-petar', type=float, nargs='+', default=[0.1],
                   help="PeTar's --hermite-eta (the first value) [0.1]")
    p.add_argument('--petar-dtsoft', nargs='+', default=['auto'],
                   help="PeTar tree steps to run: 'auto' (PeTar's own), 'auto/N', or Myr "
                        "(made a power of two). This sets PeTar's accuracy [auto]")
    p.add_argument('--petar-ar-err', type=float, default=None,
                   help="PeTar's --energy-err-ar, the accuracy of its AR integrator [PeTar's "
                        "default, 1e-8]")
    p.add_argument('--petar-opts', default='',
                   help='more PeTar options, as one string [none]')
    p.add_argument('--nbody6', default=None,
                   help='the NBODY6 executable, from a copy patched by nbody6_patch.py: '
                        'run NBODY6 too [not run]')
    p.add_argument('--eta-nbody6', type=float, nargs='+', default=[0.04, 0.02, 0.01],
                   help='NBODY6 ETAI values to run (at most 0.08) [0.04 0.02 0.01]')
    p.add_argument('--nbody6-etar', type=float, default=0.5,
                   help="NBODY6 ETAR as a multiple of ETAI (ETAR at most 0.16) [0.5, "
                        "Aarseth's standard input]")
    p.add_argument('--nbody6-nnbmax', type=int, default=None,
                   help='NBODY6 NNBMAX, its largest neighbour number [3 sqrt(N), 30 to 400]')
    p.add_argument('--nbody6-kz', nargs='+', default=[],
                   help='NBODY6 options to change, as j=value, e.g. 26=0 40=0 [none]')
    p.add_argument('--nbody6-gmin', type=float, default=1.0e-9,
                   help='NBODY6 GMIN: KS binaries less perturbed than this are '
                        "treated as unperturbed [1e-9; Aarseth's 1e-6 leaves an error "
                        "of 1e-7 to 7e-7 on the quick spheres]")
    p.add_argument('--nbody6-etau', type=float, default=0.2,
                   help="NBODY6 ETAU, its KS accuracy (at most 0.5) [0.2, Aarseth's standard]")
    a = p.parse_args()
    if a.petar_ar_err is not None:
        a.petar_opts = ('--energy-err-ar %g ' % a.petar_ar_err) + a.petar_opts

    out = a.out or 'bench_' + os.path.splitext(os.path.basename(a.icfile))[0]
    os.makedirs(out, exist_ok=True)
    dt = a.tend / a.nout

    from hendosio import read_snapshot
    ic0 = read_snapshot(a.icfile)
    systems = read_systems(a.icfile, ic0.id)
    units, ic = hendos_to_dyn(a.icfile, os.path.join(out, 'ic.dyn'), systems=systems)
    units.save(os.path.join(out, 'ic.dyn.units.json'))
    com_v = (ic.m[:, None] * ic.vel).sum(0) / ic.m.sum()
    e0 = total_energy(ic.m, ic.pos, ic.vel - com_v, G_PHYS)
    ecl0 = None
    if systems is not None:
        ecl0 = cluster_energy(ic.m, ic.pos, ic.vel, systems)
        print('%d systems (file %s.systems): energy errors are given relative to the '
              "cluster's own energy, %.4g Msun (km/s)^2 (the total, with the binding of the "
              'multiples, is %.4g)' % (len(np.unique(systems)), os.path.basename(a.icfile),
                                       ecl0, e0))
    print('%d stars, %.1f Msun, virial radius %.4f pc' % (ic.n, units.mass, units.length))
    print('one N-body time unit = %.5f Myr, so tend = %.3f N-body units'
          % (units.time, a.tend / units.time))

    if a.check:
        return check(a, out, units, ic, e0, dt)

    results, curves = [], {}
    jobs = []
    if not a.skip_hendos:
        jobs += [(mode, eta) for mode in a.modes for eta in a.eta_hendos]
    if not a.skip_kira:
        jobs += [('kira', eta) for eta in a.eta_kira]
    if a.petar:
        jobs += [('petar', ds) for ds in a.petar_dtsoft]
    if a.nbody6:
        jobs += [('nbody6', eta) for eta in a.eta_nbody6]
    for series, eta in jobs:
        label = series_style(series)['label']
        if series == 'petar':
            print('running PeTar with tree step %s ...' % eta, flush=True)
        else:
            print('running %s with eta = %g ...' % (label, eta), flush=True)
        if series == 'kira':
            result, snaps = run_kira(out, units, a.tend, dt, eta, a.kira)
        elif series == 'petar':
            result, snaps = run_petar(out, a.icfile, a.tend, dt, a.eta_petar[0], a.petar,
                                      a.petar_opts, a.threads, dtsoft=eta)
        elif series == 'nbody6':
            result, snaps = run_nbody6(out, a.icfile, a.tend, dt, eta, a.nbody6,
                                       a.nbody6_etar, a.nbody6_etau,
                                      a.nbody6_nnbmax, nbody6_kz(a.nbody6_kz),
                                      a.nbody6_gmin)
        else:
            result, snaps = run_hendos(out, a.icfile, a.hermite, a.tend, dt, eta, a.threads,
                                       series)
        finish(result, snaps, e0, a.tend, int(ic.n), ecl0)
        results.append(result)
        if result['ok']:
            print('   %.2f s, largest energy error %.2e' % (result['wall_s'],
                                                          result['energy_error']))
            # keyed by the number in the table's eta column (PeTar: its tree step)
            curves[(series, result['eta'])] = half_mass_curve(snaps)
        else:
            print('   FAILED - see the log in %s' % out)

    title = '%s   N = %d   to %g Myr' % (os.path.basename(a.icfile), ic.n, a.tend)
    with open(os.path.join(out, 'results.json'), 'w') as f:
        json.dump(dict(icfile=a.icfile, n=int(ic.n), tend_Myr=a.tend, results=results), f, indent=1)
    if ecl0 is not None:
        title += '   (dE relative to the cluster\'s own energy; see notes for |dE/E| of the total)'
    lines = [title, '',
             '%-19s %9s %10s %13s %13s %10s  %s' % ('run', 'eta', 'wall (s)', 'max |dE/E|',
                                                    'end |dE/E|', 'end (Myr)', 'notes')]
    for r in results:
        label = series_style(r['series'])['label']
        if r['ok']:
            notes = []
            if not r.get('reached_end'):
                notes.append('DID NOT REACH tend')
            if r.get('n_changed'):
                notes.append('NUMBER OF STARS CHANGED to %d' % r['n_end'])
            if 'energy_error_total' in r:
                notes.append('total max |dE/E| %.1e' % r['energy_error_total'])
            if r['code'] == 'PeTar':
                notes.append('tree step %s = %.4g Myr (PeTar\'s own %s), hermite-eta %g, '
                             '%d thread(s), %d primordial pairs (-b)'
                             % (r.get('dtsoft_asked', '?'), r['eta'],
                                '%.4g' % r['dtsoft_auto'] if r.get('dtsoft_auto') else '-',
                                r.get('hermite_eta', 0.1), r['threads'],
                                r['n_primordial_binaries']))
            if r['code'] == 'NBODY6':
                notes.append('ETAI %g ETAR %g ETAU %g, NNBMAX %d, %d primordial pairs '
                             '(NBIN0), time unit %.4g Myr'
                             % (r['eta'], r['etar'], r['etau'], r['nnbmax'],
                                r['n_primordial_binaries'], r['time_unit_Myr']))
                if 'own_dE_max' in r:
                    notes.append('own dE/E max %.1e end %.1e' % (r['own_dE_max'],
                                                                  r['own_dE_end']))
                if 'gmin' in r:
                    notes.append('GMIN %g' % r['gmin'])
                if r.get('kz_set'):
                    notes.append('KZ ' + ' '.join('%s=%s' % kv for kv in r['kz_set'].items()))
                if r.get('bad_snapshots'):
                    notes.append('%d SNAPSHOTS SKIPPED' % r['bad_snapshots'])
                if r.get('halted'):
                    notes.append('HALTED')
            if r['code'] == 'HENDOS':
                notes.append('%d thread(s)' % r['threads'])
                if r.get('etap'):
                    notes.append('etap %g' % r['etap'])
                if 'own_energy_error' in r:
                    notes.append('own dE/E %.1e' % r['own_energy_error'])
                if 'binaries_closed' in r:
                    notes.append('binaries closed %d' % r['binaries_closed'])
                if 'few_body_groups_formed' in r:
                    notes.append('regularised %d, frozen %d' % (r['few_body_groups_formed'],
                                                            r.get('triples_frozen', 0)))
            lines.append('%-19s %9.4g %10.2f %13.3e %13.3e %10.4f  %s'
                         % (label, r['eta'], r['wall_s'], r['energy_error'],
                            r['energy_error_end'], r['t_end_Myr'], ', '.join(notes)))
        else:
            lines.append('%-19s %9.4g %10s %13s %13s %10s  FAILED'
                         % (label, r['eta'], '-', '-', '-', '-'))
    text = '\n'.join(lines)
    with open(os.path.join(out, 'results.txt'), 'w') as f:
        f.write(text + '\n')
    print('\n' + text)
    if any(r['ok'] for r in results):
        make_plots(out, results, curves, title)
        print('\nplots and tables are in %s' % out)


if __name__ == '__main__':
    sys.exit(main())
