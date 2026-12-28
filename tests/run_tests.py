#!/usr/bin/env python3
"""
HENDOS - HErmite N-body Dynamics Of Systems
Regression tests.

Runs the hermite executable on a set of small problems with known answers
and checks each result against a tolerance. Run it after every change to
the code, before trusting a production run:

    cd HENDOS/tests
    python3 run_tests.py                 all the tests
    python3 run_tests.py --list          what the tests are
    python3 run_tests.py --only merger   tests whose name contains 'merger'
    python3 run_tests.py --keep          keep the working files (in ./work)
    python3 run_tests.py --dry           write the input files, run nothing

It needs numpy and the executable HENDOS/run/hermite (make it first; another
one, such as the archived Fortran hermite_fortran, can be given with
--hermite). A test that needs something the executable does not have (the
tree test, with the C code) is reported as SKIP, not FAIL. Each test makes its own initial conditions
here, so makeics is not needed. The exit status is 0 if every test passed.

TO ADD A TEST: write a function test_<name>(t) below. It gets a Tester, makes
initial conditions with t.write_ics, runs the code with t.run (giving any
parameters that differ from DEFAULTS) and reports numbers with t.check.
It is found and run automatically. See tests/README.md.
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'analysis'))
from hendosio import read_snapshot  # noqa: E402

# the units of the code: G = 1 with Msun and pc
GMSUN = 1.32712440018e20        # m^3 s^-2
PC = 3.0856775814913673e16      # m
MYR = 3.15576e13                # s
VUNIT = np.sqrt(GMSUN / PC) / 1e3          # km/s
TUNIT = PC / (VUNIT * 1e3) / MYR           # Myr
G = VUNIT ** 2                             # pc (km/s)^2 / Msun

# parameters every test starts from; a test changes what it needs to.
# Each key is 'section.name'.
DEFAULTS = {
    'run.tend': 1.0, 'run.tout': 0.25, 'run.eps': 0.0, 'run.restart': False,
    'output.datadir': '.', 'output.screen': 'verbose', 'output.tsnap': 0.25,
    'output.trestart': 0.0,
    'analysis.tana': 0.0,
    'tides.tidal': 'none',
    'tree.usetree': False,
    'neighbours.useac': False,
    'binaries.closebinaries': True, 'binaries.fewbody': True,
    'collisions.rcoll': 0.0, 'collisions.mergers': True,
    'integrator.eta': 0.01, 'integrator.niter': 1,
}


def fortran(value):
    """A Python value as it is written in a namelist."""
    if isinstance(value, bool):
        return '.true.' if value else '.false.'
    if isinstance(value, str):
        return "'%s'" % value
    if isinstance(value, float):
        text = repr(float(value))            # (float(): numpy numbers print oddly)
        return text.replace('e', 'd') if 'e' in text else text
    return str(value)


class Failed(Exception):
    pass


class Skipped(Exception):
    """The executable does not have what the test needs (e.g. the tree)."""
    pass


class Tester:
    """What a test function uses: makes files, runs the code, checks numbers."""

    def __init__(self, name, hermite, workdir, dry):
        self.name = name
        self.hermite = hermite
        self.dir = os.path.join(workdir, name)
        self.dry = dry
        self.lines = []          # one line per check
        self.ok = True
        if os.path.isdir(self.dir):
            shutil.rmtree(self.dir)
        os.makedirs(self.dir)

    # -- input files ---------------------------------------------------
    def write_ics(self, fname, m, pos, vel, types=None):
        """Initial conditions in snapshot format (Msun, pc, km/s)."""
        m = np.asarray(m, float)
        n = len(m)
        with open(os.path.join(self.dir, fname), 'w') as f:
            f.write('# format                        = NBODY-SNAPSHOT 2\n')
            f.write('# creator                       = HENDOS tests/run_tests.py\n')
            f.write('# n                             = %d\n' % n)
            f.write('# time_Myr                      = 0.0\n')
            f.write('# columns                       = id m x y z vx vy vz type\n')
            f.write('# end_header\n')
            for i in range(n):
                typ = 'star' if types is None else types[i]
                f.write('%10d %24.16e %24.16e %24.16e %24.16e %24.16e %24.16e %24.16e %s\n'
                        % ((i + 1, m[i]) + tuple(pos[i]) + tuple(vel[i]) + (typ,)))

    def write_params(self, runid, icfile, **changes):
        params = dict(DEFAULTS)
        params['run.runid'] = runid
        params['run.icfile'] = icfile
        for key, value in changes.items():
            params[key.replace('__', '.')] = value
        sections = {}
        for key, value in params.items():
            sec, name = key.split('.')
            sections.setdefault(sec, []).append((name, value))
        fname = os.path.join(self.dir, runid + '.nml')
        with open(fname, 'w') as f:
            for sec, items in sections.items():
                f.write('&%s\n' % sec)
                for name, value in items:
                    f.write('  %s = %s\n' % (name, fortran(value)))
                f.write('/\n\n')
        return fname

    # -- running -------------------------------------------------------
    def run(self, runid, icfile, need_snaps=True, threads=None, **changes):
        """Run hermite. Parameters are given as section__name=value.
        threads sets OMP_NUM_THREADS for this run (otherwise it is inherited).

        Returns the Run result: .log (screen output) and .snaps (the
        snapshot file names in time order); .last is the last snapshot.
        """
        pfile = self.write_params(runid, icfile, **changes)
        res = RunResult(self.dir, runid)
        if self.dry:
            raise Failed('dry run: input files written, nothing run')
        with open(os.path.join(self.dir, runid + '.log'), 'a') as log:
            env = dict(os.environ)
            if threads is not None:
                env['OMP_NUM_THREADS'] = str(threads)
            proc = subprocess.run([self.hermite, os.path.basename(pfile)], cwd=self.dir,
                                  stdout=log, stderr=subprocess.STDOUT, env=env)
        res.read()
        if proc.returncode != 0:
            tail = '\n'.join(res.log.strip().split('\n')[-6:])
            raise Failed('hermite stopped with status %d:\n%s' % (proc.returncode, tail))
        if need_snaps and not res.snaps:
            raise Failed('the run wrote no snapshots')
        return res

    # -- checking ------------------------------------------------------
    def check(self, what, value, limit, kind='below'):
        """Record one check. kind: 'below' (|value| < limit), 'equal'."""
        if kind == 'below':
            good = abs(value) < limit
            text = '%-44s %11.3e   (limit %.1e)' % (what, value, limit)
        else:
            good = value == limit
            text = '%-44s %11s   (should be %s)' % (what, value, limit)
        self.lines.append(('ok  ' if good else 'FAIL') + '  ' + text)
        self.ok = self.ok and good
        return good


class RunResult:
    def __init__(self, directory, runid):
        self.dir = directory
        self.runid = runid
        self.log = ''
        self.snaps = []

    def read(self):
        logfile = os.path.join(self.dir, self.runid + '.log')
        if os.path.exists(logfile):
            with open(logfile) as f:
                self.log = f.read()
        self.snaps = sorted(glob.glob(os.path.join(self.dir, self.runid + '_snap_*Myr.dat')))

    @property
    def last(self):
        return read_snapshot(self.snaps[-1])

    def file(self, suffix):
        return os.path.join(self.dir, self.runid + suffix)


# ----------------------------------------------------------------------
# initial conditions used by several tests
def binary(m1, m2, a, ecc):
    """Two stars at apocentre in the x-y plane, centre of mass at rest.
    Returns m, pos, vel and the period in Myr."""
    mt = m1 + m2
    rr = np.array([a * (1 + ecc), 0.0, 0.0])
    vr = np.array([0.0, np.sqrt(G * mt / a * (1 - ecc) / (1 + ecc)), 0.0])
    pos = np.array([m2 / mt * rr, -m1 / mt * rr])
    vel = np.array([m2 / mt * vr, -m1 / mt * vr])
    period = 2 * np.pi * np.sqrt(a ** 3 / mt) * TUNIT
    return np.array([m1, m2]), pos, vel, period


def plummer(n, mstar=1.0, rhalf=1.0, seed=1):
    """An equal-mass Plummer sphere in virial equilibrium (Aarseth, Henon &
    Wielen 1974), half-mass radius rhalf pc, cut at 10 Plummer radii."""
    rng = np.random.default_rng(seed)
    a = rhalf / 1.288
    mtot = n * mstar
    pos = np.zeros((n, 3))
    vel = np.zeros((n, 3))
    i = 0
    while i < n:
        rad = 1.0 / np.sqrt(rng.random() ** (-2.0 / 3.0) - 1.0)
        if rad > 10.0:
            continue
        pos[i] = rad * sphere_point(rng)
        while True:
            q = rng.random()
            if 0.1 * rng.random() < q * q * (1 - q * q) ** 3.5:
                break
        vel[i] = q * np.sqrt(2.0) * (1 + rad * rad) ** -0.25 * sphere_point(rng)
        i += 1
    pos *= a
    vel *= np.sqrt(G * mtot / a)
    m = np.full(n, mstar)
    pos -= pos.mean(axis=0)
    vel -= vel.mean(axis=0)
    return m, pos, vel


def sphere_point(rng):
    z = 1 - 2 * rng.random()
    phi = 2 * np.pi * rng.random()
    s = np.sqrt(1 - z * z)
    return np.array([s * np.cos(phi), s * np.sin(phi), z])


def energy_error(snap):
    return snap.value('energy_error')


# ----------------------------------------------------------------------
# the tests
def test_kepler_circular(t):
    """Two stars on a circular orbit, integrated directly for 10 periods."""
    m, pos, vel, period = binary(1.0, 1.0, 1.0e-3, 0.0)
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('kepc', 'ics.dat', run__tend=10 * period, run__tout=period,
              output__tsnap=period, binaries__closebinaries=False)
    s = r.last
    t.check('energy error', energy_error(s), 1e-7)
    t.check('position after 10 periods / a', np.abs(s.pos - pos).max() / 1e-3, 1e-3)


def test_kepler_eccentric(t):
    """Two stars, eccentricity 0.9, integrated directly for 10 periods."""
    m, pos, vel, period = binary(1.0, 0.5, 1.0e-3, 0.9)
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('kepe', 'ics.dat', run__tend=10 * period, run__tout=period,
              output__tsnap=period, binaries__closebinaries=False)
    t.check('energy error', energy_error(r.last), 1e-4)


def test_binary_closed(t):
    """The same eccentric binary treated as one body: an exact Kepler orbit."""
    m, pos, vel, period = binary(1.0, 0.5, 1.0e-3, 0.9)
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('bin', 'ics.dat', run__tend=10 * period, run__tout=period,
              output__tsnap=period)
    s = r.last
    t.check('energy error', energy_error(s), 1e-10)
    t.check('position after 10 periods / a', np.abs(s.pos - pos).max() / 1e-3, 1e-6)
    t.check('stars in the snapshot', s.n, 2, 'equal')
    t.check('groups as one body', int(s.value('groups_as_one_body')), 1, 'equal')


def pythagorean():
    m = np.array([3.0, 4.0, 5.0])
    pos = np.array([[1.0, 3.0, 0.0], [-2.0, -1.0, 0.0], [1.0, -1.0, 0.0]])
    return m, pos, np.zeros((3, 3))


def test_pythagorean_direct(t):
    """Burrau's three-body problem to t = 10, integrated directly."""
    m, pos, vel = pythagorean()
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('pyth', 'ics.dat', run__tend=10 * TUNIT, run__tout=TUNIT,
              output__tsnap=TUNIT, binaries__closebinaries=False)
    t.check('energy error', energy_error(r.last), 1e-4)


def test_pythagorean_fewbody(t):
    """The same as a few-body group, with nine light, distant onlookers
    (a group of three is only taken out if there are 12 bodies or more)."""
    m, pos, vel = pythagorean()
    rng = np.random.default_rng(7)
    far = np.array([200.0 * sphere_point(rng) for _ in range(9)])
    m = np.concatenate([m, np.full(9, 1.0e-3)])
    pos = np.vstack([pos, far])
    vel = np.zeros((12, 3))
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('pythf', 'ics.dat', run__tend=10 * TUNIT, run__tout=TUNIT,
              output__tsnap=TUNIT)
    s = r.last
    t.check('energy error', energy_error(s), 1e-5)
    t.check('a few-body group was formed', int(s.value('few_body_groups_formed')) >= 1,
            True, 'equal')
    t.check('stars in the snapshot', s.n, 12, 'equal')


def test_fewbody_small_n(t):
    """With only three bodies an unstable triple is still made a group (there
    is no lower limit on the number of bodies since 26 Dec 2026; there was
    one, which left it in the main integration), and is integrated correctly."""
    m, pos, vel = pythagorean()
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('pyth3', 'ics.dat', run__tend=10 * TUNIT, run__tout=TUNIT,
              output__tsnap=TUNIT)
    s = r.last
    t.check('few-body groups formed', int(s.value('few_body_groups_formed')) >= 1, True,
            'equal')
    t.check('energy error', energy_error(s), 1e-4)


def test_triple_frozen(t):
    """A stable hierarchical triple: frozen as two Kepler orbits (even
    with only three bodies, because a frozen triple always pays)."""
    m1, p1, v1, pin = binary(1.0, 1.0, 1.0e-4, 0.0)
    # outer star on a circular orbit of radius 5e-3 pc about the binary
    mt = 3.0
    rout = 5.0e-3
    vout = np.sqrt(G * mt / rout)
    pos = np.vstack([p1 - np.array([rout / 3, 0, 0]), [[2 * rout / 3, 0, 0]]])
    vel = np.vstack([v1 - np.array([0, vout / 3, 0]), [[0, 2 * vout / 3, 0]]])
    pout = 2 * np.pi * np.sqrt(rout ** 3 / mt) * TUNIT
    t.write_ics('ics.dat', [1.0, 1.0, 1.0], pos, vel)
    r = t.run('trip', 'ics.dat', run__tend=4 * pout, run__tout=pout / 4,
              output__tsnap=pout)
    s = r.last
    t.check('triples frozen', int(s.value('triples_frozen')), 1, 'equal')
    t.check('energy error', energy_error(s), 1e-3)
    sep = np.linalg.norm(s.pos[0] - s.pos[1])
    t.check('inner separation / a - 1', sep / 1.0e-4 - 1, 1e-3)


def test_plummer_direct(t):
    """256-star Plummer sphere for 2 Myr by direct summation."""
    m, pos, vel = plummer(256)
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('plum', 'ics.dat', run__tend=2.0)
    s = r.last
    t.check('energy error', energy_error(s), 1e-5)
    t.check('virial ratio - 0.5', s.value('virial_ratio') - 0.5, 0.1)
    t.check('stars in the snapshot', s.n, 256, 'equal')


def test_plummer_neighbours(t):
    """The same with the Ahmad-Cohen neighbour scheme."""
    m, pos, vel = plummer(256)
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('plac', 'ics.dat', run__tend=2.0, neighbours__useac=True)
    s = r.last
    t.check('energy error', energy_error(s), 1e-4)
    t.check('neighbour_scheme in physics', 'neighbour_scheme' in s.header['physics'],
            True, 'equal')


def test_plummer_tree(t):
    """The same with the Barnes-Hut tree."""
    m, pos, vel = plummer(256)
    t.write_ics('ics.dat', m, pos, vel)
    r = tree_run(t, 'pltr', 'ics.dat', run__tend=2.0)
    t.check('energy error', energy_error(r.last), 1e-4)


def tree_run(t, runid, icfile, **changes):
    """t.run with the tree on; a test is skipped if the executable has no tree."""
    try:
        return t.run(runid, icfile, tree__usetree=True, **changes)
    except Failed as err:
        if 'tree is not in this version' in str(err):
            raise Skipped('this executable has no tree')
        raise


def test_tree_threads(t):
    """The tree is built in parallel, but the build must give the same tree
    as a serial one, and every walk is serial: so a tree run with one thread
    and one with two must be identical, to the last digit."""
    m, pos, vel = plummer(800, seed=3)
    t.write_ics('ics.dat', m, pos, vel)
    one = tree_run(t, 'one', 'ics.dat', threads=1, run__tend=0.25, computing__nompj=64).last
    two = tree_run(t, 'two', 'ics.dat', threads=2, run__tend=0.25, computing__nompj=64).last
    t.check('largest position difference, 1 and 2 threads (pc)',
            np.abs(one.pos - two.pos).max(), 1e-15)
    t.check('energy error', energy_error(two), 1e-4)


def test_restart_tree(t):
    """A tree run restarted half way ends exactly where the unbroken run ends
    (the tree is rebuilt at the start of every output interval)."""
    m, pos, vel = plummer(300, seed=6)
    t.write_ics('ics.dat', m, pos, vel)
    ref = tree_run(t, 'ref', 'ics.dat', run__tend=1.0, output__trestart=0.5).last
    tree_run(t, 'rst', 'ics.dat', run__tend=0.5, output__trestart=0.5)
    s = tree_run(t, 'rst', 'ics.dat', run__tend=1.0, output__trestart=0.5,
                 run__restart=True).last
    t.check('largest position difference (pc)', np.abs(s.pos - ref.pos).max(), 1e-9)


def test_tree_binaries(t):
    """A Plummer sphere with 20 hard binaries, with the tree: groups are
    closed and opened (which invalidates and rebuilds the tree) and their
    perturbations come from the tree. Compared with the same run by direct
    summation."""
    rng = np.random.default_rng(11)
    m, pos, vel = plummer(400, seed=7)
    mb, pb, vb = [], [], []
    for k in range(20):
        mk, pk, vk, _ = binary(1.0, 0.5, 10 ** rng.uniform(-4.5, -3.5), rng.uniform(0, 0.7))
        mb += list(mk)
        pb += list(pk + pos[k])
        vb += list(vk + vel[k])
    m = np.concatenate([mb, m[20:]])
    pos = np.vstack([pb, pos[20:]])
    vel = np.vstack([vb, vel[20:]])
    t.write_ics('ics.dat', m, pos, vel)
    tr = tree_run(t, 'tree', 'ics.dat', run__tend=1.0).last
    di = t.run('dir', 'ics.dat', run__tend=1.0).last
    t.check('energy error with the tree', energy_error(tr), 1e-3)
    t.check('groups closed with the tree', int(tr.value('binaries_closed')) >= 20, True, 'equal')
    t.check('stars in the snapshot', tr.n, 420, 'equal')
    t.check('half-mass radius, tree / direct - 1',
            tr.value('lagrangian_radii_10_50_90_pc')[1] /
            di.value('lagrangian_radii_10_50_90_pc')[1] - 1, 0.05)


def test_plummer_tide(t):
    """The same in the solar-neighbourhood tidal field: Jacobi energy."""
    m, pos, vel = plummer(256)
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('pltd', 'ics.dat', run__tend=2.0, tides__tidal='solar')
    s = r.last
    t.check('Jacobi energy error', energy_error(s), 1e-5)
    t.check('tidal keys in the header', 'tidal_omega_km_s_kpc' in s.header, True, 'equal')


def test_header_flexible(t):
    """Header keys come and go with the physics; unknown keys and extra
    columns in an initial conditions file are ignored."""
    m, pos, vel = plummer(64)
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('hdr', 'ics.dat', run__tend=0.25)
    s = r.last
    t.check('no tidal keys without a tide', 'tidal_omega_km_s_kpc' in s.header,
            False, 'equal')
    t.check("'physics' key present", 'physics' in s.header, True, 'equal')
    # a snapshot (11 columns, many keys) with a made-up key and column added
    lines = open(r.snaps[-1]).read().split('\n')
    out = []
    for line in lines:
        if line.startswith('# columns'):
            line += ' luminosity'
        elif line.startswith('# end_header'):
            out.append('# stellar_evolution             = made_up_for_the_test')
        elif line and not line.startswith('#'):
            line += '  1.0'
        out.append(line)
    with open(os.path.join(t.dir, 'ics2.dat'), 'w') as f:
        f.write('\n'.join(out))
    r2 = t.run('hdr2', 'ics2.dat', run__tend=0.5)
    s2 = r2.last
    t.check('run from the changed snapshot: stars', s2.n, 64, 'equal')
    t.check('run from the changed snapshot: time', s2.time - 0.5, 1e-9)


def test_merger(t):
    """Two stars collide head on and merge; a third star looks on."""
    m = np.array([1.0, 2.0, 0.5])
    pos = np.array([[2.0e-4, 0, 0], [-1.0e-4, 0, 0], [0, 0.05, 0]])
    vel = np.array([[-2.0, 0, 0], [1.0, 0, 0], [0, 0, 0.0]])
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('mrg', 'ics.dat', run__tend=0.01, run__tout=0.0025,
              output__tsnap=0.0025, collisions__rcoll=10.0)
    s = r.last
    t.check('stars in the snapshot', s.n, 2, 'equal')
    t.check('total mass - 3.5', s.m.sum() - 3.5, 1e-12)
    t.check('mergers in the header', int(s.value('mergers')), 1, 'equal')
    # (the limits allow for the plunge: just before they merge the stars
    # have about 700 times the kinetic energy that the system has in total,
    # so an error of 1e-6 in the plunge is 1e-3 of the total)
    t.check('energy error (with merger energy)', energy_error(s), 2e-3)
    mom = (s.m[:, None] * s.vel).sum(axis=0)
    t.check('total momentum (Msun km/s)', np.abs(mom).max(), 1e-5)
    mfile = r.file('_mergers.dat')
    nlines = 0
    if os.path.exists(mfile):
        nlines = sum(1 for line in open(mfile) if line.strip() and not line.startswith('#'))
    t.check('lines in the merger file', nlines, 1, 'equal')
    t.check("'** MERGER' on the screen", '** MERGER' in r.log, True, 'equal')
    t.check('merged star keeps id 2', 2 in list(s.id), True, 'equal')


def test_merger_off(t):
    """With mergers off a collision stops the run with an alert."""
    m = np.array([1.0, 2.0, 0.5])
    pos = np.array([[2.0e-4, 0, 0], [-1.0e-4, 0, 0], [0, 0.05, 0]])
    vel = np.array([[-2.0, 0, 0], [1.0, 0, 0], [0, 0, 0.0]])
    t.write_ics('ics.dat', m, pos, vel)
    try:
        t.run('mrgoff', 'ics.dat', run__tend=0.01, run__tout=0.0025,
              output__tsnap=0.0025, collisions__rcoll=10.0, collisions__mergers=False)
        stopped = False
    except Failed as err:
        stopped = 'STELLAR COLLISION' in str(err) or 'stopped' in str(err)
    t.check('run stopped at the collision', stopped, True, 'equal')


def test_restart(t):
    """A run stopped half way and restarted ends where the unbroken run does."""
    m, pos, vel = plummer(128, seed=5)
    t.write_ics('ics.dat', m, pos, vel)
    ref = t.run('ref', 'ics.dat', run__tend=1.0, output__trestart=0.5).last
    t.run('rst', 'ics.dat', run__tend=0.5, output__trestart=0.5)
    r = t.run('rst', 'ics.dat', run__tend=1.0, output__trestart=0.5, run__restart=True)
    s = r.last
    t.check('time reached - 1 Myr', s.time - 1.0, 1e-9)
    t.check('largest position difference (pc)', np.abs(s.pos - ref.pos).max(), 1e-9)
    t.check('energy error difference', energy_error(s) - energy_error(ref), 1e-9)


def test_restart_neighbours(t):
    """The same with the neighbour scheme (lists are in the restart file)."""
    m, pos, vel = plummer(256, seed=5)   # at least NACMIN (200), or the scheme is off
    t.write_ics('ics.dat', m, pos, vel)
    ac = dict(neighbours__useac=True, output__trestart=0.5)
    ref = t.run('ref', 'ics.dat', run__tend=1.0, **ac).last
    t.run('rst', 'ics.dat', run__tend=0.5, **ac)
    s = t.run('rst', 'ics.dat', run__tend=1.0, run__restart=True, **ac).last
    t.check('largest position difference (pc)', np.abs(s.pos - ref.pos).max(), 1e-9)


def test_ensemble(t):
    """An ensemble of three runs, each with its own output files; then two
    more members are added to it."""
    for k in (1, 2, 3):
        m, pos, vel = plummer(32, seed=10 + k)
        t.write_ics('ics_e%03d.dat' % k, m, pos, vel)
    r = t.run('ens', 'ics.dat', need_snaps=False, run__tend=0.5, run__nensemble=3,
              run__nparallel=3)
    t.check("'3 of 3 members ran to the end'", '3 of 3 members ran to the end' in r.log,
            True, 'equal')
    ends = []
    for k in (1, 2, 3):
        member = RunResult(t.dir, 'ens_e%03d' % k)
        member.read()
        t.check('member %d: snapshots' % k, len(member.snaps), 3, 'equal')
        if member.snaps:
            s = member.last
            t.check('member %d: ensemble_member in header' % k,
                    int(s.value('ensemble_member')), k, 'equal')
            t.check('member %d: energy error' % k, energy_error(s), 1e-4)
            ends.append(s.pos[0, 0])
        t.check('member %d: its own log file' % k,
                os.path.exists(member.file('.log')), True, 'equal')
    t.check('members differ from each other', len(set(ends)), 3, 'equal')
    # add two members to the ensemble: only the new ones should be run
    before = os.path.getmtime(RunResult(t.dir, 'ens_e001').file('.log'))
    for k in (4, 5):
        m, pos, vel = plummer(32, seed=10 + k)
        t.write_ics('ics_e%03d.dat' % k, m, pos, vel)
    r = t.run('ens', 'ics.dat', need_snaps=False, run__tend=0.5, run__nensemble=5,
              run__nparallel=3)
    t.check("adding members: '2 of 2 members ran to the end'",
            '2 of 2 members ran to the end' in r.log, True, 'equal')
    t.check('adding members: member 1 was left alone',
            os.path.getmtime(RunResult(t.dir, 'ens_e001').file('.log')) == before,
            True, 'equal')
    new = RunResult(t.dir, 'ens_e005')
    new.read()
    t.check('adding members: member 5 has snapshots', len(new.snaps), 3, 'equal')


# ---- regularised groups (src/ar.c) ---------------------------------
def orbit_elements(m1, m2, x1, x2, v1, v2):
    """Semi-major axis (pc) and eccentricity of two stars (km/s, pc)."""
    mt = m1 + m2
    rr = x1 - x2
    vr = v1 - v2
    e = 0.5 * vr @ vr - G * mt / np.linalg.norm(rr)
    a = -G * mt / (2 * e)
    h = np.cross(rr, vr)
    return a, np.sqrt(max(0.0, 1 - h @ h / (G * mt * a)))


def flyby():
    """A binary (a = 1e-4 pc, e = 0.5, tilted) and a star passing 5e-4 pc
    from it at 10 km/s: a perturbation of a few times 1e-3 at closest, so
    the binary is a regularised pair throughout, and not chaotic, so a
    very accurate direct run is a good reference."""
    m, pos, vel, period = binary(1.0, 1.0, 1.0e-4, 0.5)
    th = 0.7
    rot = np.array([[1, 0, 0], [0, np.cos(th), -np.sin(th)], [0, np.sin(th), np.cos(th)]])
    pos = pos @ rot.T
    vel = vel @ rot.T
    m = np.concatenate([m, [1.0]])
    pos = np.vstack([pos, [-0.02, 5.0e-4, 0.0]])
    vel = np.vstack([vel, [10.0, 0.0, 0.0]])
    pos -= (m[:, None] * pos).sum(0) / m.sum()
    vel -= (m[:, None] * vel).sum(0) / m.sum()
    return m, pos, vel


def test_perturbed_flyby(t):
    """A star flies past a binary: the binary as a regularised pair with
    one perturber, compared with a very accurate direct integration (no
    binary treatment). The binary's orbit after the flyby and the
    deflection of the star must both agree."""
    m, pos, vel = flyby()
    t.write_ics('ics.dat', m, pos, vel)
    tend = 0.004
    ref = t.run('ref', 'ics.dat', run__tend=tend, run__tout=tend / 4, output__tsnap=tend,
                binaries__closebinaries=False, integrator__eta=0.001,
                integrator__etap=0.005).last
    # gclose, gopen tiny: the pair is regularised all the time, never Kepler
    ar = t.run('ar', 'ics.dat', run__tend=tend, run__tout=tend / 4, output__tsnap=tend,
               binaries__gclose=1e-12, binaries__gopen=1e-11).last
    res = []
    for s in (ref, ar):
        o = np.argsort(s.id)
        x, v = s.pos[o], s.vel[o]
        a, e = orbit_elements(1.0, 1.0, x[0], x[1], v[0], v[1])
        res.append((a, e, v[2]))
    t.check('regularised groups formed', int(ar.value('few_body_groups_formed')) >= 1,
            True, 'equal')
    t.check('semi-major axis, regularised / reference - 1', res[1][0] / res[0][0] - 1, 1e-6)
    t.check('eccentricity, regularised - reference', res[1][1] - res[0][1], 1e-6)
    t.check("passing star's velocity difference (km/s)",
            np.linalg.norm(res[1][2] - res[0][2]), 1e-5)
    t.check('energy error', energy_error(ar), 1e-6)


def test_triple_regularised(t):
    """A stable hierarchical triple that is NOT frozen (gclose tiny), so it
    is integrated as a regularised group of three for 20 outer orbits,
    among distant onlookers (so that it pays)."""
    m1, p1, v1, pin = binary(1.0, 1.0, 1.0e-4, 0.3)
    mt = 3.0
    rout = 1.0e-3
    vout = np.sqrt(G * mt / rout)
    pos = np.vstack([p1 - np.array([rout / 3, 0, 0]), [[2 * rout / 3, 0, 0]]])
    vel = np.vstack([v1 - np.array([0, vout / 3, 0]), [[0, 2 * vout / 3, 0]]])
    pout = 2 * np.pi * np.sqrt(rout ** 3 / mt) * TUNIT
    rng = np.random.default_rng(3)
    far = np.array([5.0 * sphere_point(rng) for _ in range(12)])
    m = np.concatenate([[1.0, 1.0, 1.0], np.full(12, 0.01)])
    pos = np.vstack([pos, far])
    vel = np.vstack([vel, np.zeros((12, 3))])
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('trreg', 'ics.dat', run__tend=20 * pout, run__tout=pout, output__tsnap=pout,
              binaries__gclose=1e-15, binaries__gopen=1e-14)
    s = r.last
    o = np.argsort(s.id)
    a, e = orbit_elements(1.0, 1.0, s.pos[o][0], s.pos[o][1], s.vel[o][0], s.vel[o][1])
    t.check('regularised groups formed', int(s.value('few_body_groups_formed')) >= 1,
            True, 'equal')
    t.check('triples frozen', int(s.value('triples_frozen')), 0, 'equal')
    t.check('energy error', energy_error(s), 1e-8)
    # the inner orbit only changes by the (small) secular effect of the outer star
    t.check('inner semi-major axis / start - 1', a / 1.0e-4 - 1, 1e-3)


def test_eccentric_plunge(t):
    """A binary with e = 0.9999 (pericentre 1e-8 pc, 2 solar radii) whose
    apocentre reaches out towards a third star: too perturbed at apocentre
    to be a Kepler binary, and so tight at pericentre that the main
    integrator cannot follow it. It is regularised while it plunges (gamma
    from its current separation)."""
    a, ecc = 1.0e-4, 0.9999
    m, pos, vel, period = binary(1.0, 1.0, a, ecc)
    m = np.concatenate([m, [1.0], np.full(12, 0.01)])
    rng = np.random.default_rng(5)
    pos = np.vstack([pos, [[0.0, 1.2e-3, 0.0]], [5.0 * sphere_point(rng) for _ in range(12)]])
    vel = np.vstack([vel, [[0.0, 0.0, 0.0]], np.zeros((12, 3))])
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('plunge', 'ics.dat', run__tend=10 * period, run__tout=period,
              output__tsnap=period)
    s = r.last
    t.check('regularised groups formed', int(s.value('few_body_groups_formed')) >= 1,
            True, 'equal')
    t.check('energy error', energy_error(s), 1e-6)


def test_hyperbolic_plunge(t):
    """Two stars on an unbound orbit pass within 1e-8 pc (2 solar
    radii) of each other. Directly integrated the steps would have to
    be shorter than the shortest level; as a regularised (unbound) pair
    the encounter is easy."""
    m = np.concatenate([[1.0, 1.0], np.full(12, 0.01)])
    b = 1.0e-8
    vinf = 5.0
    # start 1e-3 pc apart: impact parameter for a pericentre q is
    # b^2 = q^2 + 2 G M q / v^2
    q = b
    bimp = np.sqrt(q * q + 2 * G * 2.0 * q / vinf ** 2)
    rng = np.random.default_rng(9)
    pos = np.vstack([[[-5.0e-4, bimp / 2, 0], [5.0e-4, -bimp / 2, 0]],
                     [5.0 * sphere_point(rng) for _ in range(12)]])
    vel = np.vstack([[[vinf / 2, 0, 0], [-vinf / 2, 0, 0]], np.zeros((12, 3))])
    t.write_ics('ics.dat', m, pos, vel)
    tend = 3 * 1.0e-3 / (vinf / 0.9778)
    r = t.run('hyp', 'ics.dat', run__tend=tend, run__tout=tend / 3, output__tsnap=tend / 3)
    s = r.last
    t.check('regularised groups formed', int(s.value('few_body_groups_formed')) >= 1,
            True, 'equal')
    t.check('energy error', energy_error(s), 1e-6)
    t.check('steps held at kmax', 'steps held at kmax' in r.log and
            any(int(x) > 0 for x in re.findall(r'steps held at kmax this interval (\d+)', r.log)),
            False, 'equal')


def test_restart_regularised(t):
    """A restart in the middle of a run with regularised groups ends exactly
    where the unbroken run does (their state, perturber lists and step
    horizons are all made again in the same way)."""
    rng = np.random.default_rng(21)
    m, pos, vel = plummer(100, seed=13)
    mb, pb, vb = [], [], []
    for k in range(30):
        mk, pk, vk, _ = binary(0.6, 0.4, 10 ** rng.uniform(-3.5, -2.5), rng.uniform(0, 0.9))
        mb += list(mk)
        pb += list(pk + pos[k])
        vb += list(vk + vel[k])
    m = np.concatenate([mb, m[30:]])
    pos = np.vstack([pb, pos[30:]])
    vel = np.vstack([vb, vel[30:]])
    t.write_ics('ics.dat', m, pos, vel)
    ref = t.run('ref', 'ics.dat', run__tend=0.5, output__trestart=0.25).last
    t.run('rst', 'ics.dat', run__tend=0.25, output__trestart=0.25)
    s = t.run('rst', 'ics.dat', run__tend=0.5, output__trestart=0.25, run__restart=True).last
    t.check('regularised groups formed', int(ref.value('few_body_groups_formed')) >= 1,
            True, 'equal')
    t.check('largest position difference (pc)', np.abs(s.pos - ref.pos).max(), 1e-12)
    t.check('energy error', energy_error(ref), 1e-6)


# ----------------------------------------------------------------------
# tests added after the code audit of 23 December 2026 (one per finding the
# tests had not caught; the set-ups follow the audit's check_findings.py).
# These run with collisions ON where it matters: DEFAULTS has rcoll = 0.
AU = 1 / 206264.806
RSUN = 6.957e8 / PC


def _pair(a_au, q_rsun, mass, offset=0.0):
    """Equal-mass binary at apocentre with pericentre q_rsun: (m, pos, vel), period."""
    a = a_au * AU
    m, p, v, per = binary(mass, mass, a, 1 - q_rsun * RSUN / a)
    return (m, p + np.array([0, 0, offset]), v), per


def _onlookers(n=20, r=5.0, seed=1):
    rng = np.random.default_rng(seed)
    return (np.full(n, 0.01), np.array([r * sphere_point(rng) for _ in range(n)]),
            np.zeros((n, 3)))


def _join(*sets):
    return [np.concatenate([x[0] for x in sets])] + [np.vstack([x[k] for x in sets])
                                                     for k in (1, 2)]


def _hermite(t, runid, limit=None, **changes):
    """Run hermite without raising on failure: (exit status, screen output)."""
    import resource
    import signal
    pfile = t.write_params(runid, 'ics.dat', **changes)

    def pre():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (limit, limit))
    r = subprocess.run([t.hermite, os.path.basename(pfile)], cwd=t.dir, text=True,
                       capture_output=True, preexec_fn=pre if limit else None)
    return r.returncode, r.stdout


def test_two_mergers_one_block(t):
    """Two binaries with pericentres inside rcoll merge in the same block: both
    mergers happen and the run goes on (it used to stop: a group left with one
    star was integrated again)."""
    (s1, per), (s2, _) = _pair(100, 5, 0.5), _pair(100, 5, 0.5, 0.5)
    t.write_ics('ics.dat', *_join(s1, s2, _onlookers(seed=3)))
    r = t.run('mm', 'ics.dat', run__tend=20 * per, run__tout=2 * per, output__tsnap=2 * per,
              collisions__rcoll=10.0)
    t.check('mergers', r.log.count('MERGER'), 2, 'equal')
    t.check('stars left', len(r.last.m), 22, 'equal')      # (4 + 20 onlookers - 2)


def test_collision_any_tout(t):
    """A binary whose pericentre is inside rcoll collides whatever tout is (it
    used to be made a Kepler binary, never to collide, unless tout was P/2)."""
    s, per = _pair(100, 5, 1.0)
    t.write_ics('ics.dat', *_join(s, _onlookers()))
    for div in (4, 20):
        r = t.run('c%d' % div, 'ics.dat', run__tend=10 * per, run__tout=per / div,
                  output__tsnap=per, collisions__rcoll=10.0)
        t.check('mergers with tout = P/%d' % div, r.log.count('MERGER'), 1, 'equal')


def test_pericentre_landing(t):
    """A regularised pair whose stretch ends exactly at a 5 Rsun pericentre of a
    20 AU orbit keeps its energy (the last Taylor step gave dE/E = 1.2e-3)."""
    s, per = _pair(20, 5, 1.0)
    t.write_ics('ics.dat', *_join(s, _onlookers()))
    r = t.run('lp', 'ics.dat', run__tend=2 * per, run__tout=per / 2, output__tsnap=per / 2,
              binaries__gclose=1e-30, binaries__gopen=2e-30)
    t.check('energy error', energy_error(r.last), 1e-6)


def test_restart_changed_tout(t):
    """A restart with a different tout is refused, naming tout (times used to be
    wrong and snapshots overwritten)."""
    t.write_ics('ics.dat', *plummer(100, 0.5, 0.5))
    kw = dict(output__trestart=0.5, output__tsnap=0.5)
    rc, log = _hermite(t, 'x', run__tend=1.0, run__tout=0.25, **kw)
    t.check('first run finished', rc, 0, 'equal')
    rc, log = _hermite(t, 'x', run__tend=3.0, run__tout=0.125, run__restart=True, **kw)
    t.check('restart with tout 0.125 refused', rc != 0 and 'ERROR: tout' in log, True, 'equal')
    rc, log = _hermite(t, 'x', run__tend=2.0, run__tout=0.25, run__restart=True, **kw)
    t.check('restart with the same tout runs', rc, 0, 'equal')


def test_restart_full_disk(t):
    """A restart file that cannot be written in full leaves the old one usable,
    and says so (it used to be replaced by a truncated file, silently)."""
    t.write_ics('ics.dat', *plummer(400, 0.5, 0.5))
    kw = dict(run__tout=0.25, output__trestart=0.25, output__tsnap=0.0)
    _hermite(t, 'x', run__tend=0.25, **kw)
    f = os.path.join(t.dir, 'x_restart.bin')
    size = os.path.getsize(f)
    rc, log = _hermite(t, 'x', run__tend=0.5, run__restart=True, limit=size // 2, **kw)
    t.check('warning given', 'could not be written in full' in log, True, 'equal')
    t.check('restart file kept (bytes)', os.path.getsize(f), size, 'equal')
    rc, log = _hermite(t, 'x', run__tend=1.0, run__restart=True, **kw)
    t.check('the kept file restarts', rc, 0, 'equal')


def test_ensemble_unfinished(t):
    """An ensemble member that did not finish is reported as unfinished, not
    counted as run (its log used to be enough)."""
    for i in (1, 2):
        t.write_ics('ics_e%03d.dat' % i, *plummer(100, 0.5, 0.5, i))
    t.write_ics('ics.dat', *plummer(100, 0.5, 0.5, 1))
    pf = t.write_params('e', 'ics.dat', run__nensemble=2, run__tend=0.5, run__tout=0.25)
    subprocess.run([t.hermite, os.path.basename(pf)], cwd=t.dir, capture_output=True)
    log2 = os.path.join(t.dir, 'e_e002.log')
    lines = open(log2).read().split('\n')
    with open(log2, 'w') as f:                          # as if killed part way
        f.write('\n'.join(x for x in lines if 'finished at t' not in x))
    t.write_ics('ics_e003.dat', *plummer(100, 0.5, 0.5, 3))
    pf = t.write_params('e', 'ics.dat', run__nensemble=3, run__tend=0.5, run__tout=0.25)
    r = subprocess.run([t.hermite, os.path.basename(pf)], cwd=t.dir, capture_output=True,
                       text=True)
    t.check('member 2 reported unfinished', bool(re.search(r'member +2 +unfinished', r.stdout)),
            True, 'equal')
    t.check('member 3 run', os.path.exists(os.path.join(t.dir, 'e_e003.log')), True, 'equal')


def test_restart_no_duplicates(t):
    """A restart from an earlier restart file drops the later rows of the
    analysis file before appending (rows used to be duplicated)."""
    t.write_ics('ics.dat', *plummer(100, 0.5, 0.5))
    kw = dict(run__tout=0.25, analysis__tana=0.25, output__tsnap=0.5)
    _hermite(t, 'x', run__tend=1.0, output__trestart=1.0, **kw)
    rst, keep = os.path.join(t.dir, 'x_restart.bin'), os.path.join(t.dir, 'keep.bin')
    shutil.copy(rst, keep)
    _hermite(t, 'x', run__tend=2.0, run__restart=True, output__trestart=0.0, **kw)
    shutil.copy(keep, rst)
    _hermite(t, 'x', run__tend=3.0, run__restart=True, output__trestart=0.0, **kw)
    tt = [float(x.split()[0]) for x in open(os.path.join(t.dir, 'x_ana_lagrangian.dat'))
          if x[0] != '#']
    t.check('repeated times', len(tt) - len(set(tt)), 0, 'equal')
    t.check('times in order', bool(np.all(np.diff(tt) > 0)), True, 'equal')


def test_input_checks(t):
    """Bad stars are refused with an error that names the problem (zero mass is
    allowed)."""
    m, p, v = plummer(20, 0.5, 0.5)
    cases = {'two stars have the id': lambda q: q.__setitem__(3, q[0]),
             'negative mass': None, 'same position': None}
    for what in cases:
        mm, pp, vv = m.copy(), p.copy(), v.copy()
        ids = None
        if what == 'negative mass':
            mm[3] = -1.0
        elif what == 'same position':
            pp[1] = pp[0]
        t.write_ics('ics.dat', mm, pp, vv)
        if what == 'two stars have the id':
            txt = open(os.path.join(t.dir, 'ics.dat')).read().split('\n')
            k = [i for i, x in enumerate(txt) if x and x[0] != '#']
            txt[k[3]] = ('%10d' % 1) + txt[k[3]][10:]
            open(os.path.join(t.dir, 'ics.dat'), 'w').write('\n'.join(txt))
        rc, log = _hermite(t, 'x', run__tend=0.25)
        t.check('refused: ' + what, rc != 0 and what in log, True, 'equal')
    mm = m.copy()
    mm[3] = 0.0
    t.write_ics('ics.dat', mm, p, v)
    rc, log = _hermite(t, 'x0', run__tend=0.25)
    t.check('zero mass runs', rc, 0, 'equal')


def test_systems_agree(t):
    """The cluster with each bound system as one body: the code's header and
    hendosanalysis.py agree, and both stars of an escaping binary count as
    unbound."""
    import hendosanalysis as ha
    rng = np.random.default_rng(5)
    m, pos, vel = plummer(100, 0.5, 0.5, seed=7)
    mb, pb, vb = [], [], []
    for k in range(30):
        mk, pk, vk, _ = binary(0.3, 0.2, 10 ** rng.uniform(-3.5, -2.5), rng.uniform(0, 0.9))
        mb += list(mk)
        pb += list(pk + pos[k])
        vb += list(vk + vel[k])
    me, pe, ve, _ = binary(0.5, 0.5, 50 * AU, 0.0)
    m = np.concatenate([mb, m[30:], me])
    pos = np.vstack([pb, pos[30:], pe + [20, 0, 0]])
    vel = np.vstack([vb, vel[30:], ve + [3, 0, 0]])
    t.write_ics('ics.dat', m, pos, vel)
    r = t.run('s', 'ics.dat', run__tend=0.5, run__tout=0.25, output__tsnap=0.25)
    s = r.last
    py = ha.systems_summary(s)
    t.check('virial ratio of systems, code - Python', s.value('virial_ratio_systems') - py['q'],
            1e-8)
    t.check('binaries, code - Python', int(s.value('systems_binaries')) - py['binaries'], 0,
            'equal')
    e = ha.system_specific_energy(s)[np.isin(s.id, [len(m) - 1, len(m)])]
    t.check('escaping binary: stars counted bound', int((e < 0).sum()), 0, 'equal')


def test_star_through_binary_com(t):
    """With mergers off, a test particle (mass 0, so the binary stays a
    Kepler binary; fewbody off, so it is not taken into a group with it)
    flying through a 100 AU binary's centre of mass, far from both stars, is
    not a collision (it used to stop the run: review, 28 Dec 2026)."""
    mk, pk, vk, per = binary(0.5, 0.5, 100 * AU, 0.0)
    om, op, ov = _onlookers()
    p0 = np.array([[0.0, 0.0, -0.01]])                     # 0.01 pc below, on the axis
    v0 = np.array([[0.0, 0.0, 5.0]])                       # 5 km/s up the axis
    t.write_ics('ics.dat', np.concatenate([mk, [0.0], om]), np.vstack([pk, p0, op]),
                np.vstack([vk, v0, ov]))
    rc, log = _hermite(t, 'x', run__tend=0.01, run__tout=0.001, collisions__rcoll=10.0,
                       collisions__mergers=False, binaries__fewbody=False)
    t.check('run not stopped', rc == 0 and 'STELLAR COLLISION' not in log, True, 'equal')


def test_ensemble_summary(t):
    """The ensemble summary has one column per value even when a quantity
    gives different values for different members (its rows used to be out
    of step with the header: review, 28 Dec 2026)."""
    import hendosanalysis as ha
    import hendosensemble as he
    from hendosio import Ensemble
    for i in (1, 2):
        t.write_ics('ics_e%03d.dat' % i, *plummer(50, 0.5, 0.5, i))
    t.write_ics('ics.dat', *plummer(50, 0.5, 0.5, 1))
    pf = t.write_params('e', 'ics.dat', run__nensemble=2, run__tend=0.25, run__tout=0.25,
                        output__tsnap=0.25)
    subprocess.run([t.hermite, os.path.basename(pf)], cwd=t.dir, capture_output=True)

    @ha.quantity('test varying keys', 'a quantity with other keys for member 2')
    def _varying(snap):
        return {'a': 1.0} if snap.header.get('ensemble_member') == '1' else {'a': 1.0, 'b': 2.0}
    try:
        path = he.collate_summary(Ensemble(t.dir, 'e'), t.dir)
    finally:
        del ha.QUANTITIES['test varying keys']
    lines = [x.split() for x in open(path) if x.strip() and x[0] != '#']
    cols = [x for x in open(path) if x.startswith('# columns')][0].split('=', 1)[1].split()
    t.check('rows', len(lines), 2, 'equal')
    t.check('values in each row = columns', all(len(x) == len(cols) for x in lines), True, 'equal')
    k = cols.index('test_varying_keys_b')
    t.check('missing value is nan for member 1', lines[0][k].lower(), 'nan', 'equal')


def test_landing_no_hang(t):
    """A 240-star cluster with many regularised groups, found by the second
    audit (26 Dec 2026): with LANDTOL 1e-9 a group's landing asked for more
    than double precision can hold and the run hung just after 0.02 Myr. It
    must finish (in about 15 s; the limit is 300 s) with a good energy."""
    shutil.copy(os.path.join(HERE, 'data', 'landing_hang_240.dat'), os.path.join(t.dir, 'ics.dat'))
    pf = t.write_params('x', 'ics.dat', run__tend=0.2, run__tout=0.01, output__tsnap=0.2)
    try:
        r = subprocess.run([t.hermite, os.path.basename(pf)], cwd=t.dir, capture_output=True,
                           text=True, timeout=300)
        rc, log = r.returncode, r.stdout
    except subprocess.TimeoutExpired:
        rc, log = -1, ''
    t.check('finished (no hang)', rc, 0, 'equal')
    e = re.findall(r'largest energy error *(\S+)', log)
    t.check('largest energy error', float(e[-1]) if e else 1.0, 1e-6)


def test_tide_wide_binary(t):
    """In the solar tide a 3000 AU binary is not made a group (groups do not
    feel the tide inside), while a 100 AU one is."""
    for a_au, want in ((3000, 0), (100, 1)):
        mk, pk, vk, _ = binary(0.5, 0.5, a_au * AU, 0.5)
        t.write_ics('ics.dat', mk, pk, vk)
        r = t.run('w%d' % a_au, 'ics.dat', run__tend=0.5, run__tout=0.25, tides__tidal='solar')
        nc = int(r.last.value('binaries_closed') or 0) + int(r.last.value('few_body_groups_formed') or 0)
        t.check('%d AU binary grouped' % a_au, min(nc, 1), want, 'equal')


# ----------------------------------------------------------------------
def all_tests():
    tests = [(name[5:], fn) for name, fn in globals().items()
             if name.startswith('test_') and callable(fn)]
    return tests


def main():
    ap = argparse.ArgumentParser(description='HENDOS regression tests')
    ap.add_argument('--hermite', default=os.path.join(HERE, '..', 'run', 'hermite'),
                    help='the executable to test (default ../run/hermite)')
    ap.add_argument('--only', default='', help='only tests whose name contains this')
    ap.add_argument('--list', action='store_true', help='list the tests and stop')
    ap.add_argument('--keep', action='store_true', help='keep the working files')
    ap.add_argument('--dry', action='store_true',
                    help='write the input files of each test but run nothing')
    args = ap.parse_args()

    tests = [(n, f) for n, f in all_tests() if args.only in n]
    if args.list:
        for name, fn in tests:
            print('%-22s %s' % (name, ' '.join(fn.__doc__.split())))
        return 0
    hermite = os.path.abspath(args.hermite)
    if not args.dry and not os.path.exists(hermite):
        print('cannot find the executable %s - run make in HENDOS/run first' % hermite)
        return 2
    workdir = os.path.join(HERE, 'work')
    os.makedirs(workdir, exist_ok=True)

    npass = 0
    nskip = 0
    failed = []
    for name, fn in tests:
        t = Tester(name, hermite, workdir, args.dry)
        t0 = time.time()
        skipped = False
        try:
            fn(t)
        except Skipped as err:
            skipped = True
            t.lines.append('skip  ' + str(err))
        except Failed as err:
            t.ok = False
            t.lines.append('FAIL  ' + str(err))
        except Exception as err:                       # a broken test or output file
            t.ok = False
            t.lines.append('FAIL  %s: %s' % (type(err).__name__, err))
        verdict = 'SKIP' if skipped else ('PASS' if t.ok else 'FAIL')
        print('%-22s %s   %.1f s' % (name, verdict, time.time() - t0))
        for line in t.lines:
            print('    ' + line)
        if skipped:
            nskip += 1
        elif t.ok:
            npass += 1
        else:
            failed.append(name)
    print('-' * 70)
    print('%d of %d tests passed' % (npass, len(tests) - nskip)
          + ('  (%d skipped)' % nskip if nskip else ''))
    if failed:
        print('failed: ' + ', '.join(failed))
        print('working files are in %s' % workdir)
    elif not args.keep and not args.dry:
        shutil.rmtree(workdir)
    return 0 if not failed else 1


if __name__ == '__main__':
    sys.exit(main())
