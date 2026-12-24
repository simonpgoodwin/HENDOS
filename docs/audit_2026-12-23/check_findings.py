#!/usr/bin/env python3
"""
HENDOS audit - checks for the numbered findings in FINDINGS.md.

    cd HENDOS/run && make            (gcc; gfortran for makeics)
    python3 check_findings.py /path/to/HENDOS
    python3 check_findings.py /path/to/HENDOS --only 1 2 3
    python3 check_findings.py /path/to/HENDOS --work DIR     (default: ./check_work)

Each finding prints PRESENT (the fault is still there), OK (it is not seen) or
INFO (a choice of definition, or physics left out: numbers only, no verdict).
Nothing in HENDOS is changed; every file is written in the work directory.
Needs numpy, and scipy for 9. On the audited source every check that gives a
verdict says PRESENT. Exit status = number of findings PRESENT.
"""
import argparse
import glob
import os
import re
import resource
import shutil
import signal
import subprocess
import sys
import time

sys.dont_write_bytecode = True          # leave no __pycache__ in HENDOS
import numpy as np  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument('hendos')
ap.add_argument('--only', nargs='*', type=int)
ap.add_argument('--work', default='check_work')
args = ap.parse_args()
ROOT, WORK = os.path.abspath(args.hendos), os.path.abspath(args.work)
HERE = os.path.dirname(os.path.abspath(__file__))
EXE, MAKEICS = (os.path.join(ROOT, 'run', x) for x in ('hermite', 'makeics'))
sys.path[:0] = [os.path.join(ROOT, 'tests'), os.path.join(ROOT, 'analysis')]
import run_tests as rt  # noqa: E402
import hendosanalysis as ha  # noqa: E402
from hendosio import read_snapshot  # noqa: E402

os.environ['OMP_NUM_THREADS'] = '1'
AU = 1 / 206264.806
RSUN = 6.957e8 / 3.0856775814913673e16


# ---- helpers ---------------------------------------------------------
class Case:
    """One work directory with initial conditions in it."""

    def __init__(self, name, *sets):
        self.t = rt.Tester(name, EXE, WORK, False)
        self.dir = self.t.dir
        if sets:
            self.t.write_ics('ics.dat', *join(*sets))

    def run(self, runid='x', edit=None, limit=None, **kw):
        fn = self.t.write_params(runid, 'ics.dat', **kw)

        def pre():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (limit, limit))
        r = subprocess.run([EXE, os.path.basename(fn)], cwd=self.dir, text=True,
                           capture_output=True, preexec_fn=pre if limit else None)
        return r.returncode, r.stdout

    def snaps(self, runid='x'):
        return sorted(glob.glob(os.path.join(self.dir, runid + '_snap_*Myr.dat')))


def join(*s):
    return [np.concatenate([x[0] for x in s])] + [np.vstack([x[k] for x in s]) for k in (1, 2)]


def pair(a_au, q_rsun, mass, offset=0.0):
    """Equal-mass binary at apocentre: ((m, pos, vel), period in Myr)."""
    a = a_au * AU
    m, p, v, per = rt.binary(mass, mass, a, 1 - q_rsun * RSUN / a)
    return (m, p + np.array([0, 0, offset]), v), per


def onlookers(n=20, r=5.0, seed=1):
    rng = np.random.default_rng(seed)
    return np.full(n, 0.01), np.array([r * rt.sphere_point(rng) for _ in range(n)]), np.zeros((n, 3))


def derr(log):
    return float(re.findall(r'since start *(\S+)', log)[-1])


def primordial(nb=60, ns=40, seed=1):
    """Cool cluster, the first 2*nb stars being binaries of 5 to 300 AU."""
    rng = np.random.default_rng(seed)
    M, P, V = rt.plummer(nb + ns, 0.5, 0.5, seed)
    V = V * 0.7
    m, p, v = [], [], []
    for i in range(nb + ns):
        if i < nb:
            a = 10 ** rng.uniform(0.7, 2.5) * AU
            x = rt.sphere_point(rng)
            y = np.cross(x, rt.sphere_point(rng))
            y *= np.sqrt(rt.G * 0.5 / a) / np.linalg.norm(y)
            m += [0.25, 0.25]
            p += [P[i] + a * x / 2, P[i] - a * x / 2]
            v += [V[i] + y / 2, V[i] - y / 2]
        else:
            m.append(0.5)
            p.append(P[i])
            v.append(V[i])
    return (np.array(m), np.array(p), np.array(v)), (M, P, V)


# ---- the findings ----------------------------------------------------
def f1():
    """two binaries merging in the same block stop the run"""
    bad = False
    for a in (30, 100, 300):
        s = [pair(a, 5, 0.5, 0.5 * i) for i in range(2)]
        per = s[0][1]
        rc, log = Case('f1_%d' % a, s[0][0], s[1][0], onlookers(seed=3)).run(
            run__tend=20 * per, run__tout=2 * per, output__tsnap=2 * per, collisions__rcoll=10.0)
        print('     a = %d AU: %d mergers (should be 2), exit status %d (should be 0)'
              % (a, log.count('MERGER'), rc))
        bad |= rc != 0 or log.count('MERGER') != 2
    return bad


def f2():
    """a pair with pericentre inside rcoll never collides, depending on tout"""
    bad = False
    for a in (20, 100, 1000):
        for div in (2, 4, 20):
            s, per = pair(a, 5, 1.0)
            rc, log = Case('f2_%d_%d' % (a, div), s, onlookers()).run(
                run__tend=10 * per, run__tout=per / div, output__tsnap=per, collisions__rcoll=10.0)
            print('     a = %4d AU, tout = P/%-2d: mergers %d (should be 1)' % (a, div, log.count('MERGER')))
            bad |= log.count('MERGER') != 1
    return bad


def f3():
    """restart with a different tout gives wrong times"""
    bad = False
    for new in (0.125, 0.5):
        c = Case('f3_%g' % new, rt.plummer(100, 0.5, 0.5))
        kw = dict(output__trestart=0.5, output__tsnap=0.5)
        c.run(run__tend=1.0, run__tout=0.25, **kw)
        rc, log = c.run(run__tend=3.0, run__tout=new, run__restart=True, **kw)
        times = [float(x) for x in re.findall(r'---- t = *(\S+) Myr', log)]
        err = re.findall('ERROR.*', log)
        print('     restarted at 1.0 Myr, tout 0.25 -> %g: exit status %d, output times %s %s'
              % (new, rc, times[:3], err[:1]))
        ok = (rc == 0 and times and min(times) > 1.0) or (rc != 0 and any('tout' in e for e in err))
        bad |= not ok
    print('     (OK = correct times, or a refusal whose ERROR line names tout)')
    return bad


def f4():
    """a full disk replaces a good restart file with a truncated one"""
    c = Case('f4', rt.plummer(400, 0.5, 0.5))
    kw = dict(run__tout=0.25, output__trestart=0.25, output__tsnap=0.0)
    c.run(run__tend=0.25, **kw)
    f = os.path.join(c.dir, 'x_restart.bin')
    size = os.path.getsize(f)
    rc, log = c.run(run__tend=0.5, run__restart=True, limit=size // 2, **kw)
    warned = rc != 0 or bool(re.search('ERROR|WARNING.*restart', log))
    rc2, log2 = c.run(run__tend=1.0, run__restart=True, **kw)
    print('     restart file %d bytes before, %d after; exit status %d, problem reported: %s; '
          'file still usable: %s' % (size, os.path.getsize(f), rc, warned, rc2 == 0))
    return rc2 != 0 or not warned


def f5():
    """an ensemble member killed part way is skipped as 'already run'"""
    c = Case('f5')
    for i in (1, 2, 3):
        c.t.write_ics('ics_e%03d.dat' % i, *rt.plummer(300, 0.5, 0.3, i))
    fn = c.t.write_params('e', 'ics.dat', run__nensemble=3, run__tend=1.5, run__tout=0.25, output__tsnap=0.5)
    p = subprocess.Popen([EXE, fn], cwd=c.dir, stdout=subprocess.DEVNULL, start_new_session=True)
    t0 = time.time()
    while not c.snaps('e_e002') and time.time() - t0 < 60:
        time.sleep(0.01)
    os.killpg(p.pid, signal.SIGKILL)
    p.wait()
    r = subprocess.run([EXE, fn], cwd=c.dir, capture_output=True, text=True)
    n = [len(c.snaps('e_e00%d' % i)) for i in (1, 2, 3)]
    said = bool(re.search('(?i)(incomplete|interrupted|unfinished|not finish)', r.stdout))
    print('     snapshots of members 1, 2, 3 after running again: %s (should be 4, 4, 4); '
          'incomplete member reported: %s' % (n, said))
    return n[1] < 4 and not said


def f6():
    """energy jump when a regularised stretch ends at pericentre"""
    bad = False
    for f in (2.0, 1.99):
        s, per = pair(20, 5, 1.0)
        rc, log = Case('f6_%g' % f, s, onlookers()).run(
            run__tend=2 * per, run__tout=per / f, output__tsnap=per / f,
            binaries__gclose=1e-30, binaries__gopen=2e-30)
        e = derr(log)
        print('     tout = P/%-4g dE/E = %.1e' % (f, e))
        bad |= abs(e) > 1e-6
    return bad


def f7():
    """groups do not feel the Galactic tide internally"""
    for a_au in (3000, 20000):
        m, p, v, per = rt.binary(0.5, 0.5, a_au * AU, 0.5)
        c1, s1 = np.cos(1.0), np.sin(1.0)
        rot = np.array([[1, 0, 0], [0, c1, -s1], [0, s1, c1]])
        out = []
        for name, on in (('grouped', True), ('direct', False)):
            c = Case('f7_%d_%s' % (a_au, name), (m, p @ rot.T, v @ rot.T))
            c.run(run__tend=20.0, run__tout=0.5, output__tsnap=10.0, tides__tidal='solar',
                  binaries__closebinaries=on)
            s = read_snapshot(c.snaps()[-1])
            out.append(rt.orbit_elements(0.5, 0.5, s.pos[0], s.pos[1], s.vel[0], s.vel[1])[1])
        print('     a = %5d AU, e = 0.5, after 20 Myr: e grouped %.4f, direct %.4f' % (a_au, *out))
    return None


_prim = {}


def prim_run():
    if not _prim:
        stars, com = primordial()
        c = Case('f8_9', stars)
        rc, log = c.run(run__tend=0.02, run__tout=0.02, output__tsnap=0.02)
        _prim.update(com=com, log=log, snap=read_snapshot(c.snaps()[0]))
    return _prim


def f8():
    """virial ratio and total energy include the binaries' internal energy"""
    d = prim_run()
    M, P, V = d['com']
    i, j = np.triu_indices(len(M), 1)
    k = 0.5 * (M * (V ** 2).sum(1)).sum()
    w = -rt.G * (M[i] * M[j] / np.linalg.norm(P[i] - P[j], axis=1)).sum()
    s = d['snap']
    print('     virial ratio at t = 0: reported %.3f, with each binary as one body %.3f'
          % (s.value('virial_ratio'), -k / w))
    print('     total energy is %.1f times the energy of the cluster alone' % (s.value('energy_total') / (k + w)))
    return None


def f9():
    """the code and the Python tools give different velocity dispersions"""
    d = prim_run()
    code = float(re.findall(r'velocity dispersion\s+(\S+)', d['log'])[0])
    print('     same run, t = 0: code %.3f km/s, hendosanalysis %.3f km/s' % (code, ha.velocity_dispersion(d['snap'])))
    return None


def f10():
    """members of an escaping binary count as bound"""
    m, p, v, per = rt.binary(0.5, 0.5, 50 * AU, 0.0)
    c = Case('f10', rt.plummer(200, 0.5, 0.3), (m, p + [20, 0, 0], v + [3, 0, 0]))
    c.run(run__tend=2.0, run__tout=1.0, output__tsnap=1.0)
    s = read_snapshot(c.snaps()[-1])
    e = ha.specific_energy(s)[np.isin(s.id, [201, 202])]
    out = ha.bound_mass(s)
    print('     escaping binary (c.o.m. energy about +4.5 (km/s)^2): its stars have e = %.1f, %.1f' % tuple(e))
    print('     bound_mass gives %.1f of %.1f Msun' % (out, s.m.sum()))
    return bool((e < 0).any()) and out == s.m[ha.specific_energy(s) < 0].sum()


def f11():
    """restart from an earlier point duplicates rows in the analysis files"""
    c = Case('f11', rt.plummer(100, 0.5, 0.5))
    kw = dict(run__tout=0.25, analysis__tana=0.25, output__tsnap=0.5)
    c.run(run__tend=1.0, output__trestart=1.0, **kw)
    keep = os.path.join(c.dir, 'keep.bin')
    rst = os.path.join(c.dir, 'x_restart.bin')
    shutil.copy(rst, keep)
    c.run(run__tend=2.0, run__restart=True, output__trestart=0.0, **kw)   # goes on past the file, "crashes"
    shutil.copy(keep, rst)
    c.run(run__tend=3.0, run__restart=True, output__trestart=0.0, **kw)
    t = [float(x.split()[0]) for x in open(os.path.join(c.dir, 'x_ana_lagrangian.dat')) if x[0] != '#']
    print('     %d rows, %d distinct times, time runs backwards %d times'
          % (len(t), len(set(t)), int((np.diff(t) <= 0).sum())))
    return len(t) != len(set(t))


def makeics(name, seed=1, nens=1, edit=(), dist='plummer', n=50):
    """Run makeics on an edited copy of run/ics.nml: (exit status, output, directory)."""
    d = Case(name).dir
    text = open(os.path.join(ROOT, 'run', 'ics.nml')).read()
    subs = [(r"outfile = '[^']*'", "outfile = 'ic.dat'"), (r'(?m)^  n       = \d+', '  n       = %d' % n),
            (r'seed    = \d+', 'seed    = %d' % seed), (r'nensemble = 1 ', 'nensemble = %d ' % nens),
            (r"distribution = 'plummer'", "distribution = '%s'" % dist)] + list(edit)
    for a, b in subs:
        text, k = re.subn(a, b, text, count=1)
        assert k == 1, 'ics.nml has changed: cannot find ' + a
    open(os.path.join(d, 'i.nml'), 'w').write(text)
    r = subprocess.run([MAKEICS, 'i.nml'], cwd=d, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr, d


def f12():
    """seed 0 and negative seeds repeat ensemble members"""
    bad = False
    for seed in (0, -2):
        rc, out, d = makeics('f12_%d' % seed, seed=seed, nens=5)
        files = sorted(glob.glob(d + '/ic_e*.dat'))
        sets = {''.join(x for x in open(f) if x[0] != '#') for f in files}
        print('     seed %2d: %d files, %d different clusters, exit status %d' % (seed, len(files), len(sets), rc))
        bad |= len(sets) < len(files)
    return bad


def f13():
    """makeics: exit status 0 after an error; misspelt section ignored"""
    rc1, out1, d = makeics('f13_name', dist='fractal', edit=[(r'fdim = ', 'fdmi = ')])
    rc2, out2, d = makeics('f13_section', dist='fractal', edit=[('&fractal', '&fractl')])
    print('     misspelt name: exit status %d (should not be 0); misspelt section: exit status %d (should not be 0)'
          % (rc1, rc2))
    return rc1 == 0 or rc2 == 0


def f14():
    """the tree can count a star as its own binary's perturber"""
    exe = os.path.join(WORK, 'treeperturb_check')
    src = os.path.join(ROOT, 'src')
    os.makedirs(WORK, exist_ok=True)
    main_o = os.path.join(WORK, 'main_renamed.o')
    subprocess.run(['gcc', '-O2', '-w', '-std=gnu11', '-fopenmp', '-Dmain=hendos_main', '-c',
                    os.path.join(src, 'main.c'), '-o', main_o], check=True)
    others = [f for f in glob.glob(src + '/*.c') if not f.endswith('/main.c')]
    subprocess.run(['gcc', '-O2', '-w', '-std=gnu11', '-fopenmp', '-I' + src, '-o', exe,
                    os.path.join(HERE, 'treeperturb_check.c'), main_o] + others + ['-lm'], check=True)
    out = subprocess.run([exe], capture_output=True, text=True, check=True).stdout
    print('     ' + out.strip().replace('\n', '\n     '))
    return any(int(x) for x in re.findall(r'direct in (\d+) of', out))


def f15():
    """snapshots less than 100 yr apart overwrite each other"""
    c = Case('f15', rt.plummer(50, 0.5, 0.5))
    rc, log = c.run(run__tend=2e-4, run__tout=2e-5, output__tsnap=2e-5)
    print('     asked for 11 snapshots (t = 0 to 200 yr every 20 yr), exit status %d, found %d' % (rc, len(c.snaps())))
    return rc == 0 and len(c.snaps()) != 11


def f16():
    """tend is silently rounded to a multiple of tout"""
    c = Case('f16', rt.plummer(50, 0.5, 0.5))
    rc, log = c.run(run__tend=1.0, run__tout=0.3, output__tsnap=0.3)
    end = re.findall(r'finished at t = *(\S+)', log)
    warn = bool(re.search('(WARNING|ERROR|NOTE).*tend', log))
    print('     tend = 1.0, tout = 0.3: finished at %s Myr, warning given: %s' % (end, warn))
    return not warn and end != ['1.0000']


def f17():
    """bad input stars are not checked"""
    bad = False
    for what in ('duplicate id', 'negative mass', 'two stars at one point'):
        m, p, v = rt.plummer(100, 0.5, 0.3)
        if what == 'negative mass':
            m[3] = -1
        if what == 'two stars at one point':
            p[1] = p[0]
        c = Case('f17_' + what.replace(' ', '_'), (m, p, v))
        if what == 'duplicate id':
            f = os.path.join(c.dir, 'ics.dat')
            text = open(f).read().replace('\n         2 ', '\n         1 ', 1)
            open(f, 'w').write(text)
        rc, log = c.run(run__tend=0.25)
        err = re.findall('ERROR.*', log)
        print('     %-23s exit status %d %s' % (what, rc, err[:1]))
        bad |= rc == 0 or not err or 'regularised' in err[0]
    print('     (OK = refused with an error that names the real problem)')
    return bad


# ---- run them --------------------------------------------------------
CHECKS = {i: globals()['f%d' % i] for i in range(1, 18)}
present = []
for i, f in CHECKS.items():
    if args.only and i not in args.only:
        continue
    print('%2d.  %s' % (i, f.__doc__))
    try:
        res = f()
        word = 'INFO' if res is None else 'PRESENT' if res else 'OK'
    except Exception as e:
        res, word = True, 'CHECK FAILED TO RUN: %s: %s' % (type(e).__name__, e)
    if res:
        present.append(i)
    print('     -> %s\n' % word, flush=True)
print('Still present:', present if present else 'none', ' (18 is a gap in the tests, see FINDINGS.md)')
sys.exit(len(present))
