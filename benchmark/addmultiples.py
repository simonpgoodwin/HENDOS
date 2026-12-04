#!/usr/bin/env python3
"""
HENDOS benchmark: turn the stars of a makeics file into SYSTEMS - single
stars, binaries and hierarchical triples - for the test of a cool fractal
with primordial multiples.

    python3 addmultiples.py systems.dat stars.dat [--seed S] [--fbin 0.45]
                            [--ftrip 0.15] [--qvir 0.3]

systems.dat  a makeics file: each "star" is a system. Its position is the
             system's centre of mass and its mass the PRIMARY's mass.
stars.dat    written here: every star, in the same format (NBODY-SNAPSHOT 2,
             ids 1..N), so HENDOS and kira read it as they read any other.
stars.dat.systems   written beside it: for every star its id, the number of
             its system (from 1) and its place in it (1 primary, 2 the
             primary's companion, 3 the tertiary). bench_kira.py uses it.

What is done to each system (one random number decides which kind it is):
  single    (1 - fbin - ftrip of them)  left alone
  binary    (fbin)   companion of mass q m1, q flat in [0.1, 1]; orbit from
            makesimbinary: a from log-normal periods (log10 P/days: mean
            5.03, sigma 2.28; Raghavan et al. 2010), kept if 1 < a < 5000 AU;
            e thermal on [0, 0.95]; random time in the orbit, random
            orientation
  triple    (ftrip)  maketriple: inner pair as a binary but a < 1000 AU,
            tertiary of mass q m1 (q flat [0.1, 1]); outer a from the same
            periods, 10 < a < 10^4 AU, e thermal [0, 0.95]; stable by
            a_out (1 - e_out) >= 4 a_in (1 + e_in), with only the outer orbit
            drawn again (keepin = .TRUE.)
Then the velocities of the systems' centres of mass are scaled so that their
virial ratio - the systems as points with their whole masses - is qvir: the
companions add mass, which would otherwise leave the fractal cooler than
asked for.

>>> CHANGE HERE: the distributions are the table DIST below (as idist and
par of drawval in makebinary.f90).

The orbits are made by line-by-line ports of the user's Fortran routines
(makebinary.f90, December 2026: orbitrel, makesimbinary, maketriple,
drawval), with HENDOS's G. Random numbers: numpy's generator with the
given seed (one seed gives the same multiples every time), not ran3 - this
is a benchmark tool, not part of the generator. When binaries and triples
go into makeics itself (see src/ics/ICS_README.md) this script goes.
"""
import argparse
import os
import sys

import numpy as np

GPC = 4.300917e-3            # G in pc (km/s)^2 / Msun, as HENDOS
AUPC = 206264.806            # au in a pc
GAU = GPC * AUPC             # G in au (km/s)^2 / Msun

# >>> CHANGE HERE: (idist, par) as in drawval
#   1 fixed, 2 uniform, 3 log-uniform, 4 log-normal in a, 5 log-normal in P
#   (days), returned as a (au) for the mass given; 6 thermal f(e) = 2e
DIST = {
    'a_bin':  (5, (5.03, 2.28, 1.0, 5000.0)),
    'e_bin':  (6, (0.0, 0.95)),
    'a_in':   (5, (5.03, 2.28, 1.0, 1000.0)),
    'e_in':   (6, (0.0, 0.95)),
    'a_out':  (5, (5.03, 2.28, 10.0, 1.0e4)),
    'e_out':  (6, (0.0, 0.95)),
}
QMIN, QMAX = 0.1, 1.0        # companion mass / primary mass, flat
FSTAB = 4.0                  # outer pericentre >= FSTAB x inner apocentre
KEEPIN = True                # on rejection draw only the outer orbit again


def ran3(rng):
    return rng.random()


def drawval(idist, par, mass, rng):
    """drawval of makebinary.f90."""
    if idist == 1:
        return par[0]
    if idist == 2:
        return par[0] + (par[1] - par[0]) * ran3(rng)
    if idist == 3:
        return par[0] * (par[1] / par[0]) ** ran3(rng)
    if idist in (4, 5):
        for _ in range(1000000):
            u1 = 1.0 - ran3(rng)
            u2 = ran3(rng)
            x = 10.0 ** (par[0] + par[1] * np.sqrt(-2.0 * np.log(u1)) * np.cos(2.0 * np.pi * u2))
            if idist == 5:
                pyr = x / 365.25
                x = (mass * pyr * pyr) ** (1.0 / 3.0)
            if par[2] <= x <= par[3]:
                return x
        raise RuntimeError('drawval: truncation range almost never hit')
    if idist == 6:
        return np.sqrt(par[0] ** 2 + (par[1] ** 2 - par[0] ** 2) * ran3(rng))
    raise ValueError('drawval: unknown idist')


def orbitrel(a, e, mt, rng):
    """orbitrel of makebinary.f90: relative orbit, au and km/s."""
    M = 2.0 * np.pi * ran3(rng)
    E = np.pi if e > 0.8 else M
    for _ in range(100):
        old = E
        E = E - (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
        if abs(old - E) < 1e-12:
            break
    sqe = np.sqrt(1.0 - e * e)
    rsep = a * (1.0 - e * np.cos(E))
    xo, yo = a * (np.cos(E) - e), a * sqe * np.sin(E)
    vfac = np.sqrt(GAU * mt * a) / rsep
    vxo, vyo = -vfac * np.sin(E), vfac * sqe * np.cos(E)
    ang = 2.0 * np.pi * ran3(rng)
    cosw, sinw = np.cos(ang), np.sin(ang)
    cosi = 1.0 - 2.0 * ran3(rng)
    sini = np.sqrt(max(0.0, 1.0 - cosi * cosi))
    ang = 2.0 * np.pi * ran3(rng)
    coso, sino = np.cos(ang), np.sin(ang)
    P = np.array([coso * cosw - sino * sinw * cosi, sino * cosw + coso * sinw * cosi, sinw * sini])
    Q = np.array([-coso * sinw - sino * cosw * cosi, -sino * sinw + coso * cosw * cosi, cosw * sini])
    return xo * P + yo * Q, vxo * P + vyo * Q


def makesimbinary(a, e, m1, m2, rng):
    """makesimbinary: positions (pc) and velocities (km/s) about the c.o.m."""
    mt = m1 + m2
    rrel, vrel = orbitrel(a, e, mt, rng)
    rrel = rrel / AUPC
    return -(m2 / mt) * rrel, -(m2 / mt) * vrel, (m1 / mt) * rrel, (m1 / mt) * vrel


def maketriple(m1, m2, m3, rng):
    """maketriple with the table DIST, FSTAB and KEEPIN."""
    mb, mt = m1 + m2, m1 + m2 + m3
    ain = drawval(*DIST['a_in'], mb, rng)
    ein = drawval(*DIST['e_in'], mb, rng)
    for ntry in range(1, 1000001):
        if ntry > 1 and not KEEPIN:
            ain = drawval(*DIST['a_in'], mb, rng)
            ein = drawval(*DIST['e_in'], mb, rng)
        aout = drawval(*DIST['a_out'], mt, rng)
        eout = drawval(*DIST['e_out'], mt, rng)
        if aout * (1.0 - eout) >= FSTAB * ain * (1.0 + ein):
            break
    else:
        raise RuntimeError('maketriple: no stable triple in 10^6 tries')
    r1, v1, r2, v2 = makesimbinary(ain, ein, m1, m2, rng)
    rb, vb, rt, vt = makesimbinary(aout, eout, mb, m3, rng)
    return (rb + r1, vb + v1, rb + r2, vb + v2, rt, vt), (ain, ein, aout, eout)


def read_makeics(path):
    header, rows = [], []
    with open(path) as f:
        for line in f:
            if line.startswith('#'):
                header.append(line.rstrip('\n'))
            elif line.strip():
                rows.append(line.split())
    data = np.array([[float(x) for x in r[1:8]] for r in rows])
    types = [r[8] if len(r) > 8 else 'star' for r in rows]
    return header, data[:, 0], data[:, 1:4], data[:, 4:7], types


def potential(m, pos):
    w = 0.0
    for i in range(len(m) - 1):
        d = np.sqrt(((pos[i + 1:] - pos[i]) ** 2).sum(1))
        w -= GPC * m[i] * (m[i + 1:] / d).sum()
    return w


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('systems')
    p.add_argument('stars')
    p.add_argument('--seed', type=int, default=1)
    p.add_argument('--fbin', type=float, default=0.45)
    p.add_argument('--ftrip', type=float, default=0.15)
    p.add_argument('--qvir', type=float, default=0.3)
    a = p.parse_args()
    rng = np.random.default_rng(a.seed + 7919)

    header, msys, rsys, vsys, tsys = read_makeics(a.systems)
    nsys = len(msys)
    stars, sysno, role = [], [], []
    mtot_sys = np.zeros(nsys)
    nb = nt = 0
    elems = []
    for k in range(nsys):
        u = ran3(rng)
        m1 = msys[k]
        if u < a.fbin:                                   # binary
            m2 = m1 * (QMIN + (QMAX - QMIN) * ran3(rng))
            ab = drawval(*DIST['a_bin'], m1 + m2, rng)
            eb = drawval(*DIST['e_bin'], m1 + m2, rng)
            r1, v1, r2, v2 = makesimbinary(ab, eb, m1, m2, rng)
            members = [(m1, r1, v1), (m2, r2, v2)]
            nb += 1
            elems.append((2, ab, eb))
        elif u < a.fbin + a.ftrip:                       # triple
            m2 = m1 * (QMIN + (QMAX - QMIN) * ran3(rng))
            m3 = m1 * (QMIN + (QMAX - QMIN) * ran3(rng))
            (r1, v1, r2, v2, r3, v3), el = maketriple(m1, m2, m3, rng)
            members = [(m1, r1, v1), (m2, r2, v2), (m3, r3, v3)]
            nt += 1
            elems.append((3,) + el)
        else:
            members = [(m1, np.zeros(3), np.zeros(3))]
        for l, (mm, rr, vv) in enumerate(members):
            stars.append([mm, rsys[k] + rr, vv, tsys[k]])     # velocity of the c.o.m. added below
            sysno.append(k + 1)
            role.append(l + 1)
            mtot_sys[k] += mm

    # scale the systems' c.o.m. velocities to the virial ratio asked for,
    # the systems as points with their whole masses
    vcm = vsys - (mtot_sys[:, None] * vsys).sum(0) / mtot_sys.sum()
    rcm = rsys - (mtot_sys[:, None] * rsys).sum(0) / mtot_sys.sum()
    t = 0.5 * (mtot_sys * (vcm ** 2).sum(1)).sum()
    w = potential(mtot_sys, rcm)
    fac = np.sqrt(a.qvir * abs(w) / t)
    vcm = vcm * fac
    sysno = np.array(sysno)
    n = len(stars)
    m = np.array([s[0] for s in stars])
    r = np.array([s[1] for s in stars]) - (mtot_sys[:, None] * rsys).sum(0) / mtot_sys.sum()
    v = np.array([s[2] for s in stars]) + vcm[sysno - 1]
    typ = [s[3] for s in stars]

    # the cluster's own energy: the systems as points
    ecl = 0.5 * (mtot_sys * (vcm ** 2).sum(1)).sum() + w
    with open(a.stars, 'w') as f:
        f.write('# format                        = NBODY-SNAPSHOT 2\n')
        f.write('# creator                       = HENDOS (benchmark/addmultiples.py)\n')
        f.write('# made_from                     = %s\n' % os.path.basename(a.systems))
        for line in header:
            key = line[1:].split('=')[0].strip()
            if key in ('format', 'creator', 'n', 'total_mass_Msun', 'virial_ratio',
                       'end_header', 'columns', 'column_units', 'time_Myr', 'frame', 'units'):
                continue
            f.write('# system_' + line[1:].strip() + '\n')
        f.write('# systems                       = %d\n' % nsys)
        f.write('# binaries                      = %d\n' % nb)
        f.write('# triples                       = %d\n' % nt)
        f.write('# multiples_seed                = %d\n' % a.seed)
        f.write('# multiples_note                = fbin %g ftrip %g, q flat %g-%g, fstab %g, '
                'keepin %s; see addmultiples.py\n' % (a.fbin, a.ftrip, QMIN, QMAX, FSTAB, KEEPIN))
        f.write('# systems_virial_ratio          = %.16e\n' % a.qvir)
        f.write('# cluster_energy_Msun_km2_s2    = %.16e\n' % ecl)
        f.write('# time_Myr                      = %.16e\n' % 0.0)
        f.write('# n                             = %d\n' % n)
        f.write('# total_mass_Msun               = %.16e\n' % m.sum())
        f.write('# units                         = mass Msun, length pc, velocity km/s, time Myr\n')
        f.write('# frame                         = centre of mass\n')
        f.write('# columns                       = id m x y z vx vy vz type\n')
        f.write('# column_units                  = - Msun pc pc pc km/s km/s km/s -\n')
        f.write('# end_header\n')
        for i in range(n):
            f.write('%8d %23.16e %23.16e %23.16e %23.16e %23.16e %23.16e %23.16e %s\n'
                    % (i + 1, m[i], *r[i], *v[i], typ[i]))
    with open(a.stars + '.systems', 'w') as f:
        f.write('# id  system  place (1 primary, 2 its companion, 3 tertiary)\n')
        for i in range(n):
            f.write('%d %d %d\n' % (i + 1, sysno[i], role[i]))
    with open(a.stars + '.orbits', 'w') as f:
        f.write('# system  kind(2 binary, 3 triple)  a e (binary) or a_in e_in a_out e_out (au)\n')
        k = 0
        for s in range(nsys):
            if np.sum(sysno == s + 1) > 1:
                el = elems[k]
                k += 1
                f.write('%d %d %s\n' % (s + 1, el[0], ' '.join('%.6g' % x for x in el[1:])))
    print('%d systems -> %d stars: %d single, %d binaries, %d triples; %.1f Msun; '
          'systems scaled to Q = %g (factor %.3f)'
          % (nsys, n, nsys - nb - nt, nb, nt, m.sum(), a.qvir, fac))


if __name__ == '__main__':
    sys.exit(main())
