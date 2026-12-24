"""
HENDOS - HErmite N-body Dynamics Of Systems
Analysis of snapshots.

Each analysis is a function that takes one Snapshot (see hendosio.py) and
returns one number, or a few numbers with labels. timeseries() runs one
over every snapshot of a run. The viewer (hendosview.py) lists everything
registered here, so a new analysis appears in it with no other change.

TO ADD YOUR OWN ANALYSIS: write a function below (or in your own file that
imports this one) and put @quantity(...) above it:

    @quantity('mean mass', 'Mean stellar mass', 'Msun')
    def mean_mass(snap):
        return snap.m.mean()

For several curves on one plot return a dictionary, {label: number}:

    @quantity('mass in halves', 'Mass inside and outside 1 pc', 'Msun')
    def halves(snap):
        r = radius(snap)
        return {'inside': snap.m[r < 1].sum(), 'outside': snap.m[r >= 1].sum()}

Return None (or nan) if the snapshot cannot give the number.

Units are those of the files: Msun, pc, km/s, Myr.
"""
import numpy as np

QUANTITIES = {}      # name -> (function, axis label, unit)


def quantity(name, label, unit=''):
    """Register an analysis so that timeseries() and the viewer can use it."""
    def register(func):
        QUANTITIES[name] = (func, label, unit)
        return func
    return register


# ----------------------------------------------------------------------
# tools
# ----------------------------------------------------------------------
def centre_of_mass(snap):
    """Centre of mass position and velocity."""
    mtot = snap.m.sum()
    return (snap.m[:, None] * snap.pos).sum(0) / mtot, \
           (snap.m[:, None] * snap.vel).sum(0) / mtot


def radius(snap):
    """Distance of each star from the centre of mass (pc)."""
    com, _ = centre_of_mass(snap)
    return np.sqrt(((snap.pos - com) ** 2).sum(1))


def speed(snap):
    """Speed of each star relative to the centre of mass (km/s)."""
    _, cov = centre_of_mass(snap)
    return np.sqrt(((snap.vel - cov) ** 2).sum(1))


def lagrangian_radii(snap, fractions):
    """Radii about the centre of mass holding the given fractions of the mass."""
    r = radius(snap)
    order = np.argsort(r)
    cum = np.cumsum(snap.m[order]) / snap.m.sum()
    return np.array([r[order][min(np.searchsorted(cum, f), snap.n - 1)]
                     for f in fractions])


def specific_energy(snap):
    """Energy per unit mass of each star, 0.5 v^2 + phi ((km/s)^2).

    v is relative to the centre of mass. None if the file has no phi
    column (initial conditions files do not).
    """
    if snap.phi is None:
        return None
    return 0.5 * speed(snap) ** 2 + snap.phi


# ----------------------------------------------------------------------
# the analyses
# ----------------------------------------------------------------------
@quantity('half-mass radius', 'Half-mass radius', 'pc')
def half_mass_radius(snap):
    return lagrangian_radii(snap, [0.5])[0]


@quantity('Lagrangian radii', 'Lagrangian radius', 'pc')
def lagrangian_10_50_90(snap):
    r10, r50, r90 = lagrangian_radii(snap, [0.1, 0.5, 0.9])
    return {'10%': r10, '50%': r50, '90%': r90}


@quantity('velocity dispersion', '3D velocity dispersion, every star (orbital motion '
          'in binaries included)', 'km/s')
def velocity_dispersion(snap):
    """Mass-weighted, of every star. In a cluster rich in hard binaries this
    is mostly the binaries' orbital motion: see 'velocity dispersion
    (systems)'. (HENDOS's own sigma_3D, in its screen output and analysis
    files, uses the groups its integrator has closed, so it jumps when one
    is opened or closed; its header key velocity_dispersion_3d_stars_km_s
    is this one.)"""
    return np.sqrt((snap.m * speed(snap) ** 2).sum() / snap.m.sum())


# ----------------------------------------------------------------------
# multiple systems
# ----------------------------------------------------------------------
# G in pc (km/s)^2 / Msun, exactly as the code has it (GM_sun / pc; it was
# 4.300917e-3, 7 digits, so the systems' energies differed from the code's
# in the 7th digit)
G_PC = 1.32712440018e20 / 3.0856775814913673e16 / 1.0e6


def find_systems(pos, just=False, nlocal=40):
    """Find *potential* binaries and higher-order systems from positions
    alone, as an observer would: the method of Allison & Goodwin (2011,
    MNRAS 415, 1967), ported from their Fortran binfinder (multfinder.f90)
    step by step, including the order in which stars are looked at.

    ONE   For each star: its nearest and second-nearest neighbours, and a
          typical local spacing rav = d / nlocal^(1/3) / 2, where d is the
          distance to its (nlocal-1)th nearest neighbour (the Fortran's
          list(40), list(1) being the star itself).
    TWO   Mutual nearest neighbours closer than rav (of the first of the
          two looked at) are potential binaries.
    THREE (unless just) Starting from each potential binary, link in the
          nearest and second-nearest neighbours of every member that are
          closer than that member's rav, until nothing changes (at most 8
          sweeps); then add any star whose nearest and second-nearest
          neighbours are both members, if its nearest is within its rav.

    Returns idsys, one integer per star: 0 if it is not in a potential
    system, otherwise the number of its system (from 1). Whether a
    system is actually bound is a separate question - see system_energies.

    As in the Fortran, a star already given to one system can be linked
    into a later one (nothing checks that), and then belongs to the later.
    Positions in pc; double precision throughout (the Fortran was single,
    which resolves only ~0.02 AU at 1 pc from the origin).
    """
    from scipy.spatial import cKDTree
    import heapq
    pos = np.asarray(pos, dtype=float)
    n = len(pos)
    if n < nlocal:
        raise ValueError('find_systems needs at least %d stars' % nlocal)
    d, idx = cKDTree(pos).query(pos, k=nlocal)
    # (a star at the same place as another would break the ordering; ignore)
    nn1, nn2 = idx[:, 1], idx[:, 2]
    rnn1, rnn2 = d[:, 1], d[:, 2]
    rav = d[:, nlocal - 1] / nlocal ** 0.333333 / 2.0

    # TWO: potential binaries
    done = np.zeros(n, bool)
    pbin = []
    for i in range(n):
        if done[i]:
            continue
        if nn1[nn1[i]] == i:
            if rnn1[i] > rav[i]:
                continue
            done[i] = done[nn1[i]] = True
            pbin.append((i, nn1[i]))
    idsys = np.zeros(n, int)
    if just:
        for j, (p1, p2) in enumerate(pbin):
            idsys[p1] = idsys[p2] = j + 1
        return idsys

    # THREE: higher-order systems
    done[:] = False
    # who has i as a nearest neighbour (for the outlier pass)
    rev1 = [[] for _ in range(n)]
    for i in range(n):
        rev1[nn1[i]].append(i)
    nsys = 1
    for p1, p2 in pbin:
        if done[p1] or done[p2]:
            continue
        done[p1] = done[p2] = True
        sys_ = {p1, p2}
        ntrue, ncycle = 2, 1
        while True:
            # one sweep over i = 1..n in order: a star switched on during
            # the sweep is looked at later in the same sweep if its index
            # is higher, as in the Fortran loop
            heap = sorted(sys_)
            heapq.heapify(heap)
            seen = set()
            while heap:
                i = heapq.heappop(heap)
                if i in seen:
                    continue
                seen.add(i)
                for k, rk in ((nn1[i], rnn1[i]), (nn2[i], rnn2[i])):
                    if rk < rav[i] and k not in sys_:
                        sys_.add(k)
                        if k > i:
                            heapq.heappush(heap, k)
            if len(sys_) == ntrue:
                break
            ntrue = len(sys_)
            ncycle += 1
            if ncycle > 8:
                break
        # outliers: both neighbours members, the nearest within rav (in
        # order of index, so a star added here can let a later one in)
        cand = sorted({c for mbr in sys_ for c in rev1[mbr]} - sys_)
        heap = list(cand)
        heapq.heapify(heap)
        seen = set()
        while heap:
            i = heapq.heappop(heap)
            if i in seen or i in sys_:
                continue
            seen.add(i)
            if nn1[i] in sys_ and nn2[i] in sys_ and rnn1[i] < rav[i]:
                sys_.add(i)
                for c in rev1[i]:
                    if c > i and c not in sys_:
                        heapq.heappush(heap, c)
        for i in sys_:
            idsys[i] = nsys
            done[i] = True
        nsys += 1
    return idsys


def system_energies(snap, idsys):
    """For each potential system found by find_systems: its members, total
    mass, number of stars, internal energy (kinetic about its own centre of
    mass plus the members' mutual potential, Msun (km/s)^2) and whether that
    is negative; for two-star systems also the semi-major axis (AU) and
    eccentricity. Returns a list of dictionaries."""
    out = []
    au = 1.0 / 206264.806
    for k in np.unique(idsys[idsys > 0]):
        mem = np.where(idsys == k)[0]
        m, x, v = snap.m[mem], snap.pos[mem], snap.vel[mem]
        mt = m.sum()
        vc = (m[:, None] * v).sum(0) / mt
        ke = 0.5 * (m * ((v - vc) ** 2).sum(1)).sum()
        pe = 0.0
        for a in range(len(mem)):
            for b in range(a + 1, len(mem)):
                pe -= G_PC * m[a] * m[b] / np.linalg.norm(x[a] - x[b])
        rec = dict(id=int(k), members=mem, nstar=len(mem), mass=mt, eint=ke + pe, bound=ke + pe < 0)
        if len(mem) == 2:
            dr, dv = x[0] - x[1], v[0] - v[1]
            eps = 0.5 * dv @ dv - G_PC * mt / np.linalg.norm(dr)
            if eps < 0:
                a = -G_PC * mt / (2 * eps)
                h = np.cross(dr, dv)
                rec['a_au'] = a / au
                rec['e'] = np.sqrt(max(0.0, 1 + 2 * eps * (h @ h) / (G_PC * mt) ** 2))
        out.append(rec)
    return out


SYSMAX = 4     # most stars in one system: as SYSMAX in src/io.c (keep the same)


def dynamical_systems(snap, nmax=SYSMAX):
    """The bound systems as HENDOS finds them (findsystems in src/io.c), so
    that the two agree: every star is a body; then, repeatedly, two bodies
    that are each other's nearest and bound to each other (two-body energy
    < 0, no softening) are made one body at their centre of mass, until no
    such pair is left (ties of distance go to the lower index), a body
    growing to at most nmax stars (SYSMAX, 4, as in the code; None for no
    limit - then a dense clump can become one 'system').

    Returns (owner, bodies): owner[i] is the body of star i; bodies is a
    dictionary of arrays m, pos, vel (one row per body) and members (a list
    of index arrays). Uses positions in pc, velocities in km/s.
    """
    m = np.asarray(snap.m, float)
    x = np.array(snap.pos, float)
    u = np.array(snap.vel, float)
    ns = len(m)
    bm, bn = m.copy(), np.ones(ns, int)
    owner = np.arange(ns)
    alive = np.ones(ns, bool)
    for _ in range(64):
        idx = np.where(alive)[0]
        near = np.full(ns, -1)
        for c0 in range(0, len(idx), 256):
            rows = idx[c0:c0 + 256]
            d2 = ((x[rows, None, :] - x[None, idx, :]) ** 2).sum(-1)
            d2[np.arange(len(rows)), c0 + np.arange(len(rows))] = np.inf
            near[rows] = idx[np.argmin(d2, axis=1)]
        merged = 0
        for a in idx:
            b = near[a]
            if b <= a or near[b] != a or not alive[a] or not alive[b]:
                continue
            ms = bm[a] + bm[b]
            if ms <= 0 or (nmax is not None and bn[a] + bn[b] > nmax):
                continue
            dr, dv = x[b] - x[a], u[b] - u[a]
            e2 = 0.5 * bm[a] * bm[b] / ms * (dv @ dv) - G_PC * bm[a] * bm[b] / np.sqrt(dr @ dr)
            if e2 >= 0:
                continue
            x[a] = (bm[a] * x[a] + bm[b] * x[b]) / ms
            u[a] = (bm[a] * u[a] + bm[b] * u[b]) / ms
            bm[a] = ms
            bn[a] += bn[b]
            alive[b] = False
            owner[owner == b] = a
            merged += 1
        if not merged:
            break
    keep = np.where(alive)[0]
    renum = -np.ones(ns, int)
    renum[keep] = np.arange(len(keep))
    own = renum[owner]
    members = [np.where(own == k)[0] for k in range(len(keep))]
    return own, dict(m=bm[keep], pos=x[keep], vel=u[keep], members=members)


def systems_summary(snap, nmax=SYSMAX):
    """Virial ratio, 3D velocity dispersion (km/s) and energy (Msun (km/s)^2)
    of the cluster with each bound system as one body, and the numbers of
    binaries and higher-order systems - as HENDOS writes them in its headers
    (virial_ratio_systems etc.)."""
    own, b = dynamical_systems(snap, nmax)
    m, x, u = b['m'], b['pos'], b['vel']
    mt = m.sum()
    cv = (m[:, None] * u).sum(0) / mt
    k = 0.5 * (m * ((u - cv) ** 2).sum(1)).sum()
    w = 0.0
    for c0 in range(0, len(m), 256):
        rows = np.arange(c0, min(c0 + 256, len(m)))
        d = np.sqrt(((x[rows, None, :] - x[None, :, :]) ** 2).sum(-1))
        upper = np.arange(len(m))[None, :] > rows[:, None]
        w -= G_PC * (m[rows, None] * m[None, :] / np.where(upper, d, np.inf)).sum()
    nst = np.array([len(q) for q in b['members']])
    return dict(q=k / -w if w < 0 else 0.0, sigma=np.sqrt(2 * k / mt), energy=k + w,
                binaries=int((nst == 2).sum()), higher=int((nst > 2).sum()), sizes=nst)


@quantity('virial ratio (systems)', 'Virial ratio, each bound system as one body', '')
def virial_ratio_systems(snap):
    """As HENDOS's header key virial_ratio_systems (computed here for files
    without it). Early in a cold cluster rich in massive multiples it can be
    well above 1: a few ejected stars carry most of the kinetic energy."""
    v = snap.value('virial_ratio_systems')
    return v if v is not None else systems_summary(snap)['q']


@quantity('velocity dispersion (systems)', '3D velocity dispersion, each bound system '
          'as one body', 'km/s')
def velocity_dispersion_systems(snap):
    v = snap.value('velocity_dispersion_3d_systems_km_s')
    return v if v is not None else systems_summary(snap)['sigma']


@quantity('multiple systems', 'Potential multiple systems (Allison & Goodwin 2011)', '')
def multiple_systems(snap):
    """Numbers of potential binaries and higher-order systems found from
    positions (find_systems), and how many of each are bound. Needs scipy."""
    try:
        ids = find_systems(snap.pos)
    except Exception:
        return None
    sy = system_energies(snap, ids)
    nb = [s for s in sy if s['nstar'] == 2]
    nh = [s for s in sy if s['nstar'] > 2]
    return {'binaries': len(nb), 'bound binaries': sum(s['bound'] for s in nb),
            'higher-order': len(nh), 'bound higher-order': sum(s['bound'] for s in nh)}


# ----------------------------------------------------------------------
# where a special subset sits in a ranked list (rankstat)
# ----------------------------------------------------------------------
def local_density(pos, nnb=10, proj=2):
    """Local density of each star from the distance r_n to its nnb-th
    nearest neighbour (Casertano & Hut 1985; Maschberger & Clark 2011):

        proj = 0, 1 or 2   surface density seen along x, y or z (2 = the
                           x-y plane), Sigma = (nnb - 1) / (pi r_n^2), stars/pc^2
        proj = None        volume density in 3D, (nnb - 1) / (4/3 pi r_n^3), stars/pc^3

    Needs scipy. Positions in pc.
    """
    from scipy.spatial import cKDTree
    p = np.asarray(pos, dtype=float)
    if proj is not None:
        p = np.delete(p, proj, axis=1)
    d, _ = cKDTree(p).query(p, k=nnb + 1)      # k = nnb + 1: the star itself is first
    rn = d[:, nnb]
    with np.errstate(divide='ignore'):
        if proj is None:
            return (nnb - 1) / (4.0 / 3.0 * np.pi * rn ** 3)
        return (nnb - 1) / (np.pi * rn ** 2)


# The routines below are a port of rankstat.f90 (Goodwin): is a "special"
# subset placed at random in a ranked list, or does it sit high or low?
# It is the Wilcoxon rank-sum / Mann-Whitney U test:
#   AUC = U / (n m)  (n special, m = N - n others) = the chance that a
#                    random special object ranks above a random other one
#   r   = 2 AUC - 1  rank-biserial correlation in [-1, 1]: 0 if random,
#                    +1 if every special object is at the TOP (highest
#                    values), -1 if at the bottom
# with the tie-corrected normal approximation (z, two-sided p, sig_r = the
# 1-sigma width of r if the subset were random), a Monte Carlo permutation
# p, a bootstrap 16-84 per cent range on r (an uncertainty on r, which the
# null width is not), a global test over a curve of n (look-elsewhere),
# and R_old, the old area statistic (1 if random), for old plots only.
# Random numbers are numpy's, not gfortran's, so the Monte Carlo numbers
# agree with the Fortran statistically, not digit for digit.

def midranks(x):
    """Ranks 1..N (lowest value = 1); tied values share the mean of their
    ranks. Returns (ranks, tiesum), tiesum = sum over tie groups of t^3 - t."""
    x = np.asarray(x, dtype=float)
    order = np.argsort(x, kind='stable')
    xs = x[order]
    rk = np.empty(len(x))
    tiesum = 0.0
    i, n = 0, len(x)
    while i < n:
        j = i
        while j < n - 1 and xs[j + 1] == xs[i]:
            j += 1
        rk[order[i:j + 1]] = 0.5 * ((i + 1) + (j + 1))
        t = j - i + 1
        if t > 1:
            tiesum += float(t) ** 3 - t
        i = j + 1
    return rk, tiesum


def rank_test(rk, tiesum, special):
    """The test, given ranks (from midranks) and a boolean array marking
    the special objects. Returns a dictionary: nobj, nspec, w (rank sum of
    the special subset), u, auc, r, sig_r, z, p (two-sided, normal
    approximation) and r_old."""
    rk = np.asarray(rk, dtype=float)
    special = np.asarray(special, bool)
    n = len(rk)
    res = dict(nobj=n, nspec=int(special.sum()), w=0.0, u=0.0, auc=0.5, r=0.0,
               sig_r=0.0, z=0.0, p=1.0, r_old=1.0)
    if res['nspec'] in (0, n):
        return res                              # nothing to test
    from math import erfc, sqrt
    ns, ms, nn = float(res['nspec']), float(n - res['nspec']), float(n)
    res['w'] = w = rk[special].sum()
    res['u'] = u = w - ns * (ns + 1.0) / 2.0
    res['auc'] = u / (ns * ms)
    res['r'] = 2.0 * res['auc'] - 1.0
    varu = ns * ms / 12.0 * ((nn + 1.0) - tiesum / (nn * (nn - 1.0)))
    if varu > 0.0:
        res['sig_r'] = 2.0 * sqrt(varu) / (ns * ms)
        res['z'] = (u - ns * ms / 2.0) / sqrt(varu)
        res['p'] = erfc(abs(res['z']) / sqrt(2.0))
    # old area statistic: area under the step CDF = 1 - <rank/N>,
    # expected (N-1)/(2N) for a random subset
    xbar = w / (ns * nn)
    res['r_old'] = ((nn - 1.0) / (2.0 * nn)) / (1.0 - xbar) if xbar < 1.0 else np.inf
    return res


def perm_pvalue(rk, nspec, u_obs, nperm=10000, rng=None):
    """Two-sided Monte Carlo permutation p: the fraction of random subsets
    of size nspec with |U - E[U]| at least as large as observed, counted
    as (nexc + 1) / (nperm + 1)."""
    rng = np.random.default_rng(1) if rng is None else rng
    rk = np.asarray(rk, dtype=float)
    n = len(rk)
    eu = nspec * (n - nspec) / 2.0
    dobs = abs(u_obs - eu) - 1e-9
    nexc = 0
    for k0 in range(0, nperm, 1000):            # in batches, to save memory
        kk = min(1000, nperm - k0)
        pick = np.argsort(rng.random((kk, n)), axis=1)[:, :nspec]
        u = rk[pick].sum(1) - nspec * (nspec + 1) / 2.0
        nexc += int(np.sum(np.abs(u - eu) >= dobs))
    return (nexc + 1.0) / (nperm + 1.0)


def top_n_flags(tested, nspec, tidx=None):
    """Flag the nspec objects with the largest tested values. Returns
    (special, boundary_tie): boundary_tie is True if the n-th object is
    ambiguous because of a tie in tested."""
    tested = np.asarray(tested, dtype=float)
    n = len(tested)
    if tidx is None:
        tidx = np.argsort(tested, kind='stable')
    special = np.zeros(n, bool)
    special[tidx[n - nspec:]] = True
    tie = bool(nspec < n and tested[tidx[n - nspec - 1]] == tested[tidx[n - nspec]])
    return special, tie


def rankstat(ranked, tested, flag=False, nlist=None, nperm=10000, nboot=1000,
             nglob=10000, seed=104729):
    """rankstat.f90 as a function.

    ranked   the variable the list is ranked by (e.g. Sigma, distance)
    tested   curve mode (flag=False): the n largest values of tested
             (e.g. mass) are the special subset, for each n in nlist
             (default 10, 15, ... up to N/3, as the Fortran);
             flag mode (flag=True): tested is a 0/1 flag (1 = special)

    Returns a dictionary:
      rows        one dictionary per n: n, r, sig_r, r16, r84 (bootstrap),
                  z, p_norm, p_perm, r_old (and auc, u)
      global_zmax, global_p   curve mode with more than one n: the largest
                  |z| over the curve, and the chance of one as large if the
                  ranks were random (the look-elsewhere correction)
      ties_ranked True if the ranked variable had ties (mid-ranks used)
      tie_warning True if a tie in tested made the n-th object ambiguous
    nboot = 0 for no bootstrap (r16 = r84 = r), nperm = 0 for no
    permutation p, nglob = 0 for no global test (faster, e.g. for every
    snapshot of a run).
    """
    ranked = np.asarray(ranked, dtype=float)
    tested = np.asarray(tested, dtype=float)
    nobj = len(ranked)
    if nobj < 3:
        raise ValueError('need at least 3 objects')
    rng = np.random.default_rng(seed)
    rk, tiesum = midranks(ranked)
    if flag:
        nlist = [int((tested > 0.5).sum())]
    else:
        if nlist is None:
            nmax = min(nobj // 3, nobj - 1)
            if nmax < 10:
                raise ValueError('no valid n (data set too small?)')
            nlist = list(range(10, nmax + 1, 5))
        nlist = [int(k) for k in nlist if 1 <= k <= nobj - 1]
        if not nlist:
            raise ValueError('no valid n')
    nn = len(nlist)

    # bootstrap: resample objects with replacement, recompute r for every n
    rboot = np.zeros((max(nboot, 1), nn))
    for ib in range(nboot):
        bsel = np.minimum((rng.random(nobj) * nobj).astype(int), nobj - 1)
        brk, btiesum = midranks(ranked[bsel])
        btest = tested[bsel]
        if flag:
            rboot[ib, 0] = rank_test(brk, btiesum, btest > 0.5)['r']
        else:
            btidx = np.argsort(btest, kind='stable')
            for k, ns in enumerate(nlist):
                sp, _ = top_n_flags(btest, ns, btidx)
                rboot[ib, k] = rank_test(brk, btiesum, sp)['r']

    # the actual tests
    tidx = np.argsort(tested, kind='stable')
    rows, anytie = [], False
    for k, ns in enumerate(nlist):
        if flag:
            special, btie = tested > 0.5, False
        else:
            special, btie = top_n_flags(tested, ns, tidx)
            anytie = anytie or btie
        res = rank_test(rk, tiesum, special)
        if res['nspec'] in (0, nobj):
            raise ValueError('special subset empty or everything')
        pperm = perm_pvalue(rk, res['nspec'], res['u'], nperm, rng) if nperm > 0 else np.nan
        if nboot > 0:
            # the Fortran's percentile: linear interpolation, h = q (n-1) + 1
            r16, r84 = np.percentile(rboot[:, k], [16, 84])
        else:
            r16 = r84 = res['r']
        rows.append(dict(n=res['nspec'], r=res['r'], sig_r=res['sig_r'], r16=r16, r84=r84,
                         z=res['z'], p_norm=res['p'], p_perm=pperm, r_old=res['r_old'],
                         auc=res['auc'], u=res['u']))
    out = dict(rows=rows, ties_ranked=tiesum > 0, tie_warning=anytie,
               global_zmax=np.nan, global_p=np.nan)

    # global test over the whole curve: shuffle the ranks across objects,
    # keep the (nested) subsets, and ask how often the largest |z| over
    # all n is at least the observed one
    if not flag and nn > 1 and nglob > 0:
        zobs = max(abs(r['z']) for r in rows)
        order = tidx[::-1]                     # objects in decreasing tested
        nl = np.array(nlist, float)
        ms = nobj - nl
        su = np.sqrt(nl * ms / 12.0 * ((nobj + 1.0) - tiesum / (nobj * (nobj - 1.0))))
        nexc = 0
        for k0 in range(0, nglob, 500):
            kk = min(500, nglob - k0)
            prk = rk[np.argsort(rng.random((kk, nobj)), axis=1)]   # shuffled ranks
            cum = np.cumsum(prk[:, order], axis=1)[:, np.array(nlist) - 1]
            z = (cum - nl * (nl + 1.0) / 2.0 - nl * ms / 2.0) / su
            nexc += int(np.sum(np.abs(z).max(1) >= zobs - 1e-9))
        out['global_zmax'] = zobs
        out['global_p'] = (nexc + 1.0) / (nglob + 1.0)
    return out


def rankstat_table(out):
    """rankstat's screen table, as text."""
    lines = ['     n        r     sig_r      r_16      r_84        z    p_norm    p_perm     R_old']
    for r in out['rows']:
        lines.append('%6d%10.4f%10.4f%10.4f%10.4f%9.3f%10.2e%10.2e%10.2e'
                     % (r['n'], r['r'], r['sig_r'], r['r16'], r['r84'], r['z'],
                        r['p_norm'], r['p_perm'], r['r_old']))
    if out['ties_ranked']:
        lines.append(' note: ties in ranked variable - mid-ranks used')
    if out['tie_warning']:
        lines.append(' warning: tie in tested variable at the n-th object for some n')
    if np.isfinite(out['global_p']):
        lines.append(' global test: max|z| = %7.3f   p(max|z| over all n, by chance) = %10.2e'
                     % (out['global_zmax'], out['global_p']))
    return '\n'.join(lines)


def rank_sigma(snap, nlist=None, nnb=10, proj=2, **kw):
    """rankstat for a snapshot: stars ranked by local surface density
    Sigma (nnb-th nearest neighbour, seen along axis proj; proj=None for
    the 3D density), special = the n most massive. r > 0: the massive
    stars are in denser places than stars chosen at random (Maschberger &
    Clark 2011, made quantitative). Other keywords go to rankstat."""
    sig = local_density(snap.pos, nnb=nnb, proj=proj)
    return rankstat(sig, snap.m, nlist=nlist, **kw)


@quantity('r_Sigma (10 most massive)',
          'rank-biserial r of the 10 most massive stars in surface density', '')
def r_sigma_10(snap):
    """r of the 10 most massive stars in the list ranked by surface
    density (x-y plane, 10th nearest neighbour), with the band a random
    subset falls in (+-1 sig_r). 0 means no preference. Needs scipy."""
    try:
        r = rank_sigma(snap, nlist=[10], nperm=0, nboot=0, nglob=0)['rows'][0]
    except Exception:
        return None
    return {'r': r['r'], 'random +1 sigma': r['sig_r'], 'random -1 sigma': -r['sig_r']}


@quantity('virial ratio', 'Virial ratio', '')
def virial_ratio(snap):
    return snap.value('virial_ratio')


@quantity('energy error', 'Relative energy error', '')
def energy_error(snap):
    return snap.value('energy_error')


def system_specific_energy(snap):
    """Energy per unit mass ((km/s)^2) of the body each star belongs to, with
    each bound system (dynamical_systems) as one body: 0.5 v_cm^2 plus the
    mass-weighted potential of its members without their own system's part.
    So both stars of an escaping binary have the binary's energy. (A star's
    own phi includes its companion: by that, one star of an escaping binary
    used to count as bound - code audit, 23 Dec 2026.) None without phi.
    With a tide this is the energy in the rotating frame, so energy < 0 is
    not the condition for escape from the tidal field."""
    if snap.phi is None:
        return None
    own, b = dynamical_systems(snap)
    m, x = np.asarray(snap.m, float), np.asarray(snap.pos, float)
    _, cov = centre_of_mass(snap)
    phi = np.asarray(snap.phi, float).copy()
    for mem in b['members']:
        if len(mem) < 2:
            continue
        for i in mem:
            for j in mem:
                if i != j:
                    phi[i] += G_PC * m[j] / np.linalg.norm(x[i] - x[j])
    e = np.empty(len(m))
    for k, mem in enumerate(b['members']):
        mt = m[mem].sum()
        v = b['vel'][k] - cov
        pe = (m[mem] * phi[mem]).sum() / mt if mt > 0 else phi[mem].mean()
        e[mem] = 0.5 * v @ v + pe
    return e


@quantity('bound fraction', 'Fraction of stars that are bound (systems as one body)', '')
def bound_fraction(snap):
    e = system_specific_energy(snap)
    if e is None:
        return None
    return np.mean(e < 0)


@quantity('bound mass', 'Mass in bound stars (systems as one body)', 'Msun')
def bound_mass(snap):
    e = system_specific_energy(snap)
    if e is None:
        return None
    return snap.m[e < 0].sum()


@quantity('furthest star', 'Distance of the furthest star', 'pc')
def furthest_star(snap):
    return radius(snap).max()


@quantity('Q parameter', 'Q parameter (x-y projection)', '')
def q_parameter(snap):
    """Q of Cartwright & Whitworth (2004, MNRAS, 348, 589) in the x-y plane.

    Q = mbar / sbar:  mbar is the mean edge length of the minimum spanning
    tree normalised by sqrt(N A)/(N-1), sbar the mean separation of the
    stars divided by the radius R, where R is the distance of the furthest
    star from the mean position and A = pi R^2.
    Needs scipy; returns None without it.
    """
    try:
        from scipy.sparse.csgraph import minimum_spanning_tree
        from scipy.spatial.distance import pdist, squareform
    except ImportError:
        return None
    xy = snap.pos[:, :2]
    n = len(xy)
    if n < 3:
        return None
    d = pdist(xy)
    rmax = np.sqrt(((xy - xy.mean(0)) ** 2).sum(1)).max()
    area = np.pi * rmax ** 2
    mst_length = minimum_spanning_tree(squareform(d)).sum()
    mbar = mst_length / np.sqrt(n * area)
    sbar = d.mean() / rmax
    return mbar / sbar


# ----------------------------------------------------------------------
def timeseries(run, name, progress=None):
    """Run the analysis called name over every snapshot of a run.

    Returns (times, curves): times in Myr, and curves a dictionary
    {label: array of values} with one entry per curve (the label is ''
    for an analysis that returns a single number).
    progress, if given, is called as progress(i, nsnap) after each snapshot.
    """
    func = QUANTITIES[name][0]
    curves = {}
    for i in range(run.nsnap):
        result = func(run.snapshot(i))
        if not isinstance(result, dict):
            result = {'': result}
        for label, value in result.items():
            if label not in curves:
                curves[label] = np.full(run.nsnap, np.nan)
            if value is not None:
                curves[label][i] = value
        if progress is not None:
            progress(i + 1, run.nsnap)
    return run.times.copy(), curves


# ----------------------------------------------------------------------
# Ensembles (runs that differ only in the seed of their initial conditions)
ENSEMBLE_STATS = ('n', 'mean', 'std', 'median', 'p16', 'p84', 'min', 'max')


def ensemble_timeseries(ensemble, name, progress=None):
    """Run the analysis called name over every snapshot of every member of
    an ensemble (see hendosio.Ensemble) and put the members together.

    Returns (times, members, stats):
      times     the output times (Myr) - those of the member with the most
                snapshots; a member that stopped early, or is missing a
                snapshot, has nan at the times it does not have
      members   {label: array [number of members, number of times]} with
                one row per member, in the order of ensemble.members
      stats     {label: {statistic: array over time}} for the statistics in
                ENSEMBLE_STATS: n (members with a value at that time), mean,
                std (standard deviation between members), median, p16 and
                p84 (16th and 84th percentiles: the middle 68%), min, max
    progress, if given, is called as progress(i, number of members).
    """
    series = []
    for i, run in enumerate(ensemble.runs):
        series.append(timeseries(run, name))
        if progress is not None:
            progress(i + 1, len(ensemble.runs))
    if not series:
        return np.array([]), {}, {}
    times = max((t for t, _ in series), key=len)
    labels = []
    for _, curves in series:
        for label in curves:
            if label not in labels:
                labels.append(label)
    members = {label: np.full((len(series), len(times)), np.nan) for label in labels}
    for k, (t, curves) in enumerate(series):
        # match each of this member's times to the common list of times
        idx = np.searchsorted(times, t - 1e-9)
        ok = (idx < len(times))
        ok[ok] &= np.abs(times[idx[ok]] - t[ok]) < 1e-6
        for label, values in curves.items():
            members[label][k, idx[ok]] = values[ok]
    stats = {label: ensemble_stats(values) for label, values in members.items()}
    return times, members, stats


def ensemble_stats(values):
    """Statistics over the members (rows) of an array [members, times],
    ignoring nan. Returns a dictionary of arrays over time."""
    import warnings
    values = np.asarray(values, float)
    count = np.sum(np.isfinite(values), axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)     # times with no values
        out = {
            'n': count.astype(float),
            'mean': np.nanmean(values, axis=0),
            'std': np.nanstd(values, axis=0, ddof=0),
            'median': np.nanmedian(values, axis=0),
            'p16': np.nanpercentile(values, 16, axis=0),
            'p84': np.nanpercentile(values, 84, axis=0),
            'min': np.nanmin(values, axis=0),
            'max': np.nanmax(values, axis=0),
        }
    # the scatter between members is the sample standard deviation
    with np.errstate(invalid='ignore', divide='ignore'):
        out['std'] = np.where(count > 1, out['std'] * np.sqrt(count / np.maximum(count - 1, 1)),
                              np.nan)
    return out
