#!/usr/bin/env python3
"""Round 225: the tail of the truncated zero sum for a degree-2 L-function (curves 11a, 37a) and its form factor.

Setting (round 220, fact 2095): analytic normalisation, E_f(x) = psi_f(x)/sqrt x, u = ln x,
  Z_T(u) = -2r - sum_{0<|gamma|<=T} e^{i gamma u}/rho - L'/L(0) e^{-u/2} + 2 e^{-u} + (2/3) e^{-2u},
  R_T = E_f - Z_T = -sum_{|gamma|>T} e^{i gamma u}/rho   (exact: explicit formula),
  X_{delta,T}(u) = sqrt(y) R_T(u + ln y) - R_T(u),  y = 1 + delta   (the tail of M(x)/sqrt x),
  V_delta(T) = K_f(delta) - sum_{|gamma|<=T} |w_rho|^2   (exact mass of the tail; K_f the closed form of fact 2095).
Statistic of a cell (object, band, window W, delta):  q = mean_{u_j in W} X^2 - (diagonal mass of the band).
Bands: b1 = zeros in (500, 1000], b2 = (1000, 1500] (11a only; signal from the zeros alone), tail = above the last
cut (from the primes): 1500 for 11a, 1000 for 37a and zeta.
Windows: base points x_j in [1e4,1e5), [1e5,1e6), [1e6,1e7), [1e7, 1e8/3.5] (main deltas) or [1e7, 1e8/5.1] (corner
deltas) on the grid of round 220.
Hypotheses for E q:
  A  (white tail, random phases)             : 0
  B  (pair form factor min(tau,1), tau = u / (2 ln(sqrt N g/2 pi)))  : minus the mass of the zeros still on the ramp
  B' (diagonal of the prime side only)       : (1/pi)(1/Ta - 1/Tb) * windowed sum of Lam_f(n)^2/n  - mass
Phases:
  zeros  : PARI lfunzeros to height 1500 (11a) and 1000 (37a) (cached), L'/L(1)
  theory : code checks, signals on the grid (cached), round 220's 42 known residuals reproduced, the sum of
           Lam_f(n)^2/n (a_p to 4e6), predictions and covariances -> r225_predictions.json  (BEFORE registration)
  blind  : all registered statistics and rules -> r225_blind.json                             (AFTER registration)
  posthoc: not registered: the aliasing rule with the realised kept signal; D(s) pooled in bins -> r225_posthoc.json
Usage: r225.py <zeros|theory|blind|posthoc> <scratch dir>     (the scratch dir must hold r220_grid.npz of `r220.py sieve`)
Conventions: rho = 1/2 + i gamma; sums over both signs of gamma; ell(g) = ln(sqrt N g/(2 pi)) for a curve,
(1/2) ln(g/(2 pi)) for zeta: the density of zeros is ell/pi per unit g > 0, the Heisenberg time is 2 ell.
"""
import sys, os, json, math, time, hashlib, functools
import numpy as np
print = functools.partial(print, flush=True)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r220 as R

OUT = R.OUT
PI = math.pi
H, U0, J = R.H, R.U0, R.J
CUTS = {'11a': [500.0, 1000.0, 1500.0], '37a': [500.0, 1000.0], 'zeta': [1000.0]}   # the last cut is the height of the list
# (PARI lfunzeros to 1500 costs 10 CPU minutes per curve; 37a is taken to 1000 only)
MAIN = [0.1, 0.5, 1.5, 2.5]                       # no prime power within 0.4 of 1 + delta
CORN = [1.0, 2.0, 3.0, 4.0]                       # 1 + delta = 2, 3, 4, 5
CSTEP = 0.1                                       # finite-difference step of the corner excess
DELTAS = MAIN + [d + s for d in CORN for s in (-CSTEP, 0.0, CSTEP)]
KMAX = {'main': R.kshift(2.5), 'corner': R.kshift(4.1)}   # the last window ends at x_J/(1 + delta_max) of its delta set
X2 = 4 * 10 ** 6                                  # a_p computed up to here for the sum of Lam_f^2/n
OBJ = ['11a', '37a', 'zeta']
TZETA = CUTS['zeta'][-1]


def bands_of(name):
    c = CUTS[name]
    return [(f'b{i}', c[i - 1], c[i]) for i in range(1, len(c))] + [('tail', c[-1], math.inf)]
SUBGRIDS = [(2, 0), (2, 1), (3, 0), (3, 1), (3, 2)]
TOL_GRID = 1e-4                                   # times (2 + delta): |q on a sub-grid - q on the full grid|
AL = [1, 3]                                       # indices of the deltas (0.5, 2.5) of the aliasing rules R4, R5
SWIN = [(0.0, 0.9), (-1.0, 0.0), (-2.0, -1.0)]    # windows in s = ell(T) - u/2 of the scaling rule R6
SDEL = [0, 1]                                     # indices of its deltas (0.1, 0.5)
NSIM = 2000


def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def windows(kind):
    """[(j0, j1)] base-point index ranges (j1 exclusive) of the four windows; kind = 'main' or 'corner'."""
    e = [int(math.ceil(a * math.log(10) / H - 1e-9)) for a in range(4)]
    return [(e[0], e[1]), (e[1], e[2]), (e[2], e[3]), (e[3], J - KMAX[kind] + 1)]


def kind_of(i):
    return 'main' if i < len(MAIN) else 'corner'


def ell(name, g):
    if name == 'zeta':
        return 0.5 * np.log(g / (2 * PI))
    return np.log(math.sqrt(R.CURVES[name]['N']) * g / (2 * PI))


def gstar(name, u):
    """the height whose Heisenberg time 2 ell(g) equals u"""
    if name == 'zeta':
        return 2 * PI * np.exp(u)
    return 2 * PI / math.sqrt(R.CURVES[name]['N']) * np.exp(u / 2)


def deg(name):
    return 1 if name == 'zeta' else 2


def K_exact(name, d):
    return d * R.D_zeta(d) if name == 'zeta' else R.K_closed(name, d)


def zsum(u, g):
    """-2 Re sum_{g} e^{i g u}/(1/2 + i g) on the points u"""
    out = np.zeros(len(u)); cz = 1 / (0.5 + 1j * g)
    for a in range(0, len(u), 1500):
        out[a:a + 1500] = -2 * np.real(np.exp(1j * np.outer(u[a:a + 1500], g)) @ cz)
    return out


def get_zeros(scr, name):
    if name == 'zeta':
        z = np.loadtxt(R.ZETA_ZEROS); return z[z < TZETA]
    z = np.load(os.path.join(scr, f'zeros_{name}.npy'))
    return z[(z > 0) & (z <= CUTS[name][-1])]


def cuts(name):
    return CUTS[name]


# ---------------------------------------------------------------- phase: zeros
def zeros(scr):
    pari = R.get_pari(); ok = True; con = {}
    for name, c in R.CURVES.items():
        t0 = time.time()
        pari(f'E=ellinit({c["coef"]})'); pari('L=lfuncreate(E)')
        zf = os.path.join(scr, f'zeros_{name}.npy'); TMAX = CUTS[name][-1]
        if not os.path.exists(zf):
            np.save(zf, np.array([float(v) for v in pari(f'lfunzeros(L,{TMAX})')]))
        z = np.load(zf); z = z[z <= TMAX]; g = z[z > 0]; ncen = int(np.sum(z == 0))
        lam1 = float(pari('lfun(L,3/2,1)/lfun(L,3/2)'))
        nexp = TMAX / PI * math.log(math.sqrt(c['N']) * TMAX / (2 * PI * math.e))
        good = (abs(g[0] - c['z1']) < 2e-8 and ncen == c['rank'] and abs(len(g) + ncen / 2 - nexp) < 3
                and np.min(np.diff(g)) > 1e-3)
        ok &= bool(good)
        con[name] = dict(lam1=lam1, nzeros=len(g), ncentral=ncen)
        print(f'{name}: {len(g)} zeros in (0, {TMAX:g}] + {ncen} central (density count {nexp:.2f}), first {g[0]:.8f}, '
              f'smallest gap {np.min(np.diff(g)):.4f}, L\'/L(1) = {lam1:.10f}, {time.time()-t0:.0f}s  [{"ok" if good else "FAIL"}]')
    json.dump(con, open(os.path.join(scr, 'r225_const.json'), 'w'))
    print('RESULT zeros:', 'PASS' if ok else 'FAIL')
    return ok


# ---------------------------------------------------------------- signals on the grid
def signals(scr, name):
    """dict: 'E' (prime side), 'el' (central + elementary terms), 'S<i>' (zeros in the i-th group), on u_0..u_J.
    Groups: the intervals between the cuts of CUTS[name], from 0."""
    f = os.path.join(scr, f'r225_sig_{name}.npz')
    if os.path.exists(f):
        return dict(np.load(f))
    u = U0 + H * np.arange(J + 1)
    psi = np.load(os.path.join(scr, 'r220_grid.npz'))['psi_' + name]
    g = get_zeros(scr, name); out = {}
    if name == 'zeta':
        x = np.exp(u)
        out['E'] = (psi - x) / np.sqrt(x)
        out['el'] = -math.log(2 * PI) * np.exp(-u / 2) - 0.5 * np.log1p(-np.exp(-2 * u)) * np.exp(-u / 2)
    else:
        con = json.load(open(os.path.join(scr, 'r225_const.json')))[name]
        c1 = 2 * con['lam1'] + R.A_N(R.CURVES[name]['N'])
        lam0 = -(c1 - 2 - con['lam1'])
        out['E'] = psi / np.exp(u / 2)
        out['el'] = -2 * R.CURVES[name]['rank'] - lam0 * np.exp(-u / 2) + 2 * np.exp(-u) + (2 / 3) * np.exp(-2 * u)
    lo = 0.0
    for i, T in enumerate(cuts(name)):
        out[f'S{i}'] = zsum(u, g[(g > lo) & (g <= T)]); lo = T
    np.savez(f, **out)
    return out


def shifted(A, k, j0, j1):
    return math.exp(k * H / 2) * A[j0 + k:j1 + k] - A[j0:j1]


def diag_mass(g, d):
    return 2 * float(np.sum(np.abs(R.wz(g, d)) ** 2))


def tail_mass(name, gk, d):
    """V_delta(T): closed form minus the kept zeros gk (positive ordinates) and minus the central zero."""
    r = 0 if name == 'zeta' else R.CURVES[name]['rank']
    return K_exact(name, d) - diag_mass(gk, d) - 4 * r * (math.sqrt(1 + d) - 1) ** 2


def alias_S(name, Lw, m):
    """sum over k >= 1 of (density of zeros at k Omega) (2 pi/Lw)/(k Omega)^2, Omega = 2 pi/(m h): the mass of the
    omitted zeros that the grid of step m h folds onto one kept frequency within the resolution of the window."""
    k = np.arange(1, 4001); Om = 2 * PI / (m * H)
    return float(np.sum(ell(name, k * Om) / PI * (2 * PI / Lw) / (k * Om) ** 2))


def alias_base(name, gk, deltas):
    """B_ab = sum_{kept gamma > 0} |w_a|^2 |w_b|^2 |rho|^2 + 2 r^2 (sqrt ya - 1)^2 (sqrt yb - 1)^2;
    Cov(cross_a, cross_b) = 16 S B_ab under random phases of the omitted zeros (cross = 2 mean F X on the grid)."""
    W2 = np.array([np.abs(R.wz(gk, d)) ** 2 for d in deltas])
    B = (W2 * (0.25 + gk * gk)) @ W2.T
    r = 0 if name == 'zeta' else R.CURVES[name]['rank']
    t0 = np.array([(math.sqrt(1 + d) - 1) ** 2 for d in deltas])
    return B + 2 * r * r * np.outer(t0, t0)


# ---------------------------------------------------------------- predictions
def def_tail(name, T, u):
    """B: mass (statistic E) of the zeros above T that are still on the ramp at time u:
    int_T^inf (2/g^2)(ell(g)/pi)(1 - u/(2 ell(g)))_+ dg = (2/pi)(ell(G) - u/2 + deg/2)/G, G = max(T, g*(u))."""
    G = np.maximum(T, gstar(name, u))
    return (2 / PI) * (ell(name, G) - u / 2 + deg(name) / 2) / G


def mu_B(name, band, g, d, uw, corner=True):
    """B for one cell; uw = base points of the window (subsampled); g = positive zeros of the band (None for the tail);
    corner=False: the lag-(ln y) correlation of the band is taken as fully present (hypothesis C0)."""
    y = 1 + d; ly = math.log(y); _, Ta, Tb = band[:3]
    if g is None:
        dd = y * def_tail(name, Ta, uw + ly) + def_tail(name, Ta, uw)
        frac = np.minimum(1.0, Ta / gstar(name, uw + ly / 2))          # share of the 1/g^2 mass above g*
        VE = band[3]['VE']; Vd = band[3]['V'][d]
        clag = ((y + 1) * VE - Vd) / (2 * math.sqrt(y))                # exact sum over |gamma|>T of cos(gamma ln y)/|rho|^2
        cr = clag * frac
    else:
        m = 2 / (0.25 + g * g); th = 2 * ell(name, g)
        dd = np.zeros(len(uw)); cr = np.zeros(len(uw)); cl = m * np.cos(g * ly)
        for a in range(0, len(uw), 400):
            ua = uw[a:a + 400, None]
            dd[a:a + 400] = (y * np.maximum(0, 1 - (ua + ly) / th) + np.maximum(0, 1 - ua / th)) @ m
            cr[a:a + 400] = ((ua + ly / 2) < th) @ cl
    out = -float(np.mean(dd))
    if corner:
        out += 2 * math.sqrt(y) * float(np.mean(cr))
    return out


def bandfac(band):
    Ta, Tb = band[1], band[2]
    return (2 / PI) * (math.atan(2 * Tb) - math.atan(2 * Ta)) if Tb < math.inf else (2 / PI) * (PI / 2 - math.atan(2 * Ta))


def cov_band(g, deltas, Lw, f):
    """random phases at the true ordinates: Cov(mean X_a^2, mean X_b^2) = 4 Re p^T S conj(p), p = w_a conj(w_b),
    S_jk = sinc^2((g_j - g_k) Lw/2) f_j f_k, j != k (f = 1: hypothesis A)."""
    W = np.array([R.wz(g, d) for d in deltas])
    S = R.sinc2((g[:, None] - g[None, :]).ravel(), Lw).reshape(len(g), len(g)) * np.outer(f, f)
    np.fill_diagonal(S, 0.0)
    n = len(deltas); C = np.zeros((n, n))
    for a in range(n):
        for b in range(a, n):
            p = W[a] * np.conj(W[b])
            C[a, b] = C[b, a] = 4 * float(np.real(p @ S @ np.conj(p)))
    return C


def cov_tail(name, T, deltas, Lw, umid, mode):
    """continuum form of the pair formula for the zeros above T (two zeros at distance theta inside the window
    resolution; the fast phase in g averaged out; -1 for the missing neighbour of a rigid spectrum):
      Cov_ab = 4 int_T^inf (ell/pi) g^-4 F(g)^2 [ (2 ell/Lw) Q_ab(Lam) - Q_ab(1) ] dg,
      Q_ab(Lam) = ya yb Lam(la - lb) + ya Lam(la) + yb Lam(lb) + 1  (a != b),  (y+1)^2 + 2 y Lam(l)  (a = b),
      Lam(c) = max(0, 1 - |c|/Lw), l = ln y   (the triangle is the transform of sinc^2).
    F = 1 (A), min(1, u/(2 ell)) (B), u/(2 ell) (B'). Returns the matrix and the two integrals."""
    s = (np.arange(4000) + 0.5) / 4000; g = T / s
    l = ell(name, g)
    F = 1.0 if mode == 'A' else (np.minimum(1.0, umid / (2 * l)) if mode == 'B' else umid / (2 * l))
    wgt = 4 * (l / PI) * F ** 2 * s ** 2 / T ** 3 / 4000
    I1 = float(np.sum(wgt * 2 * l / Lw)); I0 = float(np.sum(wgt))
    y = [1 + d for d in deltas]; ly = [math.log(v) for v in y]
    tri = lambda c: max(0.0, 1 - abs(c) / Lw)
    n = len(y); C = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            if a == b:
                q1 = (y[a] + 1) ** 2 + 2 * y[a] * tri(ly[a]); q0 = (y[a] + 1) ** 2 + 2 * y[a]
            else:
                q1 = y[a] * y[b] * tri(ly[a] - ly[b]) + y[a] * tri(ly[a]) + y[b] * tri(ly[b]) + 1; q0 = (y[a] + 1) * (y[b] + 1)
            C[a, b] = I1 * q1 - I0 * q0
    return C, (I1, I0)


def lam2_sums(scr):
    """C2[name][j] = sum_{n <= x_j} Lam_f(n)^2/n (analytic normalisation; prime powers included), exact for x_j <= X2,
    continued by (u_j^2 - u_a^2)/2 beyond. zeta: Lam(n)^2/n. Returns dict of arrays over j = 0..J and the checks."""
    f = os.path.join(scr, 'r225_lam2.npz')
    if os.path.exists(f):
        return dict(np.load(f))
    pari = R.get_pari()
    ps = np.array(str(pari(f'primes([2,{X2}])'))[1:-1].split(','), dtype=np.int64)
    lp = np.log(ps.astype(float)); out = {'nprimes': np.array(len(ps))}
    jx = int(math.floor((math.log(X2) - U0) / H))
    u = U0 + H * np.arange(J + 1)
    for name in OBJ:
        bins = np.zeros(J + 2)
        if name == 'zeta':
            t = None
        else:
            c = R.CURVES[name]
            pari(f'E=ellinit({c["coef"]})')
            ap = np.array(str(pari(f'apply(p->ellap(E,p),primes([2,{X2}]))'))[1:-1].split(','), dtype=np.int64)
            assert [int(v) for v in ap[:6]] == c['ap'] and np.all(ap * ap <= 4 * ps + 1)
            t = ap / np.sqrt(ps)
        s0 = np.full(len(ps), 2.0); s1 = t.copy() if t is not None else None
        q = ps.astype(float); k = 1
        act = np.ones(len(ps), dtype=bool)
        while act.any():
            if name == 'zeta':
                val = np.ones(int(act.sum()))
            elif k == 1:
                val = t[act]
            else:
                bad = ps[act] == c['bad']
                s0a, s1a = s0[act], s1[act]
                new = t[act] * s1a - s0a
                s0[act], s1[act] = s1a, new
                val = np.where(bad, t[act] ** k, new)
            idx = np.clip(np.ceil((np.log(q[act]) - U0) / H - 1e-9), 0, J + 1).astype(np.int64)
            np.add.at(bins, idx, (val * lp[act]) ** 2 / q[act])
            q = q * ps; k += 1
            act = q <= X2
        C = np.cumsum(bins)[:J + 1]
        C[jx + 1:] = C[jx] + 0.5 * (u[jx + 1:] ** 2 - u[jx] ** 2)
        out[name] = C
    out['jx'] = np.array(jx)
    np.savez(f, **out)
    return out


def build_cells(scr, verbose=True):
    """all predictions, masses and covariances. Returns the prediction dict (also the content of the JSON file)."""
    wins = {kd: windows(kd) for kd in KMAX}; lam2 = lam2_sums(scr)
    wd = lambda kd: [dict(j0=a, j1=b, x0=math.exp(U0 + a * H), x1=math.exp(U0 + (b - 1) * H), Lw=(b - a) * H) for a, b in wins[kd]]
    pred = dict(grid=dict(h=H, J=J, U0=U0), windows=wd('main'), windows_corner=wd('corner'), deltas_nominal=DELTAS, deltas=[R.dk(d) for d in DELTAS],
                kshift=[R.kshift(d) for d in DELTAS], main=MAIN, corners=CORN, cstep=CSTEP, objects={})
    for name in OBJ:
        g = get_zeros(scr, name)
        if name == 'zeta':
            c1 = 2 + R.EG - math.log(4 * PI); cen = 0
        else:
            con = json.load(open(os.path.join(scr, 'r225_const.json')))[name]
            c1 = 2 * con['lam1'] + R.A_N(R.CURVES[name]['N']); cen = R.CURVES[name]['rank']
        bands = bands_of(name)
        ob = dict(c1=c1, bands={})
        for bd in bands:
            bname, Ta, Tb = bd
            gb = g[(g > Ta) & (g <= Tb)] if Tb < math.inf else None
            gk = g[g <= Ta]
            info = dict(Ta=Ta, Tb=(None if gb is None else Tb), nz=(None if gb is None else len(gb)))
            mass = {}
            for d0 in DELTAS:
                d = R.dk(d0)
                if gb is None:        # exact tail mass: closed form minus the kept zeros and the central zero
                    mass[d0] = tail_mass(name, gk, d)
                else:
                    mass[d0] = diag_mass(gb, d)
            info['mass'] = [mass[d0] for d0 in DELTAS]
            aux = None
            if gb is None:
                VE = c1 - 4 * cen - 2 * float(np.sum(1 / (0.25 + gk * gk)))
                aux = dict(VE=VE, V={R.dk(d0): mass[d0] for d0 in DELTAS})
                info['VE'] = VE
            cells = []
            for wi in range(4):
                row = dict(window=wi, mu_B=[], mu_C0=[], mu_Bp=[])
                for i, d0 in enumerate(DELTAS):
                    j0, j1 = wins[kind_of(i)][wi]; Lw = (j1 - j0) * H
                    uw = U0 + H * np.arange(j0, j1, 25)
                    d = R.dk(d0); k = R.kshift(d0); y = 1 + d
                    b4 = (bname, Ta, Tb, aux)
                    row['mu_B'].append(mu_B(name, b4, gb, d, uw))
                    row['mu_C0'].append(mu_B(name, b4, gb, d, uw, corner=False))
                    C = lam2[name]
                    s2 = y * (C[j1 - 1 + k] - C[j0 + k]) + (C[j1 - 1] - C[j0])
                    row['mu_Bp'].append(bandfac(bd) * s2 / Lw - mass[d0])
                dl = [R.dk(d0) for d0 in DELTAS]; nm = len(MAIN)
                for md in ('A', 'B', 'Bp'):
                    Cs = {}
                    for kd in (('corner', 'main') if wi == 3 else ('corner',)):
                        j0, j1 = wins[kd][wi]; Lw = (j1 - j0) * H; umid = U0 + H * (j0 + j1 - 1) / 2
                        if gb is None:
                            Cs[kd] = cov_tail(name, Ta, dl, Lw, umid, md)[0]
                        else:
                            tau = umid / (2 * ell(name, gb))
                            Cs[kd] = cov_band(gb, dl, Lw, {'A': np.ones(len(gb)), 'B': np.minimum(1.0, tau), 'Bp': tau}[md])
                    C = Cs['corner']
                    if wi == 3:          # main deltas on their own (longer) last window; main x corner entries are not used
                        C[:nm, :nm] = Cs['main'][:nm, :nm]; C[:nm, nm:] = 0.0; C[nm:, :nm] = 0.0
                    row['cov_' + md] = C.tolist()
                cells.append(row)
                if verbose:
                    print(f'   {name} {bname} W{wi+1}: mu_B(main) ' + ' '.join(f'{v:+.5f}' for v in row['mu_B'][:4]) +
                          '  mu_Bp ' + ' '.join(f'{v:+.5f}' for v in row['mu_Bp'][:4]) +
                          '  sd_A ' + ' '.join(f'{math.sqrt(row["cov_A"][i][i]):.5f}' for i in range(4)) +
                          '  sd_B ' + ' '.join(f'{math.sqrt(row["cov_B"][i][i]):.5f}' for i in range(4)))
            info['cells'] = cells
            ob['bands'][bname] = info
        # aliasing of the omitted zeros onto the kept ones (cross term 2 mean F X), deltas AL
        dal = [R.dk(DELTAS[i]) for i in AL]
        gl = g[g <= cuts(name)[-1]]
        ob['alias'] = [(16 * alias_S(name, (b - a) * H, 1) * alias_base(name, gl, dal)).tolist() for a, b in wins['main']]
        if name != 'zeta':           # full window, T = 1000, sub-grids: components e2 (step 2), f1, f2 (step 3)
            g1 = g[g <= 1000.0]; Bm = alias_base(name, g1, dal)
            Lf = np.array([(J - R.kshift(DELTAS[i]) + 1) * H for i in AL]); Lg = np.sqrt(np.outer(Lf, Lf))
            S = {m: np.array([[alias_S(name, Lg[a, b], m) for b in range(2)] for a in range(2)]) for m in (1, 2, 3)}
            ob['alias_full'] = dict(full=(16 * S[1] * Bm).tolist(), e2=(16 * (S[2] - S[1]) * Bm).tolist(),
                                    f=(16 * (S[3] - S[1]) * Bm).tolist())
            sc = []
            for T in cuts(name):
                gk = g[g <= T]; lT = float(ell(name, T))
                c1 = ob['c1']; VE = c1 - 4 * cen - 2 * float(np.sum(1 / (0.25 + gk * gk)))
                for si, (slo, shi) in enumerate(SWIN):
                    j0 = int(math.ceil((2 * (lT - shi) - U0) / H)); j1 = int(math.ceil((2 * (lT - slo) - U0) / H))
                    assert j0 >= 0 and j1 - 1 + max(R.kshift(DELTAS[i]) for i in SDEL) <= J, (name, T, si)
                    Lw = (j1 - j0) * H; uw = U0 + H * np.arange(j0, j1, 25); umid = U0 + H * (j0 + j1 - 1) / 2
                    ds = [R.dk(DELTAS[i]) for i in SDEL]
                    V = {d: tail_mass(name, gk, d) for d in ds}
                    b4 = ('tail', T, math.inf, dict(VE=VE, V=V))
                    # the same window in u for every T (the window of T = 1000): the alternative 'no scaling in T'
                    l0 = float(ell(name, 1000.0)); uf = uw + 2 * (l0 - lT)
                    sc.append(dict(T=T, swin=si, j0=j0, j1=j1, Lw=Lw, mass=[V[d] for d in ds],
                                   mu_B=[mu_B(name, b4, None, d, uw) for d in ds],
                                   mu_fix=[mu_B(name, b4, None, d, uf) for d in ds],
                                   cov=cov_tail(name, T, ds, Lw, umid, 'B')[0].tolist()))
            ob['scaling'] = sc
        pred['objects'][name] = ob
    return pred


# ---------------------------------------------------------------- rule machinery (shared by theory and blind)
def corner_matrix():
    """rows: corner excess e_n = q(n-1) - (q(n-1-s) + q(n-1+s))/2 as a combination of the 16 deltas"""
    M = np.zeros((len(CORN), len(DELTAS)))
    for i in range(len(CORN)):
        M[i, 4 + 3 * i] = -0.5; M[i, 5 + 3 * i] = 1.0; M[i, 6 + 3 * i] = -0.5
    return M


def blocks(pred, names, kind):
    """list of (label, mu dict by hypothesis, cov dict by hypothesis, selector matrix) per (object, band, window)."""
    Mc = corner_matrix(); Mm = np.eye(len(DELTAS))[:4]
    M = Mm if kind == 'main' else Mc
    out = []
    for name in names:
        for bname, info in pred['objects'][name]['bands'].items():
            for row in info['cells']:
                mu = {'A': np.zeros(len(M)), 'B': M @ np.array(row['mu_B']), 'Bp': M @ np.array(row['mu_Bp']),
                      'C0': M @ np.array(row['mu_C0'])}
                if kind == 'main':
                    mu['C0'] = mu['B']
                cov = {h: M @ np.array(row['cov_' + h]) @ M.T for h in ('A', 'B', 'Bp')}
                cov['C0'] = cov['B']
                cov = dict(cov, **{'i' + h: np.linalg.inv(c) for h, c in cov.items()})
                out.append(((name, bname, row['window']), mu, cov, M))
    return out


def chi2(blks, qs, hyp):
    """pooled chi-square of hypothesis hyp (its own mean and covariance); qs = list of observed vectors per block"""
    return float(sum((q - mu[hyp]) @ cov['i' + hyp] @ (q - mu[hyp]) for (_, mu, cov, _), q in zip(blks, qs)))


def slope(blks, qs, hyp='B'):
    num = sum(mu[hyp] @ cov['i' + hyp] @ q for (_, mu, cov, _), q in zip(blks, qs))
    den = sum(mu[hyp] @ cov['i' + hyp] @ mu[hyp] for (_, mu, cov, _) in blks)
    return float(num / den), float(1 / math.sqrt(den))


def simulate(blks, hyps, thr, seed):
    """pass probability of 'chi2_H <= thr' when the truth is H' (mean and covariance of H')."""
    rng = np.random.default_rng(seed); res = {}
    for truth in hyps:
        Ls = [np.linalg.cholesky(cov[truth]) for (_, mu, cov, _) in blks]
        cnt = {h: 0 for h in hyps}; sl = []
        for _ in range(NSIM):
            qs = [mu[truth] + L @ rng.standard_normal(len(L)) for (_, mu, cov, _), L in zip(blks, Ls)]
            for h in hyps:
                cnt[h] += chi2(blks, qs, h) <= thr
            if 'B' in hyps and len(sl) < 500:
                sl.append(slope(blks, qs)[0])
        res[truth] = dict(passes={h: cnt[h] / NSIM for h in hyps}, slope_mean=float(np.mean(sl)) if sl else None,
                          slope_sd=float(np.std(sl)) if sl else None)
    return res


def scaling_chi2(pred, val):
    """val[(name, T, si)] = vector q over SDEL. chi-square of 'T q_T on the window of s is the same for all T'
    (weighted mean per curve and window; covariances T^2 cov of the cells, cells taken as independent)."""
    tot = 0.0; dof = 0
    for name in ('11a', '37a'):
        for si in range(len(SWIN)):
            rows = [r for r in pred['objects'][name]['scaling'] if r['swin'] == si]
            P = [np.linalg.inv(r['T'] ** 2 * np.array(r['cov'])) for r in rows]
            Sv = [r['T'] * np.asarray(val[(name, r['T'], si)]) for r in rows]
            mean = np.linalg.solve(sum(P), sum(p @ v for p, v in zip(P, Sv)))
            tot += float(sum((v - mean) @ p @ (v - mean) for p, v in zip(P, Sv))); dof += len(SDEL) * (len(rows) - 1)
    return tot, dof


def scaling_sim(pred, thr, seed):
    rng = np.random.default_rng(seed); out = {}
    for truth in ('mu_B', 'mu_fix'):
        cnt = 0
        for _ in range(NSIM):
            val = {}
            for name in ('11a', '37a'):
                for r in pred['objects'][name]['scaling']:
                    val[(name, r['T'], r['swin'])] = np.array(r[truth]) + np.linalg.cholesky(np.array(r['cov'])) @ rng.standard_normal(len(SDEL))
            cnt += scaling_chi2(pred, val)[0] <= thr
        out[truth] = cnt / NSIM
    return out


def rule_sets(pred):
    from scipy.stats import chi2 as c2
    sets = {'R1_main_curves': (blocks(pred, ['11a', '37a'], 'main'), ['A', 'B', 'Bp']),
            'R2_corner_curves': (blocks(pred, ['11a', '37a'], 'corner'), ['C0', 'B', 'Bp']),
            'R3_zeta_main': (blocks(pred, ['zeta'], 'main'), ['A', 'B', 'Bp']),
            'R3_zeta_corner': (blocks(pred, ['zeta'], 'corner'), ['A', 'B', 'Bp'])}
    out = {}
    for key, (blks, hyps) in sets.items():
        dof = sum(len(b[3]) for b in blks)
        out[key] = dict(blks=blks, hyps=hyps, dof=dof, thr=float(c2.ppf(0.99, dof)))
    return out


# ---------------------------------------------------------------- phase: theory
def theory(scr):
    ok = True
    th = json.load(open(os.path.join(OUT, 'r220_theory.json')))
    pr = json.load(open(os.path.join(OUT, 'r220_primes.json')))
    gsha = sha(os.path.join(scr, 'r220_grid.npz'))
    print(f'r220_grid.npz sha256 {gsha}')
    con = json.load(open(os.path.join(scr, 'r225_const.json')))
    chk = []
    for name, c in R.CURVES.items():
        g = get_zeros(scr, name)
        c1 = 2 * con[name]['lam1'] + R.A_N(c['N'])
        ref = {'11a': 0.25465112, '37a': 4.37789915}[name]
        chk += [(f'{name} first zero {g[0]:.8f}', abs(g[0] - c['z1']) < 2e-8), (f'{name} c_1 = {c1:.8f}', abs(c1 - ref) < 1e-8),
                (f'{name} zeros to 1000: {int(np.sum(g <= 1000))} (round 220: {th["curves"][name]["nzeros"]})',
                 int(np.sum(g <= 1000)) == th['curves'][name]['nzeros'])]
    # known: round 220's 42 residuals (T = 1000, window [1e4, 1e8/(1+delta)], all grid points)
    known = {}
    for name in R.CURVES:
        t0 = time.time()
        s = signals(scr, name); g = get_zeros(scr, name); gk = g[g <= 1000]
        Z = s['el'] + s['S0'] + s['S1']; Rt = s['E'] - Z
        rows = []; worst = 0.0
        for r, m in zip(th['curves'][name]['levels'], pr['levelsZ'][name]):
            d, k = r['delta'], r['k']; n = J - k + 1
            Fx = shifted(Z, k, 0, n); Xx = shifted(Rt, k, 0, n)
            V = tail_mass(name, gk, d)
            qq = float(np.mean(Xx * Xx)) - V; cr = 2 * float(np.mean(Fx * Xx))
            worst = max(worst, abs(qq + cr - m['diff']))
            rows.append(dict(nominal=r['nominal'], delta=d, residual=qq + cr, q=qq, cross=cr, r220=m['diff']))
        known[name] = rows
        chk.append((f'{name}: round 220\'s 21 residuals reproduced, largest difference {worst:.1e}', worst < 1e-5))
        print(f'   {name}: signals and known residuals in {time.time()-t0:.0f}s')
    signals(scr, 'zeta')
    lam2 = lam2_sums(scr)
    import sympy
    chk.append((f'pi(4e6) = {int(lam2["nprimes"])} (sympy {int(sympy.primepi(X2))})', int(lam2['nprimes']) == int(sympy.primepi(X2))))
    # asymptotic increment of the sum of Lam_f^2/n against the exact one on [1e6, 4e6]
    j6 = int(math.ceil(2 * math.log(10) / H)); jx = int(lam2['jx']); u = U0 + H * np.arange(J + 1)
    for name in OBJ:
        ex = float(lam2[name][jx] - lam2[name][j6]); asy = 0.5 * (u[jx] ** 2 - u[j6] ** 2)
        chk.append((f'{name}: sum of Lam^2/n over (1e6, 4e6]: exact {ex:.4f}, (u1^2-u0^2)/2 = {asy:.4f}', abs(ex - asy) < 0.1))
    pred = build_cells(scr)
    pred['r220_grid_sha256'] = gsha
    # the known residuals against B and B' on the full window (not blind; T = 1000, tail formula)
    print('== known cells (round 220, T = 1000, full window): delta, measured residual, q, cross, B, B\'')
    for name in R.CURVES:
        g = get_zeros(scr, name); gk = g[g <= 1000]
        c1 = pred['objects'][name]['c1']
        VE = c1 - 4 * R.CURVES[name]['rank'] - 2 * float(np.sum(1 / (0.25 + gk * gk)))
        for r in known[name]:
            d = r['delta']; k = R.kshift(r['nominal']); n = J - k + 1; y = 1 + d
            uw = U0 + H * np.arange(0, n, 50)
            V = tail_mass(name, gk, d)
            r['B'] = mu_B(name, ('tail', 1000.0, math.inf, dict(VE=VE, V={d: V})), None, d, uw)
            C = lam2[name]
            r['Bp'] = (y * (C[n - 1 + k] - C[k]) + (C[n - 1] - C[0])) / (PI * 1000.0 * (n * H)) - V
            r['cross_sd'] = math.sqrt(16 * alias_S(name, n * H, 1) * float(alias_base(name, gk, [d])[0, 0]))
            print(f'   {name} {d:.5f} {r["residual"]:+.5f} {r["q"]:+.5f} {r["cross"]:+.2e} {r["B"]:+.5f} {r["Bp"]:+.5f}'
                  f'   aliasing sd {r["cross_sd"]:.2e}, cross/sd {r["cross"] / r["cross_sd"]:+.2f}')
        zz = np.array([r['cross'] / r['cross_sd'] for r in known[name]])
        print(f'   {name}: known cross terms in units of the aliasing sd: mean {zz.mean():+.2f}, rms {math.sqrt(np.mean(zz ** 2)):.2f}')
    pred['known'] = known
    rs = rule_sets(pred); pred['rules'] = {}
    for i, (key, v) in enumerate(rs.items()):
        sim = simulate(v['blks'], v['hyps'], v['thr'], 225 + i)
        pred['rules'][key] = dict(dof=v['dof'], threshold=v['thr'], hypotheses=v['hyps'], simulation=sim)
        print(f'== {key}: dof {v["dof"]}, threshold (0.99 quantile) {v["thr"]:.2f}; P(chi2_H <= threshold | truth):')
        for truth, s in sim.items():
            print(f'   truth {truth}: ' + ', '.join(f'{h}: {p:.3f}' for h, p in s['passes'].items()) +
                  (f'; slope on B: {s["slope_mean"]:+.3f} +- {s["slope_sd"]:.3f}' if s['slope_mean'] is not None else ''))
    from scipy.stats import chi2 as c2
    dofs = 2 * len(SDEL) * len(SWIN) + 1 * len(SDEL) * len(SWIN)
    thr6 = float(c2.ppf(0.99, dofs))
    sim6 = scaling_sim(pred, thr6, 231)
    pred['rules']['R6_scaling'] = dict(dof=dofs, threshold=thr6, simulation=sim6)
    print(f'== R6_scaling: dof {dofs}, threshold {thr6:.2f}; P(pass | sharp B with scaling) = {sim6["mu_B"]:.3f}, '
          f'P(pass | same deficit at fixed x for every T) = {sim6["mu_fix"]:.3f}')
    for key, dof in (('R4_alias', 2 * 4 * len(OBJ)), ('R5_subgrid_cross', 2 * 3 * 2)):
        pred['rules'][key] = dict(dof=dof, threshold=float(c2.ppf(0.99, dof)))
        print(f'== {key}: dof {dof}, threshold {pred["rules"][key]["threshold"]:.2f}')
    pf = os.path.join(OUT, 'r225_predictions.json')
    json.dump(pred, open(pf, 'w'), indent=0)
    print(f'r225_predictions.json sha256 {sha(pf)}')
    for nm, good in chk:
        print(f'   [{"ok" if good else "FAIL"}] {nm}'); ok &= bool(good)
    print('RESULT theory:', 'PASS' if ok else 'FAIL')
    return ok


# ---------------------------------------------------------------- phase: blind
def blind(scr):
    pf = os.path.join(OUT, 'r225_predictions.json')
    pred = json.load(open(pf)); wins = windows('main'); winsk = {kd: windows(kd) for kd in KMAX}
    print(f'r225_predictions.json sha256 {sha(pf)}')
    res = dict(pred_sha256=sha(pf), q={}, cross={}, interband={}, residual_T={}, subgrid={}, rules={})
    ks = [R.kshift(d) for d in DELTAS]
    for name in OBJ:
        s = signals(scr, name); g = get_zeros(scr, name)
        ncut = len(cuts(name)); Tl = cuts(name)[-1]
        Z = s['el'] + sum(s[f'S{i}'] for i in range(ncut)); Rt = s['E'] - Z
        sig = {'tail': Rt}
        for i in range(1, ncut):
            sig[f'b{i}'] = s[f'S{i}']
        res['q'][name] = {}; res['cross'][name] = []; res['interband'][name] = []
        for bname, info in pred['objects'][name]['bands'].items():
            rows = []
            for wi in range(4):
                rows.append([float(np.mean(shifted(sig[bname], k, *winsk[kind_of(i)][wi]) ** 2)) - m
                             for i, (k, m) in enumerate(zip(ks, info['mass']))])
            res['q'][name][bname] = rows
        for wi, (j0, j1) in enumerate(wins):       # kept x tail and band x band, x tail
            res['cross'][name].append([2 * float(np.mean(shifted(Z, k, j0, j1) * shifted(Rt, k, j0, j1))) for k in ks[:4]])
            bn = list(sig)
            res['interband'][name].append({a + '.' + b: [2 * float(np.mean(shifted(sig[a], k, j0, j1) * shifted(sig[b], k, j0, j1)))
                                           for k in ks[:4]] for ia, a in enumerate(bn) for b in bn[ia + 1:]})
        # descriptive: the round-220 residual K_hat - OD_T - K_f for every cut T and window start x0, 21 levels
        res['residual_T'][name] = []
        for ci, T in enumerate(cuts(name)):
            ZT = s['el'] + sum(s[f'S{i}'] for i in range(ci + 1)); RT = s['E'] - ZT; gk = g[g <= T]
            for xi, a in enumerate((0, 1, 2)):
                j0 = wins[a][0]; rr = []
                for d0 in R.LEVELS:
                    k = R.kshift(d0); d = R.dk(d0); n = J - k + 1
                    X = shifted(RT, k, j0, n); F = shifted(ZT, k, j0, n)
                    V = tail_mass(name, gk, d)
                    rr.append(dict(delta=d, q=float(np.mean(X * X)) - V, cross=2 * float(np.mean(F * X))))
                res['residual_T'][name].append(dict(T=T, x0=10.0 ** (4 + a), rows=rr))
        # sub-grids (step m h, offset o h): the residual at T = 1000 on the full window, main deltas
        if name != 'zeta':
            ZT = s['el'] + s['S0'] + s['S1']; RT = s['E'] - ZT; gk = g[g <= 1000]
            sub = []
            for d0 in MAIN:
                k = R.kshift(d0); d = R.dk(d0); n = J - k + 1
                Xs = shifted(RT, k, 0, n); FX = 2 * shifted(ZT, k, 0, n) * Xs; XX = Xs * Xs
                V = tail_mass(name, gk, d)
                sub.append(dict(delta=d, q_full=float(np.mean(XX)) - V, cross_full=float(np.mean(FX)),
                                q_sub=[float(np.mean(XX[o::m])) - V for m, o in SUBGRIDS],
                                cross_sub=[float(np.mean(FX[o::m])) for m, o in SUBGRIDS]))
            res['subgrid'][name] = sub
            # scaling cells: tail above every cut T on the windows of s
            res.setdefault('scaling', {})[name] = []
            for r in pred['objects'][name]['scaling']:
                ci = cuts(name).index(r['T'])
                RT = s['E'] - s['el'] - sum(s[f'S{i}'] for i in range(ci + 1))
                res['scaling'][name].append(dict(T=r['T'], swin=r['swin'], q=[
                    float(np.mean(shifted(RT, ks[i], r['j0'], r['j1']) ** 2)) - m for i, m in zip(SDEL, r['mass'])]))
            # descriptive: the scaling function D(s) from the tail at delta = 0.05, windows of length 1 in u
            res.setdefault('Dtable', {})[name] = []
            k = R.kshift(0.05); d = R.dk(0.05); y = 1 + d; ly = math.log(y); nb = int(round(1.0 / H))
            for ci, T in enumerate(cuts(name)):
                RT = s['E'] - s['el'] - sum(s[f'S{i}'] for i in range(ci + 1)); gk = g[g <= T]
                V = tail_mass(name, gk, d); lT = float(ell(name, T))
                for a in range(0, J - k + 1 - nb, nb):
                    qq = float(np.mean(shifted(RT, k, a, a + nb) ** 2)) - V
                    uw = U0 + H * np.arange(a, a + nb, 25)
                    sharp = float(np.mean(y * def_tail(name, T, uw + ly) + def_tail(name, T, uw)))
                    smid = lT - (U0 + H * (a + nb / 2) + ly * y / (y + 1)) / 2
                    res['Dtable'][name].append(dict(T=T, s=smid, D=-qq * PI * T / (2 * (y + 1)), D_sharp=sharp * PI * T / (2 * (y + 1)),
                                                    sd=math.sqrt(cov_tail(name, T, [d], nb * H, U0 + H * (a + nb / 2), 'B')[0][0, 0])
                                                    * PI * T / (2 * (y + 1))))
    # ---- rules
    rs = rule_sets(pred); allok = True

    def obs(blks):
        return [M @ np.array(res['q'][nm][bn][wi]) for (nm, bn, wi), _, _, M in blks]
    for key, v in rs.items():
        qs = obs(v['blks'])
        out = dict(dof=v['dof'], threshold=v['thr'], chi2={h: chi2(v['blks'], qs, h) for h in v['hyps']})
        out['pass'] = {h: bool(out['chi2'][h] <= v['thr']) for h in v['hyps']}
        if 'B' in v['hyps']:
            out['slope_B'], out['slope_sd'] = slope(v['blks'], qs)
        res['rules'][key] = out
        print(f'{key}: dof {v["dof"]}, threshold {v["thr"]:.2f}: ' +
              ', '.join(f'chi2_{h} = {x:.1f} ({"pass" if x <= v["thr"] else "fail"})' for h, x in out['chi2'].items()) +
              (f'; slope on B {out["slope_B"]:+.3f} +- {out["slope_sd"]:.3f}' if 'slope_B' in out else ''))
    # by-band breakdown (reported)
    for key in ('R1_main_curves', 'R2_corner_curves'):
        v = rs[key]; qs = obs(v['blks']); bb = {}
        for (lab, mu, cov, M), q in zip(v['blks'], qs):
            for h in v['hyps']:
                bb.setdefault((lab[0], lab[1], h), 0.0)
                bb[(lab[0], lab[1], h)] += float((q - mu[h]) @ cov['i' + h] @ (q - mu[h]))
        res['rules'][key]['by_band'] = {'/'.join(k): x for k, x in bb.items()}
        print(f'   {key} by object/band/hypothesis (16 dof each): ' + ', '.join(f'{"/".join(k)} {x:.1f}' for k, x in bb.items()))
    # R4: the cross term kept x tail is aliasing: mean 0, covariance 16 S B
    x4 = 0.0
    for name in OBJ:
        for wi in range(4):
            v = np.array([res['cross'][name][wi][i] for i in AL])
            x4 += float(v @ np.linalg.solve(np.array(pred['objects'][name]['alias'][wi]), v))
    t4 = pred['rules']['R4_alias']['threshold']; r4 = x4 <= t4
    res['rules']['R4_alias'] = dict(chi2=x4, threshold=t4, dof=pred['rules']['R4_alias']['dof'], **{'pass': bool(r4)})
    print(f'R4 (cross term kept x tail = aliasing, 24 dof): chi2 = {x4:.1f}, threshold {t4:.2f}: {"PASS" if r4 else "FAIL"}')
    # R5: sub-grids. (a) q does not move; (b) the cross term moves as aliasing predicts
    sg = max(abs(x - r['q_full']) / (2 + r['delta']) for name in res['subgrid'] for r in res['subgrid'][name] for x in r['q_sub'])
    x5 = 0.0
    for name in res['subgrid']:
        rr = [res['subgrid'][name][i] for i in AL]; af = pred['objects'][name]['alias_full']
        cs = np.array([r['cross_sub'] for r in rr]); cf = np.array([r['cross_full'] for r in rr])
        comp = {'e2': (cs[:, 0] - cs[:, 1]) / 2, 'f1': cs[:, 2] - cf, 'f2': (cs[:, 3] - cs[:, 4]) / math.sqrt(3)}
        for key, v in comp.items():
            x5 += float(v @ np.linalg.solve(np.array(af['e2' if key == 'e2' else 'f']), v))
        res['subgrid_components_' + name] = {k_: v.tolist() for k_, v in comp.items()}
    t5 = pred['rules']['R5_subgrid_cross']['threshold']; r5 = sg <= TOL_GRID and x5 <= t5
    res['rules']['R5_subgrid'] = dict(largest_q_shift=sg, tol=TOL_GRID, chi2_cross=x5, threshold=t5, dof=12, **{'pass': bool(r5)})
    print(f'R5 (sub-grids): largest |q_sub - q_full|/(2+delta) = {sg:.2e} (tolerance {TOL_GRID:.0e}); cross components chi2 = {x5:.1f} '
          f'(12 dof, threshold {t5:.2f}): {"PASS" if r5 else "FAIL"}')
    # R6: scaling in T
    val = {(name, r['T'], r['swin']): r['q'] for name in res['scaling'] for r in res['scaling'][name]}
    x6, d6 = scaling_chi2(pred, val); t6 = pred['rules']['R6_scaling']['threshold']; r6 = x6 <= t6
    res['rules']['R6_scaling'] = dict(chi2=x6, dof=d6, threshold=t6, **{'pass': bool(r6)})
    print(f'R6 (scaling: T q_T on the window of s = ell(T) - u/2 is the same for every T; {d6} dof): chi2 = {x6:.1f}, threshold {t6:.2f}: '
          f'{"PASS" if r6 else "FAIL"}')
    for name in res['scaling']:
        print(f'== {name}: scaling cells: T, s-window, T q (delta 0.1, 0.5) | sharp B | sd')
        for r, p in zip(res['scaling'][name], pred['objects'][name]['scaling']):
            print(f'   T {r["T"]:6.0f} s in {SWIN[r["swin"]]}: ' + ' '.join(f'{r["T"] * v:+.4f}' for v in r['q']) + ' | ' +
                  ' '.join(f'{r["T"] * v:+.4f}' for v in p['mu_B']) + ' | ' +
                  ' '.join(f'{r["T"] * math.sqrt(p["cov"][i][i]):.4f}' for i in range(len(SDEL))))
        print(f'== {name}: scaling function D(s) = -q pi T/(2 (y+1)) at delta = 0.05, unit windows in u: T, s, measured, sharp, sd')
        for r in res['Dtable'][name]:
            print(f'   T {r["T"]:6.0f} s {r["s"]:+.3f}: {r["D"]:+.3f}  {r["D_sharp"]:+.3f}  {r["sd"]:.3f}')
    # ---- tables
    for name in OBJ:
        for bname, info in pred['objects'][name]['bands'].items():
            print(f'== {name} {bname}: window, delta: q measured | A 0 | B | B\' | sd_A, sd_B')
            for wi, row in enumerate(info['cells']):
                for i in range(4):
                    print(f'   W{wi+1} {pred["deltas"][i]:.4f}: {res["q"][name][bname][wi][i]:+.5f} | {row["mu_B"][i]:+.5f} | '
                          f'{row["mu_Bp"][i]:+.5f} | {math.sqrt(row["cov_A"][i][i]):.5f} {math.sqrt(row["cov_B"][i][i]):.5f}')
    Mc = corner_matrix()
    for name in OBJ:
        for bname, info in pred['objects'][name]['bands'].items():
            print(f'== {name} {bname}: corner excess e_n (n = 2, 3, 4, 5) per window: measured | B (step) | C0 | B\' | sd_B')
            for wi, row in enumerate(info['cells']):
                e = Mc @ np.array(res['q'][name][bname][wi]); sd = np.sqrt(np.diag(Mc @ np.array(row['cov_B']) @ Mc.T))
                print(f'   W{wi+1}: ' + '  '.join(f'{e[i]:+.5f} | {(Mc @ np.array(row["mu_B"]))[i]:+.5f} | '
                      f'{(Mc @ np.array(row["mu_C0"]))[i]:+.5f} | {(Mc @ np.array(row["mu_Bp"]))[i]:+.5f} | {sd[i]:.5f}' for i in range(4)))
    for name in OBJ:
        print(f'== {name}: residual K_hat - OD_T - K_f (= q + cross) by cut T and window start x0 at delta = 0.1, 0.5, 1.5, 2.5, 4.1')
        for blk in res['residual_T'][name]:
            sel = [r for r, d0 in zip(blk['rows'], R.LEVELS) if d0 in (0.1, 0.5, 1.5, 2.5, 4.1)]
            print(f'   T {blk["T"]:6.0f} x0 {blk["x0"]:.0e}: ' + ' '.join(f'{r["q"] + r["cross"]:+.5f}' for r in sel) +
                  f'   negative in {sum(r["q"] + r["cross"] < 0 for r in blk["rows"])} of 21')
    for name in res['subgrid']:
        print(f'== {name}: sub-grids (step, offset) {SUBGRIDS}: residual at T = 1000, full window')
        for r in res['subgrid'][name]:
            print(f'   {r["delta"]:.4f}: q full {r["q_full"]:+.6f}  sub ' + ' '.join(f'{x:+.6f}' for x in r['q_sub']) +
                  f'  | cross full {r["cross_full"]:+.6f}  sub ' + ' '.join(f'{x:+.6f}' for x in r['cross_sub']))
    json.dump(res, open(os.path.join(OUT, 'r225_blind.json'), 'w'), indent=0)
    R1 = res['rules']['R1_main_curves']
    surv = [h for h in ('A', 'B', 'Bp') if R1['pass'][h]]
    print(f'VERDICT (R1): surviving hypotheses: {surv if surv else "none"}')
    print('RESULT blind: PASS (all statistics computed and written; the rule lines above carry the verdict)')
    return True


# ---------------------------------------------------------------- phase: posthoc (not registered)
def posthoc(scr):
    """(1) R4 again with the aliased tail as white noise on the grid: X_al(u_j) = sqrt(y) xi_{j+k} - xi_j, xi independent
    with variance sigma^2 = (4/(pi Omega)) sum_k ell(k Omega)/k^2, so c = (2/n) sum_m xi_m g(m),
    g(m) = sqrt(y) F_{m-k} 1{m-k in W} - F_m 1{m in W}, Cov(c_a, c_b) = (4 sigma^2/n^2) sum_m g_a(m) g_b(m): the realised
    window mean of the kept signal replaces its diagonal (the kept zeros are not resolved by a decade window).
    (2) the measured scaling function against the sharp one, pooled in bins of s over curves and cuts."""
    pred = json.load(open(os.path.join(OUT, 'r225_predictions.json')))
    res = json.load(open(os.path.join(OUT, 'r225_blind.json')))
    wins = windows('main'); out = dict(alias=[], Dbins=[])
    x4 = 0.0; x4d = 0.0
    for name in OBJ:
        s_ = signals(scr, name); Z = s_['el'] + sum(s_[f'S{i}'] for i in range(len(cuts(name))))
        Om = 2 * PI / H; kk = np.arange(1, 4001)
        sig2 = 4 / (PI * Om) * float(np.sum(ell(name, kk * Om) / kk ** 2))
        for wi, (j0, j1) in enumerate(wins):
            n = j1 - j0; gs = []
            for i in AL:
                k = R.kshift(DELTAS[i]); ry = math.exp(k * H / 2)
                F = shifted(Z, k, j0, j1)
                g = np.zeros(J + 1); g[j0 + k:j1 + k] += ry * F; g[j0:j1] -= F
                gs.append(g)
            C = 4 * sig2 / n ** 2 * np.array([[float(a @ b) for b in gs] for a in gs])
            v = np.array([res['cross'][name][wi][i] for i in AL])
            c2v = float(v @ np.linalg.solve(C, v)); c2d = float(v @ np.linalg.solve(np.array(pred['objects'][name]['alias'][wi]), v))
            x4 += c2v; x4d += c2d
            out['alias'].append(dict(object=name, window=wi, cross=v.tolist(), sd_white=np.sqrt(np.diag(C)).tolist(),
                                     sd_registered=np.sqrt(np.diag(np.array(pred['objects'][name]['alias'][wi]))).tolist(),
                                     chi2_white=c2v, chi2_registered=c2d))
            print(f'   {name} W{wi+1}: cross {v[0]:+.2e} {v[1]:+.2e}; sd white-noise form {math.sqrt(C[0,0]):.2e} {math.sqrt(C[1,1]):.2e}; '
                  f'registered {out["alias"][-1]["sd_registered"][0]:.2e} {out["alias"][-1]["sd_registered"][1]:.2e}; chi2 {c2v:.1f} (registered {c2d:.1f})')
    from scipy.stats import chi2 as c2
    out['R4_white'] = dict(chi2=x4, dof=24, threshold=float(c2.ppf(0.99, 24)), registered_chi2=x4d)
    print(f'R4 post hoc (white-noise aliasing with the realised kept signal): chi2 = {x4:.1f} on 24 (0.99 quantile {c2.ppf(0.99, 24):.2f}); '
          f'registered form {x4d:.1f}')
    rows = [r for name in res['Dtable'] for r in res['Dtable'][name]]
    print('== D(s) pooled over curves and cuts: bin of s, cells, weighted mean of measured - sharp, se, mean measured, mean sharp')
    for lo, hi in ((1.0, 2.1), (0.5, 1.0), (0.0, 0.5), (-0.5, 0.0), (-1.0, -0.5), (-1.5, -1.0), (-2.2, -1.5), (-3.4, -2.2)):
        rr = [r for r in rows if lo <= r['s'] < hi]
        w = np.array([1 / r['sd'] ** 2 for r in rr]); dv = np.array([r['D'] - r['D_sharp'] for r in rr])
        m = float(np.sum(w * dv) / np.sum(w)); se = float(1 / math.sqrt(np.sum(w)))
        mm = float(np.sum(w * np.array([r['D'] for r in rr])) / np.sum(w)); ms = float(np.sum(w * np.array([r['D_sharp'] for r in rr])) / np.sum(w))
        out['Dbins'].append(dict(lo=lo, hi=hi, n=len(rr), diff=m, se=se, D=mm, D_sharp=ms))
        print(f'   [{lo:+.1f}, {hi:+.1f}): {len(rr):2d}  {m:+.3f} +- {se:.3f}   {mm:+.3f}  {ms:+.3f}')
    json.dump(out, open(os.path.join(OUT, 'r225_posthoc.json'), 'w'), indent=0)
    print('RESULT posthoc: PASS (no rule; report only)')
    return True


if __name__ == '__main__':
    modes = {'zeros': zeros, 'theory': theory, 'blind': blind, 'posthoc': posthoc}
    if len(sys.argv) != 3 or sys.argv[1] not in modes:
        print('usage: r225.py <zeros|theory|blind|posthoc> <scratch dir>'); sys.exit(2)
    if not os.path.isdir(sys.argv[2]):
        print('scratch dir does not exist:', sys.argv[2]); sys.exit(2)
    if not os.path.exists(os.path.join(sys.argv[2], 'r220_grid.npz')):
        print('missing r220_grid.npz in the scratch dir (run `r220.py sieve <scratch dir>` first)'); sys.exit(2)
    sys.exit(0 if modes[sys.argv[1]](sys.argv[2]) else 1)
