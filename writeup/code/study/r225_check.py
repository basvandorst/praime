#!/usr/bin/env python3
"""Round 225, independent check. Imports nothing from r225.py or r220.py; own formulas throughout.
  pre  (before the registration; no blind statistic):
    A. a_p by point counting for the primes in (1e4, 10500] and for 101; own sum of Lam_f(n)^2/n over
       (x_a, x_b] against the cumulative array of r225.py
    B. the zero list to 1500: Hadamard sum c_1 = zeros + density tail; closed form K_f against zeros + tail mass
    C. own tail deficit by numerical quadrature of the form-factor integral; own B, B' and masses for every tail
       cell and for the band cells of window 1 against r225_predictions.json
    D. the covariance model: Monte Carlo with random phases on band b1 (11a, window 1) against the pair formula;
       the continuum formula applied to band b2 against the pair formula
  post (after `r225.py blind`):
    E. every signal recomputed (zero sums in real arithmetic, own elementary terms), every q of r225_blind.json
       recomputed, chi-squares, slope and rule outcomes recomputed from the prediction file
Usage: r225_check.py <pre|post> <scratch dir>
Ends in PASS/FAIL lines; exit code 1 on any failure.
"""
import sys, os, json, math, functools
import numpy as np
print = functools.partial(print, flush=True)
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'study')
ZETA = os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt')
EG = 0.5772156649015329
PI = math.pi
CUR = {'11a': dict(a2=-1, a4=-10, a6=-20, N=11, rank=0, bad=11, z1=6.36261389, c1=0.25465112),
       '37a': dict(a2=0, a4=-1, a6=0, N=37, rank=1, bad=37, z1=5.00317001, c1=4.37789915)}
TOP = {'11a': 1500.0, '37a': 1000.0}            # height of the zero lists
h = math.log(2) / 13860; u0 = math.log(1e4)
fails = []


def check(name, cond, info=''):
    print(f'[{"PASS" if cond else "FAIL"}] {name} {info}')
    if not cond:
        fails.append(name)


def count_ap(c, p):
    x = np.arange(p, dtype=np.int64)
    f = (4 * (x * x % p * x % p) + 4 * c['a2'] * (x * x % p) + 4 * c['a4'] * x + 4 * c['a6'] + 1) % p
    nsq = np.zeros(p, dtype=np.int64)
    np.add.at(nsq, x * x % p, 1)
    return int(p - np.sum(nsq[f]))


def small_ap(c, p):
    if p == 2:
        cnt = 1 + sum((y * y + y - (x ** 3 + c['a2'] * x * x + c['a4'] * x + c['a6'])) % 2 == 0 for x in range(2) for y in range(2))
        return 3 - cnt
    return count_ap(c, p)


def lam_f(c, p, k):
    """Lam_f(p^k), analytic normalisation"""
    t = small_ap(c, p) / math.sqrt(p)
    if p == c['bad']:
        return t ** k * math.log(p)
    s0, s1 = 2.0, t
    for _ in range(k - 1):
        s0, s1 = s1, t * s1 - s0
    return s1 * math.log(p)


def K_curve(name, d):
    c = CUR[name]; y = 1 + d; r = math.sqrt(y)
    AN = math.log(c['N'] / (4 * PI * PI)) + 4 - 2 * EG - 4 * math.log(2)
    s = 0.0
    for p in (2, 3, 5, 7):
        k = 1
        while p ** k <= y + 1e-12:
            s += lam_f(c, p, k) * (y / p ** k - 1); k += 1
    return d * AN + 4 * (1 - r) + 2 * d * math.log((r + 1) / (r - 1)) - 2 * s


def K_zeta(d):
    y = 1 + d
    s = sum(math.log(p) * (y / n - 1) for n, p in ((2, 2), (3, 3), (4, 2), (5, 5), (7, 7)) if n <= y + 1e-12)
    return d * (math.log(1 / d) - EG - math.log(2 * PI) + 2 * math.log(y) + (2 + d) / d * math.log(1 + d / 2)) - 2 * s


def Kx(name, d):
    return K_zeta(d) if name == 'zeta' else K_curve(name, d)


def w2(g, d):
    y = 1 + d
    return (y + 1 - 2 * math.sqrt(y) * np.cos(g * math.log(y))) / (0.25 + g * g)


def zeros_of(scr, name):
    if name == 'zeta':
        z = np.loadtxt(ZETA); return z[z < 1000.0]
    z = np.load(os.path.join(scr, f'zeros_{name}.npy')); return z[(z > 0) & (z <= TOP[name])]


def ell(name, g):
    return 0.5 * np.log(g / (2 * PI)) if name == 'zeta' else np.log(math.sqrt(CUR[name]['N']) * g / (2 * PI))


def c1_of(scr, name):
    if name == 'zeta':
        return 2 + EG - math.log(4 * PI)
    lam1 = json.load(open(os.path.join(scr, 'r225_const.json')))[name]['lam1']
    return 2 * lam1 + math.log(CUR[name]['N'] / (4 * PI * PI)) + 4 - 2 * EG - 4 * math.log(2)


def deficit_quad(name, T, u):
    """int_T^inf 2/(1/4+g^2) (ell/pi) (1 - u/(2 ell))_+ dg by quadrature in s = T/g"""
    from scipy.integrate import quad
    def f(s):
        g = T / s; l = float(ell(name, g))
        return 2 / (0.25 + g * g) * (l / PI) * max(0.0, 1 - u / (2 * l)) * g / s
    return quad(f, 0, 1, limit=400, points=[min(1.0, max(1e-9, T / gs(name, u)))])[0]


def gs(name, u):
    return 2 * PI * math.exp(u) if name == 'zeta' else 2 * PI / math.sqrt(CUR[name]['N']) * math.exp(u / 2)


def pre(scr):
    pred = json.load(open(os.path.join(OUT, 'r225_predictions.json')))
    lam2 = np.load(os.path.join(scr, 'r225_lam2.npz'))
    # A
    ja, jb = 0, int(math.floor((math.log(10500) - u0) / h))
    xa, xb = math.exp(u0 + ja * h), math.exp(u0 + jb * h)
    sv = np.ones(10501, dtype=bool); sv[:2] = False
    for i in range(2, 103):
        if sv[i]:
            sv[i * i::i] = False
    pl = np.nonzero(sv)[0]
    for name, c in CUR.items():
        tot = 0.0
        for p in pl:
            p = int(p); k = 1
            while p ** k <= xb:
                if p ** k > xa * (1 + 1e-12):
                    tot += lam_f(c, p, k) ** 2 / p ** k
                k += 1
        ref = float(lam2[name][jb] - lam2[name][ja])
        check(f'A {name}: sum of Lam_f^2/n over ({xa:.1f}, {xb:.1f}] by point counting', abs(tot - ref) < 1e-9, f'{tot:.10f} vs {ref:.10f}')
    tot = sum(math.log(int(p)) ** 2 / int(p) ** k for p in pl for k in range(1, 14) if xa * (1 + 1e-12) < int(p) ** k <= xb)
    ref = float(lam2['zeta'][jb] - lam2['zeta'][ja])
    check('A zeta: sum of Lam^2/n on the same interval', abs(tot - ref) < 1e-9, f'{tot:.10f} vs {ref:.10f}')
    # B
    for name, c in CUR.items():
        g = zeros_of(scr, name); c1 = c1_of(scr, name)
        check(f'B {name}: first zero and c_1', abs(g[0] - c['z1']) < 2e-8 and abs(c1 - c['c1']) < 1e-8, f'{g[0]:.8f} {c1:.8f}')
        for T in (1000.0, TOP[name]):
            gk = g[g <= T]
            tail = 2 * (math.log(math.sqrt(c['N']) * T / (2 * PI)) + 1) / (PI * T)
            hz = 4 * c['rank'] + 2 * float(np.sum(1 / (0.25 + gk * gk))) + tail
            check(f'B {name}: Hadamard sum to {T:g} + density tail against c_1', abs(hz - c1) < 3e-6, f'{hz - c1:+.2e}')
        # pieces of the list against each other: the mass of (1000,1500] against the density integral
        lo = TOP[name] - 500
        gb = g[g > lo]
        m = 2 * float(np.sum(1 / (0.25 + gb * gb)))
        mi = sum(2 * (math.log(math.sqrt(c['N']) * T / (2 * PI)) + 1) / (PI * T) * s for T, s in ((lo, 1), (TOP[name], -1)))
        check(f'B {name}: mass of the {len(gb)} zeros in ({lo:g}, {TOP[name]:g}] against the density integral', abs(m - mi) < 3 / lo ** 2, f'{m - mi:+.2e} (tolerance 3/lo^2: one zero moved by a spacing)')
    # C
    wins = pred['windows']; winsc = pred['windows_corner']; dl = pred['deltas']; worst = 0.0; worstp = 0.0; worstm = 0.0
    for name in ('11a', '37a', 'zeta'):
        g = zeros_of(scr, name); c1 = c1_of(scr, name); info = pred['objects'][name]['bands']['tail']
        T = info['Ta']; gk = g[g <= T]
        rank = 0 if name == 'zeta' else CUR[name]['rank']
        VE = c1 - 4 * rank - 2 * float(np.sum(1 / (0.25 + gk * gk)))
        for i, d in enumerate(dl):
            y = 1 + d; ly = math.log(y)
            V = Kx(name, d) - 2 * float(np.sum(w2(gk, d))) - 4 * rank * (math.sqrt(y) - 1) ** 2
            worstm = max(worstm, abs(V - info['mass'][i]))
            clag = ((y + 1) * VE - V) / (2 * math.sqrt(y))
            for wi in (0, 1, 2, 3):
                if i >= 4 and wi not in (0, 3):
                    continue
                w = (wins if i < 4 else winsc)[wi]; us = u0 + h * (w['j0'] + (np.arange(24) + 0.5) / 24 * (w['j1'] - w['j0']))
                dd = np.mean([y * deficit_quad(name, T, u + ly) + deficit_quad(name, T, u) for u in us])
                fr = np.mean([min(1.0, T / gs(name, u + ly / 2)) for u in us])
                mine = -dd + 2 * math.sqrt(y) * clag * fr
                worst = max(worst, abs(mine - info['cells'][wi]['mu_B'][i]))
        check(f'C {name}: tail masses V_delta(T) own closed form', worstm < 1e-12, f'{worstm:.1e}')
        check(f'C {name}: B for the tail cells by quadrature (24-point window mean)', worst < 4e-6, f'{worst:.1e}')
    for name in ('11a', '37a'):
        g = zeros_of(scr, name)
        for bname, Ta, Tb in (('b1', 500.0, 1000.0), ('b2', 1000.0, 1500.0)):
            if bname not in pred['objects'][name]['bands']:
                continue
            gb = g[(g > Ta) & (g <= Tb)]; info = pred['objects'][name]['bands'][bname]; w = wins[0]
            us = u0 + h * np.arange(w['j0'], w['j1'], 25); worst = 0.0
            for i in (0, 3, 5, 14):
                d = dl[i]; y = 1 + d; ly = math.log(y); acc = 0.0
                for gam in gb:
                    th = 2 * math.log(math.sqrt(CUR[name]['N']) * gam / (2 * PI)); m = 2 / (0.25 + gam * gam)
                    acc += -m * np.mean(y * np.clip(1 - (us + ly) / th, 0, None) + np.clip(1 - us / th, 0, None))
                    acc += 2 * math.sqrt(y) * m * math.cos(gam * ly) * np.mean(us + ly / 2 < th)
                worst = max(worst, abs(acc - info['cells'][0]['mu_B'][i]))
                worstm = abs(2 * float(np.sum(w2(gb, d))) - info['mass'][i])
            check(f'C {name} {bname}: B per zero, window 1; band mass', worst < 1e-10 and worstm < 1e-12, f'{worst:.1e} {worstm:.1e}')
    # B' for window 1, tail and band: own windowed sum from the cumulative array (array itself checked in A)
    for name in ('11a', '37a', 'zeta'):
        for bname, info in pred['objects'][name]['bands'].items():
            Ta = info['Ta']; Tb = info['Tb']
            fac = (2 / PI) * ((PI / 2 if Tb is None else math.atan(2 * Tb)) - math.atan(2 * Ta))
            w = wins[0]; C = lam2[name]
            for i in (0, 3):
                k = pred['kshift'][i]; y = 1 + dl[i]
                s2 = y * (C[w['j1'] - 1 + k] - C[w['j0'] + k]) + C[w['j1'] - 1] - C[w['j0']]
                worstp = max(worstp, abs(fac * s2 / w['Lw'] - info['mass'][i] - info['cells'][0]['mu_Bp'][i]))
    check("C B' window 1 (all objects and bands)", worstp < 1e-12, f'{worstp:.1e}')
    # D
    rng = np.random.default_rng(7)
    g = zeros_of(scr, '11a'); gb = g[(g > 500) & (g <= 1000)]; w = wins[0]
    us = u0 + h * np.arange(w['j0'], w['j1'], 8)
    sel = [1, 3]; ks = [pred['kshift'][i] for i in sel]
    E0 = np.exp(1j * np.outer(us, gb))
    amps = [(math.exp(k * h / 2) * np.exp(1j * gb * k * h) - 1) / (0.5 + 1j * gb) for k in ks]
    draws = []
    for _ in range(400):
        ph = np.exp(2j * PI * rng.random(len(gb)))
        draws.append([float(np.mean((2 * np.real(E0 @ (a * ph))) ** 2)) for a in amps])
    cv = np.cov(np.array(draws).T); ref = np.array(pred['objects']['11a']['bands']['b1']['cells'][0]['cov_A'])[np.ix_(sel, sel)]
    for a in range(2):
        for b in range(a, 2):
            check(f'D Monte Carlo covariance ({a},{b}) of band b1, 11a, window 1 against the pair formula',
                  abs(cv[a, b] / ref[a, b] - 1) < 0.25, f'{cv[a, b]:.3e} vs {ref[a, b]:.3e}')
    m = np.mean(np.array(draws), axis=0)
    for a, i in enumerate(sel):
        mass = pred['objects']['11a']['bands']['b1']['mass'][i]
        check(f'D Monte Carlo mean of mean X^2 against the band mass (delta index {i})',
              abs(m[a] - mass) < 4 * math.sqrt(ref[a, a] / 400), f'{m[a]:.6f} vs {mass:.6f}')
    # the continuum form used for the tail (triangle of the window, minus one neighbour), applied to a band of known zeros
    for name, Ta, Tb in (('11a', 1000.0, 1500.0), ('11a', 500.0, 1000.0), ('37a', 500.0, 1000.0)):
        g = zeros_of(scr, name); bn = 'b2' if Ta == 1000.0 else 'b1'
        for wi in (0, 3):
            Lw = wins[wi]['Lw']
            sv = (np.arange(4000) + 0.5) / 4000 * (1 / Ta - 1 / Tb) + 1 / Tb; gg = 1 / sv
            l = ell(name, gg); base = 4 * (l / PI) * gg ** -2 * (1 / Ta - 1 / Tb) / 4000
            J1 = float(np.sum(base * 2 * l / Lw)); J0 = float(np.sum(base))
            ref = np.array(pred['objects'][name]['bands'][bn]['cells'][wi]['cov_A'])
            tri = lambda cc: max(0.0, 1 - abs(cc) / Lw)
            for i in (0, 3):
                y = 1 + dl[i]; mine = J1 * ((y + 1) ** 2 + 2 * y * tri(math.log(y))) - J0 * ((y + 1) ** 2 + 2 * y)
                check(f'D continuum variance against the pair formula, {name} {bn} window {wi+1}, delta index {i}',
                      abs(mine / ref[i, i] - 1) < 0.15, f'{mine:.3e} vs {ref[i, i]:.3e}')
            ya, yb = 1 + dl[0], 1 + dl[3]; la, lb = math.log(ya), math.log(yb)
            mine = J1 * (ya * yb * tri(la - lb) + ya * tri(la) + yb * tri(lb) + 1) - J0 * (ya + 1) * (yb + 1)
            check(f'D continuum covariance (0,3), {name} {bn} window {wi+1}', abs(mine - ref[0, 3]) < 0.15 * math.sqrt(ref[0, 0] * ref[3, 3]),
                  f'{mine:.3e} vs {ref[0, 3]:.3e}')
    # and the tail covariance stored in the prediction file against this form coded here
    for name in ('11a', '37a', 'zeta'):
        info = pred['objects'][name]['bands']['tail']; T = info['Ta']; worst = 0.0
        for wi in range(4):
            Lw = wins[wi]['Lw']; sv = (np.arange(20000) + 0.5) / 20000; gg = T / sv; l = ell(name, gg)
            base = 4 * (l / PI) * sv ** 2 / T ** 3 / 20000
            J1 = float(np.sum(base * 2 * l / Lw)); J0 = float(np.sum(base))
            tri = lambda cc: max(0.0, 1 - abs(cc) / Lw)
            ref = np.array(info['cells'][wi]['cov_A'])
            for a in range(4):
                for b in range(4):
                    ya, yb = 1 + dl[a], 1 + dl[b]; la, lb = math.log(ya), math.log(yb)
                    if a == b:
                        mine = J1 * ((ya + 1) ** 2 + 2 * ya * tri(la)) - J0 * ((ya + 1) ** 2 + 2 * ya)
                    else:
                        mine = J1 * (ya * yb * tri(la - lb) + ya * tri(la) + yb * tri(lb) + 1) - J0 * (ya + 1) * (yb + 1)
                    worst = max(worst, abs(mine / ref[a, b] - 1))
        check(f'D {name}: tail covariance (hypothesis A, main deltas, four windows) recomputed', worst < 1e-6, f'{worst:.1e}')


def post(scr):
    pred = json.load(open(os.path.join(OUT, 'r225_predictions.json')))
    res = json.load(open(os.path.join(OUT, 'r225_blind.json')))
    J = pred['grid']['J']; u = u0 + h * np.arange(J + 1)
    wins = pred['windows']; winsc = pred['windows_corner']; ks = pred['kshift']; dl = pred['deltas']
    grid = np.load(os.path.join(scr, 'r220_grid.npz'))

    def zs(g):
        out = np.zeros(J + 1); a = 0.5 / (0.25 + g * g); b = g / (0.25 + g * g)
        for i in range(0, J + 1, 1500):
            ph = np.outer(u[i:i + 1500], g)
            out[i:i + 1500] = -2 * (np.cos(ph) @ a + np.sin(ph) @ b)
        return out
    myq = {}
    for name in ('11a', '37a', 'zeta'):
        g = zeros_of(scr, name); c1 = c1_of(scr, name)
        if name == 'zeta':
            x = np.exp(u); E = (grid['psi_zeta'] - x) / np.sqrt(x)
            el = -(math.log(2 * PI) + 0.5 * np.log(1 - 1 / x ** 2)) / np.sqrt(x)
            sig = {}; kept = zs(g); T = 1000.0
        else:
            lam1 = json.load(open(os.path.join(scr, 'r225_const.json')))[name]['lam1']
            LL0 = lam1 + 2 - c1                                   # L'/L(0)
            E = grid['psi_' + name] * np.exp(-u / 2)
            el = -2 * CUR[name]['rank'] - LL0 * np.exp(-u / 2) + sum(np.exp(-(k + 1) * u) / (k + 0.5) for k in range(3))
            sig = {'b1': zs(g[(g > 500) & (g <= 1000)])}
            if name == '11a':
                sig['b2'] = zs(g[(g > 1000) & (g <= 1500)])
            kept = zs(g[g <= 500]) + sum(sig.values()); T = TOP[name]
        sig['tail'] = E - el - kept
        gk = g[g <= T]
        for bname in pred['objects'][name]['bands']:
            A = sig[bname]; worst = 0.0
            for wi in range(4):
                for i, (k, d) in enumerate(zip(ks, dl)):
                    w = (wins if i < 4 else winsc)[wi]
                    X = math.exp(k * h / 2) * A[w['j0'] + k:w['j1'] + k] - A[w['j0']:w['j1']]
                    if bname == 'tail':
                        rk = 0 if name == 'zeta' else CUR[name]['rank']
                        mass = Kx(name, d) - 2 * float(np.sum(w2(gk, d))) - 4 * rk * (math.sqrt(1 + d) - 1) ** 2
                    else:
                        lo, hi = (500, 1000) if bname == 'b1' else (1000, 1500)
                        mass = 2 * float(np.sum(w2(g[(g > lo) & (g <= hi)], d)))
                    q = float(np.dot(X, X)) / len(X) - mass
                    myq[(name, bname, wi, i)] = q
                    worst = max(worst, abs(q - res['q'][name][bname][wi][i]))
            check(f'E {name} {bname}: 64 values q recomputed', worst < 1e-9, f'largest difference {worst:.1e}')
    # rules from the prediction file with own algebra
    from scipy.stats import chi2 as c2
    nd = len(dl)
    Mm = np.zeros((4, nd)); Mm[np.arange(4), np.arange(4)] = 1
    Mc = np.zeros((4, nd))
    for i in range(4):
        Mc[i, 4 + 3 * i:7 + 3 * i] = (-0.5, 1.0, -0.5)
    sets = {'R1_main_curves': (('11a', '37a'), Mm, ('A', 'B', 'Bp')), 'R2_corner_curves': (('11a', '37a'), Mc, ('C0', 'B', 'Bp')),
            'R3_zeta_main': (('zeta',), Mm, ('A', 'B', 'Bp')), 'R3_zeta_corner': (('zeta',), Mc, ('A', 'B', 'Bp'))}
    for key, (names, M, hyps) in sets.items():
        tot = {hh: 0.0 for hh in hyps}; num = den = 0.0; dof = 0
        for name in names:
            for bname, info in pred['objects'][name]['bands'].items():
                for wi, row in enumerate(info['cells']):
                    q = M @ np.array([myq[(name, bname, wi, i)] for i in range(nd)]); dof += 4
                    for hh in hyps:
                        mu = {'A': np.zeros(nd), 'B': row['mu_B'], 'Bp': row['mu_Bp'],
                              'C0': row['mu_C0']}[hh]
                        cov = M @ np.array(row['cov_' + ('B' if hh == 'C0' else hh)]) @ M.T
                        r = q - M @ np.array(mu)
                        tot[hh] += float(r @ np.linalg.lstsq(cov, r, rcond=None)[0])
                        if hh == 'B':
                            mb = M @ np.array(mu); sol = np.linalg.lstsq(cov, mb, rcond=None)[0]
                            num += float(sol @ q); den += float(sol @ mb)
        thr = float(c2.isf(0.01, dof)); rr = res['rules'][key]
        good = dof == rr['dof'] and abs(thr - rr['threshold']) < 1e-6
        for hh in hyps:
            good &= abs(tot[hh] - rr['chi2'][hh]) < 1e-5 * max(1.0, tot[hh]) and (tot[hh] <= thr) == rr['pass'][hh]
        if 'slope_B' in rr:
            good &= abs(num / den - rr['slope_B']) < 1e-6 and abs(1 / math.sqrt(den) - rr['slope_sd']) < 1e-6
        check(f'E rule {key}: chi-squares, threshold, outcomes' + (', slope' if 'slope_B' in rr else ''), good,
              ', '.join(f'{hh} {tot[hh]:.2f}' for hh in hyps) + f' (threshold {thr:.2f}, dof {dof})')
    import hashlib
    hs = hashlib.sha256(open(os.path.join(OUT, 'r225_predictions.json'), 'rb').read()).hexdigest()
    check('E prediction file unchanged since the blind run', hs == res['pred_sha256'], hs)


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] not in ('pre', 'post'):
        print('usage: r225_check.py <pre|post> <scratch dir>'); sys.exit(2)
    if not os.path.isdir(sys.argv[2]):
        print('scratch dir does not exist:', sys.argv[2]); sys.exit(2)
    {'pre': pre, 'post': post}[sys.argv[1]](sys.argv[2])
    print(f'RESULT check {sys.argv[1]}: ' + ('PASS' if not fails else f'FAIL ({len(fails)}: {fails})'))
    sys.exit(1 if fails else 0)
