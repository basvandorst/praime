#!/usr/bin/env python3
"""Round 220: the interval-variance law with corners for a degree-2 L-function (curves 11a, 37a).

L(s, f) = sum a_n n^-s in the ANALYTIC normalisation (a_p / sqrt p, critical line Re s = 1/2),
-L'/L(s) = sum Lam_f(n) n^-s, psi_f(x) = sum_{n <= x} Lam_f(n), M(x) = psi_f((1+delta) x) - psi_f(x).
Closed form (no hypothesis; sum over all nontrivial zeros with multiplicity, central zero included):
  sum_rho (y^rho - 1)(y^(1-rho) - 1)/(rho (1-rho)) = delta D_f(delta),  y = 1 + delta,
  D_f = A_N + 4 (1 - sqrt y)/delta + 2 ln((sqrt y + 1)/(sqrt y - 1)) - (2/delta) sum_{n <= y} Lam_f(n)(y/n - 1),
  A_N = ln(N/(4 pi^2)) + 4 - 2 gamma - 4 ln 2.
Phases (in this order; the pre-registration is committed between `theory` and `sieve`):
  theory : constants, zeros (PARI lfunzeros), closed form against the zero sum, predictions, random-phase SE
  sieve  : a_p by PARI ellap for p <= 1e8, psi_f and psi on the grid (prints code checks only)
  primes : estimates on the primes and the registered rules
  posthoc: a heuristic for the offset of the zero-corrected statistic (not registered; reads the JSON files)
Usage: r220.py <theory|sieve|primes|posthoc> <scratch dir>
Conventions: rho = 1/2 + i gamma; zero sums over both signs of gamma and with multiplicity.
"""
import sys, json, math, os, time, functools
import numpy as np
print = functools.partial(print, flush=True)

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'study')
ZETA_ZEROS = os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt')
EG = 0.5772156649015329
PI = math.pi
CURVES = {'11a': dict(coef='[0,-1,1,-10,-20]', N=11, rank=0, eps=1, z1=6.36261389,
                      ap=[-2, -1, 1, -2, 1, 4], bad=11, abad=1),
          '37a': dict(coef='[0,0,1,-1,0]', N=37, rank=1, eps=-1, z1=5.00317001,
                      ap=[-2, -3, -2, -1, -5, -2], bad=37, abad=-1)}
TZ = 1000.0                       # height of the zeros used
XLO, XHI = 1e4, 1e8
H = math.log(2) / 13860           # grid step in ln x
U0 = math.log(XLO)
J = int(math.floor(math.log(XHI / XLO) / H + 1e-9))        # grid indices 0..J, x_J <= 1e8
LEVELS = [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.0, 1.1, 1.5, 1.9, 2.0, 2.1, 2.5, 2.9, 3.0, 3.1, 3.5, 3.9, 4.0, 4.1]
CORNERS = [1.0, 2.0, 3.0, 4.0]
STEP = 0.5                        # second-difference step (the next corner is at distance 1 > STEP)
STEPS_TRIED = [0.1, 0.25, 0.5]
STEPZ = 0.1                       # step of the zero-corrected second difference
TOLZ = 0.002                      # zero-corrected statistics: absolute tolerance TOLZ * (2 + delta) on K = delta D    # zero-side power study before registration (theory phase)
CROSS = [0.1, 0.5, 1.0, 2.0]
NSE = 3.5                         # tolerance in random-phase SE units


def kshift(d):
    return int(round(math.log(1 + d) / H))


def dk(d):
    return math.exp(kshift(d) * H) - 1


# ---------------------------------------------------------------- arithmetic side of the closed form
def lam_f_small(name, nmax=12):
    """Lam_f(n) for n <= nmax, analytic normalisation, from the hard-coded a_p (p <= 13)."""
    c = CURVES[name]
    ps = [2, 3, 5, 7, 11, 13]
    out = {}
    for p, a in zip(ps, c['ap']):
        t = a / math.sqrt(p)
        s0, s1 = 2.0, t
        q, k = p, 1
        while q <= nmax:
            if p == c['bad']:
                val = t ** k
            else:
                val = s1 if k == 1 else None
                if k > 1:
                    s0, s1 = s1, t * s1 - s0
                    val = s1
            out[q] = val * math.log(p)
            q *= p; k += 1
    return out


def A_N(N):
    return math.log(N / (4 * PI * PI)) + 4 - 2 * EG - 4 * math.log(2)


def K_closed(name, d, drop=None):
    """delta D_f(delta); drop = n removes the term of n (the cornerless alternative)."""
    y = 1 + d
    lam = lam_f_small(name)
    s = sum(v * (y / n - 1) for n, v in lam.items() if n <= y + 1e-12 and n != drop)
    r = math.sqrt(y)
    return d * A_N(CURVES[name]['N']) + 4 * (1 - r) + 2 * d * math.log((r + 1) / (r - 1)) - 2 * s


def D_closed(name, d):
    return K_closed(name, d) / d


def D_zeta(d):
    y = 1 + d
    s = 0.0
    for n, p in ((2, 2), (3, 3), (4, 2), (5, 5), (7, 7), (8, 2), (9, 3), (11, 11)):
        if n <= y + 1e-12:
            s += math.log(p) * (y / n - 1)
    return (math.log(1 / d) - EG - math.log(2 * PI) + 2 * math.log(y)
            + (2 + d) / d * math.log(1 + d / 2) - 2 / d * s)


# ---------------------------------------------------------------- zero side
def wz(g, d):
    """w = ((1+d)^rho - 1)/rho for rho = 1/2 + i g (array)."""
    rho = 0.5 + 1j * g
    return (np.exp(rho * math.log(1 + d)) - 1) / rho


def _I(v, T):
    """int_T^inf cos(g v)/g^2 dg = cos(T v)/T - |v| (pi/2 - Si(T |v|))."""
    from scipy.special import sici
    v = abs(v)
    if v == 0:
        return 1 / T
    return math.cos(T * v) / T - v * (PI / 2 - sici(T * v)[0])


def tail_H(name, T, d):
    """sum over |gamma| > T of H_delta(rho) = 2 sum_{g > T} (y + 1 - 2 sqrt y cos(g u))/(1/4 + g^2), u = ln y,
    from the density of zeros (heuristic): smooth part (1/pi) ln(sqrt N g/(2 pi)) per unit g > 0 (the ln frozen
    at T in the oscillating integral), plus the prime-power part -(1/pi) sum_n Lam_f(n)/sqrt n cos(g ln n), n <= 13.
    The term with ln n = u is resonant: at y = n it equals 2 Lam_f(n)/(pi T), which is why the truncated zero
    sum converges like 1/T at a corner and like 1/T^2 elsewhere."""
    N = CURVES[name]['N']
    y = 1 + d; u = math.log(y)
    lg = math.log(math.sqrt(N) * T / (2 * PI))
    out = 2 * (y + 1) * (lg + 1) / (PI * T) - 4 * math.sqrt(y) * lg / PI * _I(u, T)
    for n, la in lam_f_small(name, 13).items():
        c = -la / (PI * math.sqrt(n)); v = math.log(n)
        out += 2 * (y + 1) * c * _I(v, T) - 4 * math.sqrt(y) * c * 0.5 * (_I(u - v, T) + _I(u + v, T))
    return out


def tail_c1(N, T):
    return 2 * (math.log(math.sqrt(N) * T / (2 * PI)) + 1) / (PI * T)


def sinc2(th, L):
    x = th * L / 2
    out = np.ones_like(x)
    nz = np.abs(x) > 1e-12
    out[nz] = (np.sin(x[nz]) / x[nz]) ** 2
    return out


def rp_var(gpos, combos, L, cen=None):
    """Variance, under independent uniform phases of the zeros gamma > 0, of
    sum_i c_i * mean over a flat ln-window of length L of Q_i(t)^2,
    Q_i = a_i + 2 Re sum_j w_j(delta_i) e^{i(gamma_j t + theta_j)}; combos = [(c_i, delta_i)],
    cen = central-zero amplitudes a_i (or None)."""
    W = np.array([wz(gpos, d) for _, d in combos])            # (m, n)
    c = np.array([ci for ci, _ in combos])
    i0, i1 = np.triu_indices(len(gpos), 1)
    i0 = i0.astype(np.int32); i1 = i1.astype(np.int32)
    fd = np.zeros(len(gpos), dtype=complex)      # G_jk = sum_i c_i w_j conj(w_k), F_jk = sum_i c_i w_j w_k
    Gp = np.zeros(len(i0), dtype=complex); Fp = np.zeros(len(i0), dtype=complex)
    for ci, w in zip(c, W):
        Gp += ci * w[i0] * np.conj(w[i1]); Fp += ci * w[i0] * w[i1]; fd += ci * w * w
    v = 8 * float(np.sum(np.abs(Gp) ** 2 * sinc2(gpos[i0] - gpos[i1], L)))
    del Gp
    v += 8 * float(np.sum(np.abs(Fp) ** 2 * sinc2(gpos[i0] + gpos[i1], L)))
    del Fp, i0, i1
    v += 2 * np.sum(np.abs(fd) ** 2 * sinc2(2 * gpos, L))
    if cen is not None:
        A = np.einsum('i,i,ij->j', c, np.array(cen), W)
        v += 8 * np.sum(np.abs(A) ** 2 * sinc2(gpos, L))
    return float(v)


def rp_var_cross(ga, gb, d, L, cena=0.0, cenb=0.0):
    """Variance of the window mean of Q_a Q_b for two independent phase sets (expectation cena*cenb)."""
    wa, wb = np.abs(wz(ga, d)) ** 2, np.abs(wz(gb, d)) ** 2
    dm = ga[:, None] - gb[None, :]
    dp = ga[:, None] + gb[None, :]
    v = 2 * np.sum(wa[:, None] * wb[None, :] * (sinc2(dm, L) + sinc2(dp, L)))
    v += cena ** 2 * 2 * np.sum(wb * sinc2(gb, L)) + cenb ** 2 * 2 * np.sum(wa * sinc2(ga, L))
    return float(v)


def window_len(dmax):
    """ln-length of the window of base points x_j with (1+dmax) x_j <= x_J; number of points."""
    n = J - kshift(dmax) + 1
    return (n - 1) * H, n


def get_pari():
    import cypari2
    pari = cypari2.Pari()
    pari.allocatemem(200 * 10 ** 6)
    return pari


def load_zeros(scr, name):
    return np.load(os.path.join(scr, f'zeros_{name}.npy'))


def central(name, d):
    return -2 * CURVES[name]['rank'] * (math.sqrt(1 + d) - 1)


# ---------------------------------------------------------------- phase: theory
def theory(scr):
    pari = get_pari()
    res = {'grid': dict(h=H, J=J, xlo=XLO, xhi=XHI), 'TZ': TZ, 'curves': {}}
    ok = True
    zz = np.loadtxt(ZETA_ZEROS); zz = zz[zz < TZ]
    for name, c in CURVES.items():
        t0 = time.time()
        pari(f'E=ellinit({c["coef"]})')
        N = int(pari('ellglobalred(E)[1]')); eps = int(pari('ellrootno(E)'))
        aps = [int(v) for v in pari('vector(6,i,ellap(E,prime(i)))')]
        abad = int(pari(f'ellap(E,{c["bad"]})'))
        pari('L=lfuncreate(E)')
        zf = os.path.join(scr, f'zeros_{name}.npy')
        if os.path.exists(zf):                      # cached (116 s and 138 s of PARI for the two curves)
            z = np.load(zf)
        else:
            z = np.array([float(v) for v in pari(f'lfunzeros(L,{TZ})')])
            np.save(zf, z)
        ncen = int(np.sum(z == 0)); gpos = z[z > 0]
        # L'/L at the analytic point s = 1 (PARI's arithmetic s = 3/2)
        lam1 = float(pari('lfun(L,3/2,1)/lfun(L,3/2)'))
        c1 = 2 * lam1 + A_N(N)
        c1_zero = 4 * ncen + 2 * float(np.sum(1 / (0.25 + gpos ** 2))) + tail_c1(N, TZ)
        nexp = TZ / PI * math.log(math.sqrt(N) * TZ / (2 * PI * math.e))
        chk = [('conductor', N == c['N']), ('root number', eps == c['eps']), ('a_p list', aps == c['ap']),
               ('a_bad', abad == c['abad']), ('central zeros = rank', ncen == c['rank']),
               ('first zero', abs(gpos[0] - c['z1']) < 2e-8),
               ('zero count vs density', abs(len(gpos) + ncen / 2 - nexp) < 3),
               ('c_1 closed vs zeros', abs(c1 - c1_zero) < 2e-5)]
        print(f'== {name}: N = {N}, root number {eps}, a_p = {aps}, a_{c["bad"]} = {abad}, zeros to {TZ:g}: '
              f'{len(gpos)} positive + {ncen} central (density {nexp:.2f}), first {gpos[0]:.8f}, {time.time()-t0:.1f}s')
        print(f'   L\'/L(1) = {lam1:.10f}  A_N = {A_N(N):.10f}  c_1 = 2 L\'/L(1) + A_N = {c1:.8f}; '
              f'zeros + tail = {c1_zero:.8f} (tail {tail_c1(N, TZ):.6f})')
        cr = dict(N=N, eps=eps, lam1=lam1, A_N=A_N(N), c1=c1, c1_zero=c1_zero, nzeros=len(gpos), ncentral=ncen,
                  Lam_f={str(n): v for n, v in lam_f_small(name).items()}, zero_side=[], levels=[], corners=[])
        print('   Lam_f(n), n = 2..11: ' + ', '.join(f'{n}: {v:+.5f}' for n, v in sorted(lam_f_small(name).items())))
        # closed form against the zero sum
        for d in (0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 4.1):
            w2 = np.abs(wz(gpos, d)) ** 2
            zs = 2 * float(np.sum(w2)) + ncen * 4 * (math.sqrt(1 + d) - 1) ** 2
            tl = tail_H(name, TZ, d)
            cf = K_closed(name, d)
            bound = 6 * (2 + d) / TZ ** 2 + 1e-7
            good = abs(zs + tl - cf) < bound
            chk.append((f'zero sum vs closed form at {d}', good))
            cr['zero_side'].append(dict(delta=d, zeros=zs, tail=tl, closed=cf, diff=zs + tl - cf, bound=bound))
            print(f'   delta {d:4.2f}: zeros {zs:.7f} + tail {tl:.7f} = {zs+tl:.7f}  closed {cf:.7f}  '
                  f'diff {zs+tl-cf:+.2e} (bound {bound:.1e})')
        # predictions at the realised deltas, random-phase SE, separation from zeta
        print('   delta_k      D_f      SE_rp   D_zeta   (D_f-D_zeta)/SE   L_window')
        for d0 in LEVELS:
            d = dk(d0); L, npt = window_len(d0)
            se = math.sqrt(rp_var(gpos, [(1.0, d)], L, [central(name, d)] if ncen else None)) / d
            Df, Dz = D_closed(name, d), D_zeta(d)
            cr['levels'].append(dict(nominal=d0, delta=d, k=kshift(d0), D=Df, se=se, Dzeta=Dz, L=L, npts=npt))
            print(f'   {d:.6f} {Df:9.5f} {se:8.5f} {Dz:8.5f} {(Df-Dz)/se:10.1f} {L:10.3f}')
        print('   corners: delta0, n, Lam_f(n), slope jump of K = delta D (-2 Lam/n), S2 pred, S2 cornerless, SE, power')
        cr['corner_power'] = []
        for d0 in CORNERS:
            n = int(round(d0 + 1))
            lam = lam_f_small(name).get(n, 0.0)
            for st in STEPS_TRIED:
                ds = [dk(d0 - st), dk(d0), dk(d0 + st)]
                cc = [1.0, -2.0, 1.0]
                L, npt = window_len(d0 + st)
                s2 = sum(ci * K_closed(name, di) for ci, di in zip(cc, ds))
                s2n = sum(ci * K_closed(name, di, drop=n) for ci, di in zip(cc, ds))
                se = math.sqrt(rp_var(gpos, list(zip(cc, ds)), L, [central(name, di) for di in ds] if ncen else None))
                row = dict(delta0=d0, n=n, step=st, Lam=lam, jumpK=-2 * lam / n, jumpD=-2 * lam / (n * (n - 1)),
                           deltas=ds, S2=s2, S2_cornerless=s2n, se=se, L=L, npts=npt)
                cr['corner_power'].append(row)
                if st == STEP:
                    cr['corners'].append(row)
                print(f'   {d0:3.0f} {n:2d} step {st:4.2f} {lam:+.5f} {-2*lam/n:+.5f}  {s2:+.6f} {s2n:+.6f} {se:.6f} '
                      f'{(s2-s2n)/se:+.1f}')
        # mean of E_f = psi_f/sqrt(x) over the whole grid
        L = J * H
        lam0 = -(c1 - 2 - lam1)                       # L'/L(0) = -(c_1 - 2 - L'/L(1))
        x = np.exp(U0 + H * np.arange(J + 1))
        # the zeros below TZ with their true phases on the grid: E_T(x) = -2r - sum_{0<|g|<TZ} x^{i g}/rho
        # - L'/L(0)/sqrt x + sum_k x^{-k-1}/(k + 1/2); finite-window value ZT of mean F_T^2 and its diagonal ZS
        u = U0 + H * np.arange(J + 1)
        Ez = np.zeros(J + 1)
        cz = 1 / (0.5 + 1j * gpos)
        for a0 in range(0, J + 1, 4000):
            Ez[a0:a0 + 4000] = -2 * np.real(np.exp(1j * np.outer(u[a0:a0 + 4000], gpos)) @ cz)
        Ez += -2 * ncen - lam0 * np.exp(-u / 2) + 2 * np.exp(-u) + (2 / 3) * np.exp(-2 * u)
        np.save(os.path.join(scr, f'Ez_{name}.npy'), Ez)

        def ZT(d0, dwin):
            k = kshift(d0); n = J - kshift(dwin) + 1; ry = math.exp(k * H / 2)
            return float(np.mean((ry * Ez[k:k + n] - Ez[:n]) ** 2))

        def ZS(d):
            return 2 * float(np.sum(np.abs(wz(gpos, d)) ** 2)) + ncen * 4 * (math.sqrt(1 + d) - 1) ** 2
        print('   zero-corrected frame: delta_k, ZT (window mean of F_T^2), ZS (diagonal), OD = ZT - ZS, tolerance on K')
        for r in cr['levels']:
            r['ZT'] = ZT(r['nominal'], r['nominal']); r['ZS'] = ZS(r['delta']); r['K'] = K_closed(name, r['delta'])
            r['tolZ'] = TOLZ * (2 + r['delta'])
            print(f'   {r["delta"]:.6f} {r["ZT"]:9.5f} {r["ZS"]:9.5f} {r["ZT"]-r["ZS"]:+9.5f} {r["tolZ"]:.4f}')
        cr['cornersZ'] = []
        print('   zero-corrected corners (step 0.1): delta0, n, S2 pred, S2 cornerless, signal, tolerance')
        for d0 in CORNERS:
            n = int(round(d0 + 1)); noms = [d0 - STEPZ, d0, d0 + STEPZ]
            ds = [dk(v) for v in noms]
            zt = [ZT(v, d0 + STEPZ) for v in noms]; zs = [ZS(d) for d in ds]
            s2 = K_closed(name, ds[0]) - 2 * K_closed(name, ds[1]) + K_closed(name, ds[2])
            s2n = K_closed(name, ds[0], drop=n) - 2 * K_closed(name, ds[1], drop=n) + K_closed(name, ds[2], drop=n)
            tol = TOLZ * (2 + d0)
            cr['cornersZ'].append(dict(delta0=d0, n=n, noms=noms, deltas=ds, ZT=zt, ZS=zs, S2=s2, S2_cornerless=s2n,
                                       tol=tol, jumpK=-2 * lam_f_small(name).get(n, 0.0) / n))
            print(f'   {d0:3.0f} {n:2d} {s2:+.6f} {s2n:+.6f} {s2 - s2n:+.6f} {tol:.4f}')
        mconst = float(np.mean(-lam0 / np.sqrt(x)))
        seE = math.sqrt(2 * float(np.sum(sinc2(gpos, L) / (0.25 + gpos ** 2))))
        cr['Emean'] = dict(pred=-2 * c['rank'] + mconst, bias=-2 * c['rank'], const_term=mconst, se=seE,
                           LprimeL0=lam0)
        print(f'   mean of E_f on the grid: -2r = {-2*c["rank"]}, + mean of -L\'/L(0)/sqrt x = {mconst:+.6f} '
              f'(L\'/L(0) = {lam0:.6f}); SE_rp {seE:.5f}')
        res['curves'][name] = cr
        for nm, g in chk:
            print(f'   [{"ok" if g else "FAIL"}] {nm}')
            ok &= bool(g)
    # zeta on the same grid (pipeline check R0) and the cross terms
    res['zeta'] = []
    for d0 in LEVELS:
        d = dk(d0); L, _ = window_len(d0)
        res['zeta'].append(dict(nominal=d0, delta=d, D=D_zeta(d), se=math.sqrt(rp_var(zz, [(1.0, d)], L)) / d))
    print('== zeta (pipeline check): delta_k, D, SE_rp: ' +
          '; '.join(f'{r["delta"]:.4f} {r["D"]:.5f} {r["se"]:.5f}' for r in res['zeta']))
    res['cross'] = []
    g11, g37 = load_zeros(scr, '11a'), load_zeros(scr, '37a')
    g11, g37 = g11[g11 > 0], g37[g37 > 0]
    dmin = min(float(np.min(np.abs(a[:, None] - b[None, :]))) for a, b in ((g11, g37), (g11, zz), (g37, zz)))
    print(f'== smallest distance between ordinates of two different L-functions below {TZ:g}: {dmin:.2e}')
    res['min_ordinate_distance'] = dmin
    for d0 in CROSS:
        d = dk(d0); L, _ = window_len(d0)
        row = dict(nominal=d0, delta=d,
                   se_11a_37a=math.sqrt(rp_var_cross(g11, g37, d, L, 0.0, central('37a', d))) / d,
                   se_11a_zeta=math.sqrt(rp_var_cross(g11, zz, d, L)) / d,
                   se_37a_zeta=math.sqrt(rp_var_cross(g37, zz, d, L, central('37a', d), 0.0)) / d)
        res['cross'].append(row)
        print(f'   cross SE at delta {d:.4f}: 11a.37a {row["se_11a_37a"]:.5f}  11a.zeta {row["se_11a_zeta"]:.5f}  '
              f'37a.zeta {row["se_37a_zeta"]:.5f}')
    json.dump(res, open(os.path.join(OUT, 'r220_theory.json'), 'w'), indent=1)
    print('RESULT theory:', 'PASS' if ok else 'FAIL')
    return ok


# ---------------------------------------------------------------- phase: sieve
def sieve(scr):
    pari = get_pari()
    names = list(CURVES)
    for name in names:
        pari(f'E{name[:2]}=ellinit({CURVES[name]["coef"]})')
    bins = {k: np.zeros(J + 1) for k in names + ['zeta']}
    nprimes = 0; beyond = 0.0
    chunk = 2 * 10 ** 6
    small = {}                                   # p <= 1e4: a_p for the prime powers
    t0 = time.time()
    for a in range(0, int(XHI), chunk):
        b = min(a + chunk, int(XHI))
        ps = np.array(str(pari(f'v=primes([{a + 1},{b}])'))[1:-1].split(','), dtype=np.int64)
        lp = np.log(ps.astype(float))
        idx = np.maximum(np.ceil((lp - U0) / H - 1e-9), 0).astype(np.int64)
        nprimes += len(ps)
        keep = idx <= J                               # primes in (x_J, 1e8] lie beyond the last grid point
        beyond += float(np.sum(lp[~keep]))
        ps, lp, idx = ps[keep], lp[keep], idx[keep]
        np.add.at(bins['zeta'], idx, lp)
        for name in names:
            ap = np.array(str(pari(f'apply(p->ellap(E{name[:2]},p),v)'))[1:-1].split(','), dtype=np.int64)[keep]
            assert np.all(ap * ap <= 4 * ps + 1)                      # Hasse
            np.add.at(bins[name], idx, ap / np.sqrt(ps) * lp)
            if a == 0:
                m = ps <= 10 ** 4
                small[name] = (ps[m], ap[m])
                assert [int(v) for v in ap[:6]] == CURVES[name]['ap']
    # prime powers p^k <= 1e8, k >= 2
    npow = 0
    for name in names:
        c = CURVES[name]
        for p, a_p in zip(*small[name]):
            p = int(p); t = a_p / math.sqrt(p); lpp = math.log(p)
            s0, s1 = 2.0, t
            q, k = p * p, 2
            while q <= XHI:
                if p == c['bad']:
                    val = t ** k
                else:
                    s0, s1 = s1, t * s1 - s0
                    val = s1
                i = max(int(math.ceil((math.log(q) - U0) / H - 1e-9)), 0)
                if i <= J:
                    bins[name][i] += val * lpp
                if name == names[0]:
                    npow += 1
                    if i <= J:
                        bins['zeta'][i] += lpp
                    else:
                        beyond += lpp
                q *= p; k += 1
    out = {k: np.cumsum(v) for k, v in bins.items()}
    np.savez(os.path.join(scr, 'r220_grid.npz'), **{'psi_' + k: v for k, v in out.items()})
    # code checks only (no statistic of psi_f): the prime count and psi of zeta at 1e8
    psi8 = float(out['zeta'][-1]) + beyond; xJ = math.exp(U0 + J * H)
    ok = nprimes == 5761455 and abs(psi8 - 99998242.8) < 2.0
    print(f'primes to 1e8: {nprimes} (exact 5761455); prime powers k >= 2: {npow}; x_J = {xJ:.1f}; psi(1e8) = {psi8:.3f} '
          f'(reference 99998242.8); time {time.time()-t0:.0f}s')
    print('RESULT sieve:', 'PASS' if ok else 'FAIL')
    return ok


# ---------------------------------------------------------------- phase: primes
def stat(pa, pb, k, n, sub_a=0.0, sub_b=0.0):
    """mean over base points j = 0..n-1 of (Ma - sub_a x)(Mb - sub_b x)/x, M = psi(x_{j+k}) - psi(x_j)."""
    x = np.exp(U0 + H * np.arange(n))
    Ma = pa[k:k + n] - pa[:n] - sub_a * x
    Mb = pb[k:k + n] - pb[:n] - sub_b * x
    return float(np.mean(Ma * Mb / x))


def primes(scr):
    th = json.load(open(os.path.join(OUT, 'r220_theory.json')))
    g = np.load(os.path.join(scr, 'r220_grid.npz'))
    psi = {k[4:]: g[k] for k in g.files}
    res = {'levels': {}, 'corners': {}, 'Emean': {}, 'zeta': [], 'cross': [], 'rules': {}}
    rules = {}
    # R0: zeta pipeline check
    r0 = True
    print('R0 zeta (pipeline): delta_k, measured, D, z')
    for r in th['zeta']:
        d = r['delta']; k = kshift(r['nominal']); n = J - k + 1
        m = stat(psi['zeta'], psi['zeta'], k, n, d, d) / d
        zsc = (m - r['D']) / r['se']
        r0 &= abs(zsc) <= NSE
        res['zeta'].append(dict(delta=d, measured=m, D=r['D'], se=r['se'], z=zsc))
        print(f'   {d:.4f} {m:9.5f} {r["D"]:9.5f} {zsc:+6.2f}')
    rules['R0'] = bool(r0)
    r1 = r2 = r4 = r1b = r2b = True
    res['levelsZ'] = {}; res['cornersZ'] = {}
    for name in CURVES:
        cr = th['curves'][name]
        print(f'== {name}: delta_k, measured D_f, closed form, SE_rp, z, (measured - D_zeta)/SE')
        rows = []
        for r in cr['levels']:
            d = r['delta']; k = r['k']; n = J - k + 1
            m = stat(psi[name], psi[name], k, n) / d
            zsc = (m - r['D']) / r['se']
            zz = (m - r['Dzeta']) / r['se']
            sep = abs(r['D'] - r['Dzeta']) / r['se']
            r1 &= abs(zsc) <= NSE
            if sep > 10:
                r4 &= abs(zz) > 5
            rows.append(dict(delta=d, measured=m, D=r['D'], se=r['se'], z=zsc, z_vs_zeta=zz, sep=sep))
            print(f'   {d:.5f} {m:9.5f} {r["D"]:9.5f} {r["se"]:8.5f} {zsc:+6.2f} {zz:+9.1f}')
        res['levels'][name] = rows
        print('   corners: delta0, S2 measured, S2 pred, S2 cornerless, SE, z, z(cornerless)')
        crow = []
        for r in cr['corners']:
            ks = [kshift(r['delta0'] - STEP), kshift(r['delta0']), kshift(r['delta0'] + STEP)]
            n = J - ks[2] + 1
            Ks = [stat(psi[name], psi[name], k, n) for k in ks]
            s2 = Ks[0] - 2 * Ks[1] + Ks[2]
            zsc = (s2 - r['S2']) / r['se']; zn = (s2 - r['S2_cornerless']) / r['se']
            r2 &= abs(zsc) <= NSE
            if abs(r['S2'] - r['S2_cornerless']) > 10 * r['se']:
                r2 &= abs(zn) > 5
            crow.append(dict(delta0=r['delta0'], S2=s2, pred=r['S2'], cornerless=r['S2_cornerless'], se=r['se'],
                             z=zsc, z_cornerless=zn, jumpK_hat=(s2 - r['S2_cornerless']) / STEP, jumpK=r['jumpK']))
            print(f'   {r["delta0"]:3.0f} {s2:+.6f} {r["S2"]:+.6f} {r["S2_cornerless"]:+.6f} {r["se"]:.6f} '
                  f'{zsc:+6.2f} {zn:+7.1f}   slope jump of K: {(s2 - r["S2_cornerless"]) / STEP:+.4f} against {r["jumpK"]:+.4f}')
        res['corners'][name] = crow
        print('   zero-corrected: delta_k, K measured - OD, closed K, difference, tolerance')
        zrow = []
        for r, m in zip(cr['levels'], rows):
            kc = m['measured'] * r['delta'] - (r['ZT'] - r['ZS'])
            r1b &= abs(kc - r['K']) <= r['tolZ']
            zrow.append(dict(delta=r['delta'], Kcorr=kc, K=r['K'], diff=kc - r['K'], tol=r['tolZ']))
            print(f'   {r["delta"]:.5f} {kc:9.5f} {r["K"]:9.5f} {kc - r["K"]:+.5f} {r["tolZ"]:.4f}')
        res['levelsZ'][name] = zrow
        print('   zero-corrected corners: delta0, S2 measured, pred, cornerless, tolerance, slope jump of K measured/pred')
        czrow = []
        for r in cr['cornersZ']:
            ks = [kshift(v) for v in r['noms']]; n = J - ks[2] + 1
            Kc = [stat(psi[name], psi[name], k, n) - (zt - zs) for k, zt, zs in zip(ks, r['ZT'], r['ZS'])]
            s2 = Kc[0] - 2 * Kc[1] + Kc[2]
            r2b &= abs(s2 - r['S2']) <= r['tol']
            if abs(r['S2'] - r['S2_cornerless']) > 2 * r['tol']:
                r2b &= abs(s2 - r['S2_cornerless']) > r['tol']
            czrow.append(dict(delta0=r['delta0'], S2=s2, pred=r['S2'], cornerless=r['S2_cornerless'], tol=r['tol'],
                              jumpK_hat=(s2 - r['S2_cornerless']) / STEPZ, jumpK=r['jumpK']))
            print(f'   {r["delta0"]:3.0f} {s2:+.6f} {r["S2"]:+.6f} {r["S2_cornerless"]:+.6f} {r["tol"]:.4f}   '
                  f'{(s2 - r["S2_cornerless"]) / STEPZ:+.4f} against {r["jumpK"]:+.4f}')
        res['cornersZ'][name] = czrow
        x = np.exp(U0 + H * np.arange(J + 1))
        em = float(np.mean(psi[name] / np.sqrt(x)))
        e = cr['Emean']
        res['Emean'][name] = dict(measured=em, pred=e['pred'], se=e['se'], z=(em - e['pred']) / e['se'])
        print(f'   mean of E_f: {em:+.5f}  predicted {e["pred"]:+.5f}  SE {e["se"]:.5f}  z {(em - e["pred"]) / e["se"]:+.2f}')
    e11, e37 = res['Emean']['11a'], res['Emean']['37a']
    r3 = (abs(e11['z']) <= NSE and abs(e37['z']) <= NSE
          and abs(e37['measured'] - 0.0) > 5 * e37['se'] and abs(e11['measured'] + 2.0) > 5 * e11['se'])
    r5 = True
    print('== cross terms mean(M_a M_b)/(delta x): delta_k, pair, measured, SE, z, normalised')
    Dm = {nm: {round(r['delta'], 9): r['measured'] for r in res['levels'][nm]} for nm in CURVES}
    Dm['zeta'] = {round(r['delta'], 9): r['measured'] for r in res['zeta']}
    for r in th['cross']:
        d = r['delta']; k = kshift(r['nominal']); n = J - k + 1
        for a, b in (('11a', '37a'), ('11a', 'zeta'), ('37a', 'zeta')):
            sa = d if a == 'zeta' else 0.0; sb = d if b == 'zeta' else 0.0
            cv = stat(psi[a], psi[b], k, n, sa, sb) / d
            se = r[f'se_{a}_{b}']
            nc = cv / math.sqrt(Dm[a][round(d, 9)] * Dm[b][round(d, 9)])
            r5 &= abs(cv) <= NSE * se
            res['cross'].append(dict(delta=d, pair=a + '.' + b, measured=cv, se=se, z=cv / se, normalised=nc))
            print(f'   {d:.4f} {a}.{b:5s} {cv:+.5f} {se:.5f} {cv / se:+6.2f} {nc:+.4f}')
    rules.update(R1=bool(r1), R1b=bool(r1b), R2=bool(r2), R2b=bool(r2b), R3=bool(r3), R4=bool(r4), R5=bool(r5))
    # diagnostic (no rule): pointwise rms of E_f(primes) - E_T(zeros below TZ) on the grid
    res['diag'] = {}
    u = U0 + H * np.arange(J + 1)
    for name in CURVES:
        Ez = np.load(os.path.join(scr, f'Ez_{name}.npy'))
        rms = float(np.sqrt(np.mean((psi[name] / np.exp(u / 2) - Ez) ** 2)))
        res['diag'][name] = dict(rms_E_minus_ET=rms)
        print(f'== diagnostic {name}: rms of E_f - E_T on the grid {rms:.4f}')
    res['rules'] = rules
    json.dump(res, open(os.path.join(OUT, 'r220_primes.json'), 'w'), indent=1)
    for k in sorted(rules):
        print(f'{k}: {"PASS" if rules[k] else "FAIL"}')
    ok = all(rules.values())
    print('RESULT primes:', 'PASS' if ok else 'FAIL')
    return ok


# ---------------------------------------------------------------- phase: posthoc (not registered)
def posthoc(scr):
    """Heuristic for the sign of K_corr - K_f: for degree 2 the Heisenberg time at height g is
    2 ln(sqrt N g/(2 pi)), so the zeros above g*(x) = 2 pi sqrt(x/N) are inside it at ln x and carry the
    form factor tau = ln x/(2 ln(sqrt N g/2 pi)) instead of 1. With the crude weight 2 (y + 1)/g^2 per zero:
    deficit(x) = (2 (y+1)/pi) (ln(sqrt N T/2 pi) + 1 - ln(x)/2)/T for x < x* = N (T/2 pi)^2, and
    (2 (y+1)/pi) / g*(x) above; averaged over the window."""
    th = json.load(open(os.path.join(OUT, 'r220_theory.json')))
    pr = json.load(open(os.path.join(OUT, 'r220_primes.json')))
    res = {}
    for name, c in CURVES.items():
        N = c['N']
        lT = math.log(math.sqrt(N) * TZ / (2 * PI)); xs = N * (TZ / (2 * PI)) ** 2
        rows = []
        print(f'== {name}: x* = {xs:.3g}; delta_k, K_corr - K_f measured, heuristic deficit')
        for r, m in zip(th['curves'][name]['levels'], pr['levelsZ'][name]):
            d = r['delta']; u = np.linspace(U0, U0 + r['L'], 20001)
            D = np.where(u < math.log(xs), (lT + 1 - u / 2) / TZ, math.sqrt(N) / (2 * PI) * np.exp(-u / 2))
            pred = -(2 * (2 + d) / PI) * float(np.mean(D))
            rows.append(dict(delta=d, measured=m['diff'], heuristic=pred))
            print(f'   {d:.5f} {m["diff"]:+.5f} {pred:+.5f}')
        res[name] = dict(xstar=xs, rows=rows)
    json.dump(res, open(os.path.join(OUT, 'r220_posthoc.json'), 'w'), indent=1)
    print('RESULT posthoc: PASS (no rule; report only)')
    return True


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] not in ('theory', 'sieve', 'primes', 'posthoc'):
        print('usage: r220.py <theory|sieve|primes|posthoc> <scratch dir>'); sys.exit(2)
    if not os.path.isdir(sys.argv[2]):
        print('scratch dir does not exist:', sys.argv[2]); sys.exit(2)
    good = {'theory': theory, 'sieve': sieve, 'primes': primes, 'posthoc': posthoc}[sys.argv[1]](sys.argv[2])
    sys.exit(0 if good else 1)
