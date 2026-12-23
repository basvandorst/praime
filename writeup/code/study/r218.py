#!/usr/bin/env python3
"""Round 218: the truncation error of the explicit formula in the second cumulant (open point of round 216).

d = k2(primes) - k2(zero sum with N zeros) - V_N on a geometric grid, V_N = exact tail mass.
Exact split: E = Z_N + R_N (Z_N = zero sum over the first N zeros + the two elementary terms, R_N = the
omitted zeros), so d = [k2(R_N) - V_N] + 2 cov(Z_N, R_N).  This script computes, without the primes,
the mean and the covariance matrix of d when the omitted zeros carry independent uniform phases, with
the exact two-point function of the tail
    C_N(v) = sum_{omitted, both signs} e^{i gamma v}/|rho|^2 = g(e^v) e^{-v/2} - sum_{kept} (same),
g of fact 2075 (closed form, no density model), and the part of d fixed by the known zeros N+1..100,000.

Usage: r218.py <phase> <scratch dir>      phases, in this order:
  zeros  : zero side on four grids, N = 5,000 .. 100,000; exact tail covariance; predictions (no primes)
  alias  : which of the zeros 40,001..100,000 make Delta (windows around the multiples of 2 pi/h; no primes)
  sieve  : psi on the four grids, one segmented sieve pass to 3.0e10 (prints code checks only)
  known  : grid A, window W1 only: reproduces the published numbers of round 216 (known rows)
  primes : all rows and the registered rules (run after the registration is committed)
Conventions: rho = 1/2 + i gamma; "all" = both signs of gamma; psi(x) = sum_{n <= x} Lambda(n) (no grid
point is a prime power, so psi = psi_0 on the grids).
"""
import sys, json, math, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ZFILE = os.path.join(HERE, '..', '..', 'data', 'riemann', 'odlyzko_zeros1.txt')     # first 100,000 zeros, +-3e-9
ZFLINT = os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt')
OUT = os.path.join(HERE, '..', '..', 'data', 'study')
EG = 0.5772156649015329
G1 = -0.07281584548367672
PI = math.pi
C1 = 2 + EG - math.log(4 * PI)                 # sum_all 1/|rho|^2
S4E = 6 + 2 * EG + 2 * EG ** 2 + 4 * G1 - PI ** 2 / 4 - 2 * math.log(4 * PI)      # sum_all 1/|rho|^4
U0 = math.log(1e6)
H1 = math.log(2) / 1386
H2 = math.log(2) / 1000
NS = [5000, 10000, 20000, 40000, 100000]
NREF = 100000
STATS = ['E', 'M0.1', 'M0.5', 'M1', 'M2']
# grid: u_i = U0 + (i + off) h, i = 0..npts-1; W1 base points i0..i0+N-1 (x in [1e6, 1e10]); W2 the next kmax
GR = {}
for name, h, off, ks in (('A', H1, 0.0, [191, 811, 1386, 2197]), ('B', H2, 0.0, [138, 585, 1000, 1585]),
                         ('C', H1, 0.5, [191, 811, 1386, 2197]), ('D', H2, 0.5, [138, 585, 1000, 1585])):
    N = int(math.floor(math.log(1e4) / h + 1e-9))
    i0 = 1 if off == 0 else 0
    GR[name] = dict(h=h, off=off, N=N, i0=i0, ks=dict(zip(STATS[1:], ks)), npts=i0 + N + ks[-1])
ROWS = [(gn, w, s) for gn in 'ABCD' for (w, ss) in (('W1', STATS), ('W2', ['E'])) for s in ss]      # 24 rows
CHI2_95 = {19: 30.144, 24: 36.415, 5: 11.070}


def ugrid(gn):
    G = GR[gn]
    return U0 + (np.arange(G['npts']) + G['off']) * G['h']


def det_terms(u):
    x = np.exp(u)
    return (-math.log(2 * PI) - 0.5 * np.log1p(-x ** -2.0)) / np.sqrt(x)


def load_zeros():
    return np.loadtxt(ZFILE)


def lattice_sum(g, coef, u0, h, n, L=1 << 22, K=5):
    """Re sum_gamma coef_gamma exp(i gamma (u0 + i h)), i = 0..n-1.  Each gamma h is split into an FFT
    frequency 2 pi b/L and a remainder eps (|eps (i - ic)| <= pi n/(2L) = 0.008); the remainder is expanded
    to order K-1 (error 0.008^5/120 = 2e-13 per term)."""
    ic = (n - 1) / 2.0
    half = max(ic, 1.0)
    f = g * h * L / (2 * PI)
    b = np.rint(f)
    eps = (f - b) * 2 * PI / L
    bm = (b.astype(np.int64)) % L
    base = coef * np.exp(1j * (g * u0 + eps * ic))
    t = (np.arange(n) - ic) / half
    out = np.zeros(n)
    fac = 1j * eps * half
    term = base.copy()
    for k in range(K):
        A = np.bincount(bm, weights=term.real, minlength=L) + 1j * np.bincount(bm, weights=term.imag, minlength=L)
        v = np.fft.ifft(A)[:n] * L
        out += (v * t ** k).real / math.factorial(k)
        term = term * fac
    return out


def lambda_tables(n):
    la = np.zeros(n + 1)
    sv = np.ones(n + 1, dtype=bool)
    for p in range(2, n + 1):
        if sv[p]:
            sv[2 * p::p] = False
            q = p
            while q <= n:
                la[q] = math.log(p); q *= p
    idx = np.arange(n + 1, dtype=float); idx[0] = 1
    return np.cumsum(la), np.cumsum(la / idx)


_PSI, _A = lambda_tables(40000)


def cy_exact(y):
    """c_y = sum_all y^{i gamma}/|rho|^2 = g(y)/sqrt(y), y >= 1 (fact 2075; RH for the reading as a sum of |.|^2):
    g(y) = sum_{n<=y} Lambda(n)(y/n - 1) - y ln y + (1 + gamma_E) y - ln 2pi + sum_{j>=1} y^{-2j}/(2j(2j+1))."""
    y = np.asarray(y, dtype=float)
    n = np.floor(y).astype(int)
    Gy = y * _A[n] - _PSI[n] - y * np.log(y) + (1 + EG) * y
    t = 1 / y
    with np.errstate(divide='ignore', invalid='ignore'):
        triv = np.where(t < 1, -0.5 * np.log1p(-t * t) + 1 - np.arctanh(t) / t, 1 - math.log(2))
    return (Gy - math.log(2 * PI) + triv) / np.sqrt(y)


def k2(Y):
    return float(((Y - Y.mean()) ** 2).mean())


def base_range(gn, w):
    G = GR[gn]
    return (G['i0'], G['i0'] + G['N']) if w == 'W1' else (G['i0'] + G['N'], G['npts'])


def series(gn, w, s, E):
    """the statistic on the base points of window w from E on the whole grid."""
    G = GR[gn]; a, b = base_range(gn, w)
    if s == 'E':
        return E[a:b]
    k = G['ks'][s]
    return math.exp(k * G['h'] / 2) * E[a + k:b + k] - E[a:b]


def coefs(gn, s):
    """statistic = sum_s c_s E(. + s h): list of (shift, c)."""
    if s == 'E':
        return [(0, 1.0)]
    k = GR[gn]['ks'][s]
    return [(0, -1.0), (k, math.exp(k * GR[gn]['h'] / 2))]


def tailvar(gn, s, C):
    return float(sum(c * c2 * C[abs(k - k2_)] for k, c in coefs(gn, s) for k2_, c2 in coefs(gn, s)))


def avec(gn, w, s, Z):
    """a with 2 cov(Y_Z, R_Y) = sum_i a_i R_i (R on the whole grid)."""
    G = GR[gn]; a0, b0 = base_range(gn, w)
    Y = series(gn, w, s, Z); yt = Y - Y.mean(); J = b0 - a0
    a = np.zeros(G['npts'])
    for k, c in coefs(gn, s):
        a[a0 + k:b0 + k] += 2 * c * yt / J
    return a


def xcorr(a, b, n):
    """r(m) = sum_i a_i b_{i+m}, m = -(n-1)..(n-1), returned as (r_plus[0..n-1], r_minus[0..n-1])."""
    L = 1 << int(math.ceil(math.log2(2 * n)))
    fa = np.fft.rfft(a, L); fb = np.fft.rfft(b, L)
    r = np.fft.irfft(np.conj(fa) * fb, L)
    return r[:n], np.concatenate(([r[0]], r[:L - n:-1]))


def bilinear(a, b, C):
    n = a.size
    rp, rm = xcorr(a, b, n)
    return float(C[0] * rp[0] + np.dot(C[1:n], rp[1:] + rm[1:]))


def kappa(gn, s1, s2, C, n):
    """cross-covariance function of the tail statistics: kap(m) = cov(R_{s1}(j), R_{s2}(j+m)), m = -(n-1)..(n-1)."""
    m = np.arange(-(n - 1), n)
    kap = np.zeros(m.size)
    for k, c in coefs(gn, s1):
        for kk, cc in coefs(gn, s2):
            kap += c * cc * C[np.minimum(np.abs(m + kk - k), C.size - 1)] * (np.abs(m + kk - k) < C.size)
    return m, kap


def quad_terms(gn, w1, s1, w2, s2, C):
    """Gaussian approximation: cov of the two mean squares = 2/(J1 J2) sum_{j,j'} kap(j'-j)^2;
    and for (w1,s1)=(w2,s2): m0 = E (mean R)^2 = (1/J^2) sum kap(j'-j)."""
    G = GR[gn]; n = G['npts']
    a1, b1 = base_range(gn, w1); a2, b2 = base_range(gn, w2)
    i1 = np.zeros(n); i1[a1:b1] = 1; i2 = np.zeros(n); i2[a2:b2] = 1
    rp, rm = xcorr(i1, i2, n)                       # number of pairs (j in 1, j' in 2) with j' - j = m
    m, kap = kappa(gn, s1, s2, C, n)
    cnt = np.concatenate((rm[:0:-1], rp))            # m = -(n-1)..(n-1)
    cnt = np.rint(cnt)
    J1 = b1 - a1; J2 = b2 - a2
    return float(2 * np.dot(cnt, kap ** 2) / (J1 * J2)), float(np.dot(cnt, kap) / (J1 * J2))


def synth_zeros(n_from, T_to, rng):
    """model ordinates beyond the list: N(gamma) = (gamma/2pi) ln(gamma/2pi e) + 7/8 = n - 1/2, plus a Gaussian
    jitter of 0.3 mean spacings."""
    n_to = int(T_to / (2 * PI) * math.log(T_to / (2 * PI * math.e)) + 7 / 8)
    n = np.arange(n_from, n_to + 1, dtype=float)
    gz = 2 * PI * n / np.log(np.maximum(n, 3))
    for _ in range(40):
        F = gz / (2 * PI) * np.log(gz / (2 * PI * math.e)) + 7 / 8 - (n - 0.5)
        gz = gz - F / (np.log(gz / (2 * PI)) / (2 * PI))
    dens = np.log(gz / (2 * PI)) / (2 * PI)
    return gz, gz + rng.normal(0, 0.3, gz.size) / dens


def phase_zeros(scr):
    t0 = time.time()
    g = load_zeros()
    gf = np.loadtxt(ZFLINT)
    res = dict(grids={k: dict(h=v['h'], off=v['off'], N=v['N'], i0=v['i0'], npts=v['npts'], ks=v['ks'],
                              deltas={s: math.exp(k * v['h']) - 1 for s, k in v['ks'].items()}) for k, v in GR.items()},
               NS=NS, rows=['%s %s %s' % r for r in ROWS])
    # ---- code checks on the zero list and the constants
    chk = {}
    chk['zeros_count'] = int(g.size); chk['T_100000'] = float(g[-1]); chk['T_40000'] = float(g[39999])
    chk['odlyzko_minus_flint_max'] = float(np.abs(g[:40000] - gf).max())
    T = g[-1]
    chk['N_of_T_smooth'] = T / (2 * PI) * math.log(T / (2 * PI * math.e)) + 7 / 8
    s2 = float(2 * np.sum(1 / (0.25 + g ** 2))); s4 = float(2 * np.sum(1 / (0.25 + g ** 2) ** 2))
    chk['c1'] = C1; chk['c1_zeros_100000'] = s2; chk['V_E'] = {}
    for n in NS:
        Tn = g[n - 1]
        chk['V_E'][str(n)] = dict(exact=C1 - float(2 * np.sum(1 / (0.25 + g[:n] ** 2))), T=float(Tn),
                                  integral=(math.log(Tn / (2 * PI)) + 1) / (PI * Tn))
    chk['S4E_closed'] = S4E; chk['S4E_zeros_100000'] = s4
    chk['S4E_tail_est'] = (math.log(T / (2 * PI)) + 1 / 3) / (3 * PI * T ** 3)
    print('zero list: %d zeros, T = %.6f; max |Odlyzko - flint| over the first 40,000 = %.2e; smooth N(T) = %.2f'
          % (g.size, T, chk['odlyzko_minus_flint_max'], chk['N_of_T_smooth']))
    print('c_1 = %.10f (must be 0.0461914); zeros %.10f + integral tail %.4e = %.10f' % (C1, s2, chk['V_E'][str(NREF)]['integral'], s2 + chk['V_E'][str(NREF)]['integral']))
    print('sum_all 1/|rho|^4 closed %.9e (must be 7.420127288e-5); 100,000 zeros %.9e, gap %.2e (tail estimate %.2e)' % (S4E, s4, S4E - s4, chk['S4E_tail_est']))
    for n in NS:
        v = chk['V_E'][str(n)]
        print('  N = %6d  T_N = %10.3f  exact tail mass V = c_1 - kept = %.6e   integral (ln(T/2pi)+1)/(pi T) = %.6e   diff %+.2e (%.3f %%)'
              % (n, v['T'], v['exact'], v['integral'], v['exact'] - v['integral'], 100 * (v['exact'] / v['integral'] - 1)))
    # c_y against the zeros
    cyc = []
    for y in (1.0, 1.0005, 1.5, 2.0, 3.0, 7.3, 100.0, 9973.5):
        zs = float(2 * np.sum(np.cos(g * math.log(y)) / (0.25 + g ** 2)))
        cyc.append(dict(y=y, closed=float(cy_exact(np.array([y]))[0]), zeros=zs))
        print('  c_y at y = %-8g closed %.10f  100,000 zeros %.10f  diff %+.3e' % (y, cyc[-1]['closed'], zs, cyc[-1]['closed'] - zs))
    chk['cy_check'] = cyc
    res['checks'] = chk
    # ---- zero sums on the grids, cumulative in N
    bands = [(0, NS[0])] + [(NS[i], NS[i + 1]) for i in range(len(NS) - 1)]
    Z = {}
    for gn in 'ABCD':
        G = GR[gn]; u = ugrid(gn); acc = det_terms(u); Z[gn] = {}
        for (lo, hi), n in zip(bands, NS):
            gb = g[lo:hi]
            acc = acc + lattice_sum(gb, -2.0 / (0.5 + 1j * gb), u[0], G['h'], G['npts'])
            Z[gn][n] = acc.copy()
        np.save(os.path.join(scr, 'Z_%s.npy' % gn), np.array([Z[gn][n] for n in NS]))
    print('zero sums done, %.1f s' % (time.time() - t0))
    old = os.path.join(scr, '..', 'r216', 'E_zero40.npy')
    if os.path.exists(old):
        # round 216 used the flint list; rebuild with the flint ordinates for a like-for-like comparison
        uA = ugrid('A')
        Zf = det_terms(uA) + lattice_sum(gf, -2.0 / (0.5 + 1j * gf), uA[0], H1, GR['A']['npts'])
        chk['E_zero40_vs_r216_flint'] = float(np.abs(Zf - np.load(old)).max())
        chk['E_zero40_vs_r216_odlyzko'] = float(np.abs(Z['A'][40000] - np.load(old)).max())
        print('grid A, 40,000 zeros: max |this sum - round 216 stored sum| = %.2e (flint list), %.2e (Odlyzko list)'
              % (chk['E_zero40_vs_r216_flint'], chk['E_zero40_vs_r216_odlyzko']))
    # ---- exact tail covariance on each lattice: C_N(m) = c_y(e^{m h}) - kept sum
    Cex = {}
    for h, tag in ((H1, 'h1'), (H2, 'h2')):
        n = max(GR[k]['npts'] for k in GR if GR[k]['h'] == h)
        cy = cy_exact(np.exp(h * np.arange(n))); cy[0] = C1
        acc = np.zeros(n); Cex[tag] = {}
        for (lo, hi), nn in zip(bands, NS):
            gb = g[lo:hi]
            acc = acc + lattice_sum(gb, (2.0 / (0.25 + gb ** 2)).astype(complex), 0.0, h, n)
            Cex[tag][nn] = cy - acc
        np.save(os.path.join(scr, 'C_%s.npy' % tag), np.array([Cex[tag][nn] for nn in NS]))
    res['C_lags'] = {tag: {str(nn): {str(m): float(Cex[tag][nn][m]) for m in (0, 1, 2, 3, 5, 17, 191, 1000, 1386, 5000, 14000)} for nn in NS} for tag in Cex}
    for tag in Cex:
        c = Cex[tag][NREF]
        print('lattice %s, N = 100,000: C(0) = %.6e; C(m)/C(0) at m = 1, 2, 3, 5, 17: %s; max |C(m)/C(0)| over m >= 1: %.4f; sum_{m>=1} (C(m)/C(0))^2 = %.4f'
              % (tag, c[0], ' '.join('%+.4f' % (c[m] / c[0]) for m in (1, 2, 3, 5, 17)), np.abs(c[1:]).max() / c[0], float(np.sum((c[1:] / c[0]) ** 2))))
    tagof = lambda gn: 'h1' if GR[gn]['h'] == H1 else 'h2'
    # ---- per row and N: zero-side k2, exact tail V, white sd (round 216's formula), exact random-phase sd
    rows = {}
    A100 = {}
    for (gn, w, s) in ROWS:
        key = '%s %s %s' % (gn, w, s); G = GR[gn]; a0, b0 = base_range(gn, w); J = b0 - a0
        r = dict(J=J, per_N={})
        for n in NS:
            C = Cex[tagof(gn)][n]
            Y = series(gn, w, s, Z[gn][n]); V = tailvar(gn, s, C)
            a = avec(gn, w, s, Z[gn][n])
            vlin = bilinear(a, a, C)
            vq, m0 = quad_terms(gn, w, s, w, s, C)
            m2 = float((Y ** 2).mean())
            r['per_N'][str(n)] = dict(k2_zero=k2(Y), V=V, m0=m0, var_lin=vlin, var_quad=vq, sd=math.sqrt(vlin + vq),
                                      sd_white=(2 * math.sqrt(m2 * V) + math.sqrt(2) * V) / math.sqrt(J),
                                      var_lin_white=float(V * np.dot(a, a)))
            if n == NREF:
                A100[key] = a
        ref = r['per_N'][str(NREF)]
        for n in NS:
            p = r['per_N'][str(n)]
            p['Delta'] = (ref['k2_zero'] - p['k2_zero']) - (p['V'] - ref['V'])     # d_N - d_100000, zeros only
        rows[key] = r
    res['rows_data'] = rows
    # S terms: effect on the zero-side k2 (grid A, W1, E)
    uA = ugrid('A'); a0, b0 = base_range('A', 'W1')
    S = det_terms(uA)[a0:b0]
    res['S_terms'] = dict(mean_sq=float((S ** 2).mean()), k2_with_minus_without=k2(Z['A'][NREF][a0:b0]) - k2(Z['A'][NREF][a0:b0] - S))
    print('elementary terms S on grid A, W1: mean S^2 = %.3e; k2(Z) - k2(Z - S) = %+.3e (kept on the zero side)' % (res['S_terms']['mean_sq'], res['S_terms']['k2_with_minus_without']))
    # ---- covariance matrix of the 24 rows at N = 100,000: exact within a grid
    nr = len(ROWS); Sig = np.zeros((nr, nr))
    for i, (gn, w, s) in enumerate(ROWS):
        for j, (gn2, w2, s2) in enumerate(ROWS):
            if gn2 == gn and j >= i:
                C = Cex[tagof(gn)][NREF]
                v = bilinear(A100['%s %s %s' % (gn, w, s)], A100['%s %s %s' % (gn2, w2, s2)], C) + quad_terms(gn, w, s, w2, s2, C)[0]
                Sig[i, j] = Sig[j, i] = v
    # ---- model ordinates beyond the list: variance (to compare with the exact one) and the cross-grid blocks
    rng = np.random.default_rng(218)
    TTOP = 1.5e6
    gp, gj = synth_zeros(NREF + 1, TTOP, rng)
    Vtop = (math.log(TTOP / (2 * PI)) + 1) / (PI * TTOP)
    chk['synth'] = dict(n=int(gp.size), first=float(gp[0]), Vmodel=float(2 * np.sum(1 / (0.25 + gp ** 2)) + Vtop), Vexact=chk['V_E'][str(NREF)]['exact'], Vtop=Vtop)
    LF = 1 << 20
    spec = np.empty((nr, LF), dtype=np.complex64)
    for i, (gn, w, s) in enumerate(ROWS):
        a = A100['%s %s %s' % (gn, w, s)]
        spec[i] = (np.fft.ifft(a, LF) * LF).astype(np.complex64)             # sum_i a_i e^{2 pi i b i/L}
    Sm = {}
    for lab, gz in (('picket', gp), ('jitter', gj)):
        Gm = np.zeros((nr, nr), dtype=complex)
        for c0 in range(0, gz.size, 200000):
            gg = gz[c0:c0 + 200000]; wgt = 2.0 / (0.25 + gg ** 2)
            M = np.empty((nr, gg.size), dtype=complex)
            for gn in 'ABCD':
                G = GR[gn]
                bins = np.rint(gg * G['h'] * LF / (2 * PI)).astype(np.int64) % LF
                ph = np.exp(1j * gg * (U0 + G['off'] * G['h']))
                for i, r_ in enumerate(ROWS):
                    if r_[0] == gn:
                        M[i] = spec[i][bins] * ph
            Gm += (M * wgt) @ M.conj().T
        Gm = Gm.real
        for i in range(nr):
            for j in range(nr):
                if ROWS[i][0] == ROWS[j][0]:
                    Gm[i, j] += Vtop * float(np.dot(A100['%s %s %s' % ROWS[i]], A100['%s %s %s' % ROWS[j]]))
        Sm[lab] = Gm
    del spec
    lin_exact = np.array([rows['%s %s %s' % r]['per_N'][str(NREF)]['var_lin'] for r in ROWS])
    res['model_over_exact_var'] = {lab: [float(Sm[lab][i, i] / lin_exact[i]) for i in range(nr)] for lab in Sm}
    # cross-grid blocks from the jitter model (the exact two-point function is only available on one lattice)
    xmax = 0.0
    for i in range(nr):
        for j in range(nr):
            if ROWS[i][0] != ROWS[j][0]:
                Sig[i, j] = Sm['jitter'][i, j]
                xmax = max(xmax, abs(Sig[i, j]) / math.sqrt(Sig[i, i] * Sig[j, j]))
    res['cross_grid_max_abs_corr'] = xmax
    ev = np.linalg.eigvalsh(Sig)
    res['Sigma'] = Sig.tolist(); res['Sigma_min_eig'] = float(ev.min())
    sd = np.sqrt(np.diag(Sig)); Cor = Sig / np.outer(sd, sd)
    res['Corr'] = Cor.tolist()
    print('covariance matrix of the 24 rows: min eigenvalue %.3e (max %.3e); largest cross-grid |corr| %.3f' % (ev.min(), ev.max(), xmax))
    print('model/exact variance (picket): min %.3f max %.3f; (jitter): min %.3f max %.3f'
          % (min(res['model_over_exact_var']['picket']), max(res['model_over_exact_var']['picket']),
             min(res['model_over_exact_var']['jitter']), max(res['model_over_exact_var']['jitter'])))
    # ---- table
    print('\nrow            J      N    k2_zero      V_exact     m0        sd_white   sd_exact  ratio |  Delta_N = d_N - d_100000 (zeros only)')
    for (gn, w, s) in ROWS:
        key = '%s %s %s' % (gn, w, s); r = rows[key]
        for n in NS:
            p = r['per_N'][str(n)]
            print('%-12s %6d %6d  %.8f  %.5e  %.2e  %.3e  %.3e  %.3f | %+.4e' % (key, r['J'], n, p['k2_zero'], p['V'], p['m0'], p['sd_white'], p['sd'], p['sd'] / p['sd_white'], p['Delta']))
    print('\ncorrelation of the rows within grid A (N = 100,000), W1 E, M0.1, M0.5, M1, M2, W2 E:')
    for i in range(6):
        print('  ' + ' '.join('%+.3f' % Cor[i, j] for j in range(6)))
    # ---- probability of the registered rules under the model (multivariate normal)
    Lc = np.linalg.cholesky(Cor + 1e-12 * np.eye(nr))
    zs = rng.normal(size=(200000, nr)) @ Lc.T
    Ci = np.linalg.inv(Cor)
    chi = np.einsum('ij,jk,ik->i', zs, Ci, zs)
    allin = (np.abs(zs) <= 2).all(1)
    res['model_prob'] = dict(all_within_2sd=float(allin.mean()), chi2_le_36_415=float((chi <= CHI2_95[24]).mean()),
                             both=float((allin & (chi <= CHI2_95[24])).mean()))
    print('under the model: P(all 24 |z| <= 2) = %.3f, P(chi2 <= 36.415) = %.3f, both %.3f' % (res['model_prob']['all_within_2sd'], res['model_prob']['chi2_le_36_415'], res['model_prob']['both']))
    json.dump(res, open(os.path.join(OUT, 'r218_zero.json'), 'w'), indent=0)


def phase_alias(scr):
    """Delta_40000 = d_40000 - d_100000 (zeros only) rebuilt from the zeros 40,001..100,000 that lie within W of a
    multiple of 2 pi/h: Delta_sub = k2(Z_40000 + B_sub) - k2(Z_40000) - V_sub."""
    g = load_zeros(); z = json.load(open(os.path.join(OUT, 'r218_zero.json')))
    res = {}
    for gn in 'AB':
        G = GR[gn]; u = ugrid(gn); Om = 2 * PI / G['h']
        Z40 = np.load(os.path.join(scr, 'Z_%s.npy' % gn))[NS.index(40000)]
        a0, b0 = base_range(gn, 'W1'); gb = g[40000:]
        dist = np.abs(gb - Om * np.rint(gb / Om)); kk = np.rint(gb / Om).astype(int)
        full = z['rows_data']['%s W1 E' % gn]['per_N']['40000']['Delta']
        print('grid %s: 2 pi/h = %.2f; multiples inside (T_40000, T_100000): %s; full Delta_40000 = %+.4e' % (gn, Om, sorted(set(kk[dist < 50])), full))
        res[gn] = dict(Omega=Om, full=full, windows={})
        sels = [('W=%d' % W, dist <= W) for W in (30, 100, 300, 1000)] + [('k=%d, W=300' % k, (dist <= 300) & (kk == k)) for k in sorted(set(kk[dist < 50]))]
        sels.append(('complement of W=1000', dist > 1000))
        for lab, m in sels:
            gs = gb[m]
            B = lattice_sum(gs, -2.0 / (0.5 + 1j * gs), u[0], G['h'], G['npts'])
            V = float(2 * np.sum(1 / (0.25 + gs ** 2)))
            d = k2((Z40 + B)[a0:b0]) - k2(Z40[a0:b0]) - V
            res[gn]['windows'][lab] = dict(n=int(m.sum()), V=V, Delta=d)
            print('   %-22s %6d zeros  tail mass %.3e  Delta_sub = %+.4e' % (lab, int(m.sum()), V, d))
    json.dump(res, open(os.path.join(OUT, 'r218_alias.json'), 'w'), indent=1)


def small_primes(n):
    sv = np.ones(n + 1, dtype=bool); sv[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if sv[p]:
            sv[p * p::p] = False
    return np.nonzero(sv)[0]


def phase_sieve(scr):
    """psi(x) = sum_{n <= x} Lambda(n) on the four grids; the odd-only segmented sieve of r216.py."""
    xs = {gn: np.exp(ugrid(gn)) for gn in 'ABCD'}
    XMAX = int(max(x[-1] for x in xs.values())) + 2
    base = small_primes(int(XMAX ** 0.5) + 1)
    odd = base[1:]
    SEG = 1 << 24
    theta = {gn: np.zeros(xs[gn].size) for gn in xs}
    run = 0.0; cnt = 0; pi9 = None; th6 = None
    lo = 0
    while lo < XMAX:
        hi = min(lo + SEG, XMAX)
        fl = np.ones((hi - lo) // 2, dtype=bool)
        for p in odd:
            pp = int(p) * int(p)
            if pp >= hi:
                break
            st = max(pp, ((lo + p - 1) // p) * p)
            if st % 2 == 0:
                st += p
            fl[(st - lo) // 2::p] = False
        pr = lo + 2 * np.nonzero(fl)[0] + 1
        if lo == 0:
            pr = np.concatenate(([2], pr[1:]))
        cs = run + np.cumsum(np.log(pr.astype(np.float64)))
        for gn, x in xs.items():
            j0 = np.searchsorted(x, lo, 'left'); j1 = np.searchsorted(x, hi, 'left')
            idx = np.searchsorted(pr, x[j0:j1], 'right')
            theta[gn][j0:j1] = np.where(idx > 0, cs[np.maximum(idx - 1, 0)], run)
        if lo < 10 ** 6 <= hi:
            i6 = np.searchsorted(pr, 10 ** 6, 'right'); th6 = float(cs[i6 - 1])
        if lo < 10 ** 9 <= hi:
            pi9 = cnt + int(np.searchsorted(pr, 10 ** 9, 'right'))
        run = float(cs[-1]); cnt += pr.size
        lo = hi
    pw = []; lg = []
    for p in base:
        q = int(p) * int(p)
        while q <= XMAX:
            pw.append(q); lg.append(math.log(p)); q *= int(p)
    o = np.argsort(pw); pw = np.array(pw)[o]; cl = np.concatenate(([0.0], np.cumsum(np.array(lg)[o])))
    for gn, x in xs.items():
        np.save(os.path.join(scr, 'psi_%s.npy' % gn), theta[gn] + cl[np.searchsorted(pw, x, 'right')])
    psi6 = th6 + cl[np.searchsorted(pw, 10 ** 6, 'right')]
    same = None
    old = os.path.join(scr, '..', 'r216', 'psi_grid.npy')
    if os.path.exists(old):
        same = bool(np.array_equal(np.load(old), np.load(os.path.join(scr, 'psi_A.npy'))))
    print('code checks: pi(1e9) = %d (must be 50847534); psi(1e6) = %.6f (must be 999586.597); grid A identical to the stored grid of round 216: %s' % (pi9, psi6, same))
    json.dump(dict(pi_1e9=pi9, psi_1e6=psi6, theta_1e6=th6, XMAX=XMAX, gridA_identical_to_r216=same), open(os.path.join(scr, 'sieve_checks.json'), 'w'))


def measure(scr, rowsel, Ns):
    z = json.load(open(os.path.join(OUT, 'r218_zero.json')))
    out = {}
    for gn in sorted(set(r[0] for r in rowsel)):
        psi = np.load(os.path.join(scr, 'psi_%s.npy' % gn)); x = np.exp(ugrid(gn))
        E = (psi - x) / np.sqrt(x)
        Zs = np.load(os.path.join(scr, 'Z_%s.npy' % gn))
        for (g_, w, s) in rowsel:
            if g_ != gn:
                continue
            key = '%s %s %s' % (g_, w, s); Yp = series(gn, w, s, E); o = dict(k2_primes=k2(Yp), per_N={})
            for n in Ns:
                Yz = series(gn, w, s, Zs[NS.index(n)]); R = Yp - Yz
                p = z['rows_data'][key]['per_N'][str(n)]
                o['per_N'][str(n)] = dict(d=k2(Yp) - k2(Yz) - p['V'], mean_R2=float((R ** 2).mean()), k2_R=k2(R),
                                          cov2=float(2 * np.mean((Yz - Yz.mean()) * (R - R.mean()))))
            out[key] = o
    return z, out


def phase_known(scr):
    """grid A, window W1: the published numbers of round 216 (N = 40,000 all statistics; N = 10,000, 20,000 for E)."""
    sel = [r for r in ROWS if r[0] == 'A' and r[1] == 'W1']
    z, out = measure(scr, sel, [10000, 20000, 40000])
    pub = {'E': -6.510763592897095e-05, 'M0.1': -0.00011611191092045225, 'M0.5': -0.0001033823282074603,
           'M1': -0.00031045729848658277, 'M2': -0.00029984064058607984}
    ok = True
    for (g_, w, s) in sel:
        key = '%s %s %s' % (g_, w, s); d = out[key]['per_N']['40000']['d']
        good = abs(d - pub[s]) < 1e-7; ok &= good
        print('%-10s d(40,000) = %+.6e  round 216: %+.6e  diff %+.1e  %s' % (key, d, pub[s], d - pub[s], 'ok' if good else 'FAIL'))
    for n, v in ((10000, -1.083e-4), (20000, -6.520e-5)):
        d = out['A W1 E']['per_N'][str(n)]['d']; good = abs(d - v) < 6e-8; ok &= good
        print('A W1 E     d(%d) = %+.4e  round 216 check F5: %+.4e  %s' % (n, d, v, 'ok' if good else 'FAIL'))
    json.dump(out, open(os.path.join(OUT, 'r218_known.json'), 'w'), indent=1)
    print('known rows reproduced:', 'PASS' if ok else 'FAIL')
    if not ok:
        sys.exit(1)


def phase_primes(scr):
    z, out = measure(scr, ROWS, NS)
    Sig = np.array(z['Sigma']); sd = np.sqrt(np.diag(Sig)); Cor = np.array(z['Corr'])
    zz = np.zeros(len(ROWS)); res = dict(rows=out, z={}, rules={})
    print('row           N      d_N          predicted     sd        z      | mean R^2    V_exact    2cov(Z,R)')
    ident = 0.0
    for i, (g_, w, s) in enumerate(ROWS):
        key = '%s %s %s' % (g_, w, s); zr = z['rows_data'][key]
        m0 = zr['per_N'][str(NREF)]['m0']
        for n in NS:
            p = zr['per_N'][str(n)]; o = out[key]['per_N'][str(n)]
            pred = p['Delta'] - m0
            o['pred'] = pred; o['resid'] = o['d'] - pred; o['z'] = o['resid'] / sd[i]
            ident = max(ident, abs(o['resid'] - (out[key]['per_N'][str(NREF)]['d'] + m0)))
            print('%-12s %6d  %+.4e  %+.4e  %.2e  %+.2f | %.4e  %.4e  %+.3e' % (key, n, o['d'], pred, sd[i], o['z'], o['mean_R2'], p['V'], o['cov2']))
        zz[i] = out[key]['per_N'][str(NREF)]['z']; res['z'][key] = float(zz[i])
    known = np.array([r[0] == 'A' and r[1] == 'W1' for r in ROWS]); blind = ~known
    chi_all = float(zz @ np.linalg.solve(Cor, zz))
    chi_blind = float(zz[blind] @ np.linalg.solve(Cor[np.ix_(blind, blind)], zz[blind]))
    chi_known = float(zz[known] @ np.linalg.solve(Cor[np.ix_(known, known)], zz[known]))
    nout = int((np.abs(zz) > 2).sum()); nout_b = int((np.abs(zz[blind]) > 2).sum())
    eb = [i for i, r in enumerate(ROWS) if r[1] == 'W1' and r[2] == 'E' and r[0] != 'A']
    one = np.ones(len(eb)); Ce = Cor[np.ix_(eb, eb)]
    zbar = float(zz[eb].mean()); zbar_sd = float(math.sqrt(one @ Ce @ one) / len(eb))
    R1 = ident < 1e-9
    R2 = (nout == 0) and (chi_all <= CHI2_95[24])
    R3 = (chi_blind <= CHI2_95[19]) and (abs(zbar) <= 2 * zbar_sd)
    r4 = []
    for gn in 'ABCD':
        key = '%s W1 E' % gn
        r4.append(out[key]['per_N'][str(NREF)]['mean_R2'] - z['rows_data'][key]['per_N'][str(NREF)]['V'])
    R4 = all(abs(v) <= 2.5e-6 for v in r4)
    res['rules'] = dict(R1_identity_max=ident, R1=bool(R1), R2=bool(R2), n_outside_2sd=nout, n_outside_2sd_blind=nout_b, chi2_all=chi_all,
                        chi2_blind=chi_blind, chi2_known=chi_known, R3=bool(R3), zbar_blind_E=zbar, zbar_sd=zbar_sd, R4=bool(R4), R4_values=r4)
    print('\nz (N-independent residual / sd):')
    for gn in 'ABCD':
        print('  grid %s: ' % gn + '  '.join('%s %s %+.2f' % (r[1], r[2], zz[i]) for i, r in enumerate(ROWS) if r[0] == gn))
    print('R1 (identity: residual independent of N): max spread %.1e  %s' % (ident, 'PASS' if R1 else 'FAIL'))
    print('R2 (all 24 rows within 2 sd and pooled chi2 <= 36.415): %d outside, chi2 = %.2f  %s' % (nout, chi_all, 'PASS' if R2 else 'FAIL'))
    print('   known rows (grid A, W1): chi2 = %.2f on 5; blind rows: chi2 = %.2f on 19, %d outside 2 sd' % (chi_known, chi_blind, nout_b))
    print('R3 (blind rows: chi2 <= 30.144 and |mean z of E, W1 on B, C, D| <= 2 sd of the mean): chi2 %.2f, mean z %+.3f (sd %.3f)  %s' % (chi_blind, zbar, zbar_sd, 'PASS' if R3 else 'FAIL'))
    print('R4 (mean R^2 - V at N = 100,000, E, W1, grids A-D, tolerance 2.5e-6): %s  %s' % (' '.join('%+.2e' % v for v in r4), 'PASS' if R4 else 'FAIL'))
    verdict = 'explained' if R2 else ('not explained by rule R2 (isolated rows beyond 2 sd); R3 passes: the blind grids show no negative offset' if R3
                                      else 'not explained; the blind grids do not fit the model either (R3 fails)')
    res['verdict'] = verdict
    print('verdict:', verdict)
    json.dump(res, open(os.path.join(OUT, 'r218_primes.json'), 'w'), indent=1)


if __name__ == '__main__':
    if len(sys.argv) != 3 or ('phase_' + sys.argv[1]) not in globals():
        print('usage: r218.py zeros|alias|sieve|known|primes <scratch dir>')
        sys.exit(2)
    t0 = time.time()
    globals()['phase_' + sys.argv[1]](sys.argv[2])
    print('phase %s done in %.1f s' % (sys.argv[1], time.time() - t0))
