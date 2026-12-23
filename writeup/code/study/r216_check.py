#!/usr/bin/env python3
"""Round 216, independent check.  Usage: r216_check.py [scratch dir with psi_grid.npy, E_zero40.npy]

Nothing is imported from r216.py.  Parts:
 A  constants from mpmath (log xi derivatives at 0): sum 1/rho, sum 1/rho^2, sum 1/|rho|^4, K_E
 B  Phi(z) and sum |w|^4 from the formula (mpmath, constants from zeta derivatives) against the zeros
 C  cumulants of a cos(theta); Monte Carlo of the limit law for E (2,000 zeros, 2e5 draws)
 D  psi on the sub-window [1e6, 3e7] from sympy primes; estimators written again; against r216's grid
 E  zero sum by direct matrix evaluation on every 64th grid point, against r216's stored sum
 F  rules RA, RB recomputed from the stored psi grid with this file's estimators; 20,000-zero variant
"""
import sys, os, json, math
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, '..', '..', 'data', 'study')
g = np.loadtxt(os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt'))
scr = sys.argv[1] if len(sys.argv) > 1 else None
nchk = 0


def ok(name, cond, info=''):
    global nchk
    nchk += 1
    print(('ok   ' if cond else 'FAIL ') + name + ('  ' + info if info else ''))
    assert cond, name


# ---------- A
mp.mp.dps = 40
lnxi = lambda s: mp.log(1 - s) + mp.log(-mp.zeta(s)) + mp.loggamma(s / 2 + 1) - s / 2 * mp.log(mp.pi)
s1 = -mp.diff(lnxi, 0, 1)          # sum_all 1/rho
s2 = -mp.diff(lnxi, 0, 2)          # sum_all 1/rho^2
c1 = 2 * s1
S4E = 2 * (c1 + s2)
KE = -3 * S4E / c1 ** 2
eg = mp.euler; g1 = mp.stieltjes(1)
ok('A1 c_1 = 2 + gamma - ln 4pi', abs(c1 - (2 + eg - mp.log(4 * mp.pi))) < 1e-25, '%.12f' % c1)
ok('A2 sigma_2 = 1 + gamma^2 + 2 gamma_1 - pi^2/8', abs(s2 - (1 + eg ** 2 + 2 * g1 - mp.pi ** 2 / 8)) < 1e-25, '%.12f' % s2)
closed = 6 + 2 * eg + 2 * eg ** 2 + 4 * g1 - mp.pi ** 2 / 4 - 2 * mp.log(4 * mp.pi)
ok('A3 sum 1/|rho|^4 closed form', abs(S4E - closed) < 1e-25, '%.12e' % S4E)
z4 = float(2 * np.sum(1 / (0.25 + g ** 2) ** 2))
ok('A4 sum 1/|rho|^4 against 40,000 zeros (tail < 4e-14)', 0 < float(S4E) - z4 < 4e-14, 'zeros %.12e gap %.2e' % (z4, float(S4E) - z4))
ok('A5 K_E = -0.104330', abs(float(KE) + 0.104330) < 5e-7, '%.7f' % KE)
z2 = float(2 * np.sum(1 / (0.25 + g ** 2)))
T = g[-1]
ok('A6 c_1 against zeros + tail (ln(T/2pi)+1)/(pi T)', abs(float(c1) - z2 - (math.log(T / 2 / math.pi) + 1) / (math.pi * T)) < 2e-8)

# ---------- B
mp.mp.dps = 25
nzl = lambda s: -mp.diff(mp.zeta, s) / mp.zeta(s)
eta0 = mp.limit(lambda e: nzl(1 + e) - 1 / e, 0)
eta1 = mp.diff(lambda s: nzl(s) - 1 / (s - 1), mp.mpf(1) + mp.mpf('1e-9'))          # regular part, derivative at 1
c0 = nzl(0); b1 = mp.diff(nzl, 0)
ok('B0 Laurent constants', abs(eta0 + eg) < 1e-12 and abs(eta1 - (eg ** 2 + 2 * g1)) < 1e-6 and abs(c0 + mp.log(2 * mp.pi)) < 1e-15
   and abs(b1 - (eg ** 2 + 2 * g1 - mp.pi ** 2 / 12)) < 1e-12)
eta1 = eg ** 2 + 2 * g1


def lam(n):
    f = [p for p in range(2, n + 1) if n % p == 0][:1]
    p = f[0]
    while n % p == 0:
        n //= p
    return mp.log(p) if n == 1 else mp.mpf(0)


def Phi(z):
    z = mp.mpf(z); L = mp.log(z)
    res1 = z * (L ** 2 / 2 - 2 * L + 3 + eta0 * (L - 2) + eta1)          # residue at s = 1
    res0 = c0 * (L + 2) + b1                                             # residue at s = 0
    triv = mp.nsum(lambda k: z ** (-2 * k) / (2 * k * (2 * k + 1)) ** 2, [1, mp.inf])
    pr = sum(lam(n) * ((1 + z / n) * mp.log(z / n) - 2 * (z / n - 1)) for n in range(2, int(mp.floor(z)) + 1))
    return res1 + res0 - triv - pr


for z in [1, 1.3, 2, 2.7, 3, 5.5, 9, 12.25]:
    pz = float(2 * np.sum((z ** (0.5 + 1j * g) / (0.25 + g ** 2) ** 2).real))
    ok('B1 Phi(%g) against zeros' % z, abs(float(Phi(z)) - pz) < math.sqrt(z) * 4e-14, '%.10e' % Phi(z))


def Dfr(d):
    d = mp.mpf(d); y = 1 + d
    s = sum(lam(n) * (y / n - 1) for n in range(2, int(mp.floor(y)) + 1))
    return mp.log(1 / d) - eg - mp.log(2 * mp.pi) + 2 * mp.log(y) + (2 + d) / d * mp.log(1 + d / 2) - 2 / d * s


def S4(d):
    y = 1 + mp.mpf(d)
    return (y * y + 4 * y + 1) * Phi(1) - 4 * (1 + y) * Phi(y) + 2 * Phi(y * y)


th = json.load(open(os.path.join(D, 'r216_theory.json')))
Ktab = {}
for d in [0.05, 0.1, 0.2, 0.5, 1, 2, 3]:
    y = 1 + d
    w2 = np.abs((y ** (0.5 + 1j * g) - 1) / (0.5 + 1j * g)) ** 2
    z4s = float(2 * (w2 ** 2).sum())
    s4 = S4(d)
    ok('B2 sum |w|^4 at delta = %g against zeros' % d, 0 <= float(s4) - z4s + 1e-15 < (1 + math.sqrt(y)) ** 4 * 2.7e-14, '%.10e' % s4)
    K = float(-3 * s4 / (d * Dfr(d)) ** 2); Ktab[d] = K
    row = [r for r in th['K_table'] if abs(r['delta'] - d) < 1e-12][0]
    ok('B3 K(%g) = %.5f agrees with r216_theory.json' % (d, K), abs(K - row['K_closed']) < 1e-9)
ok('B4 D(1) = 0.187597', abs(float(Dfr(1)) - 0.187597) < 5e-7)
# corners of K: exact slope jump -2 K J / D against a finite difference with step 1e-5
for n in (2, 3):
    d0 = n - 1; st = mp.mpf('1e-5')
    Kf = lambda d: -3 * S4(d) / (d * Dfr(d)) ** 2
    jmp = (Kf(d0 + st) - 2 * Kf(d0) + Kf(d0 - st)) / st
    pred = -2 * Kf(d0) * (-2 * lam(n) / (n * (n - 1))) / Dfr(d0)
    ok('B5 slope jump of K at delta = %d' % d0, abs(jmp - pred) < 2e-4, 'fd %.5f pred %.5f' % (jmp, pred))
# third-derivative jump of sum |w|^4 at sqrt(2) - 1: -16 ln 2 / 2^(3/2); central step 1e-4
st = mp.mpf('1e-4'); d0 = mp.sqrt(2) - 1
d3 = lambda sg: sg * (S4(d0 + 3 * sg * st) - 3 * S4(d0 + 2 * sg * st) + 3 * S4(d0 + sg * st) - S4(d0)) / st ** 3
ok('B6 third-derivative jump at sqrt 2 - 1', abs(d3(1) - d3(-1) + 16 * mp.log(2) / 2 ** 1.5) < 0.01, 'fd %.4f pred %.4f' % (d3(1) - d3(-1), -16 * math.log(2) / 2 ** 1.5))

# ---------- C
rng = np.random.default_rng(7)
t = rng.uniform(0, 2 * math.pi, 10 ** 6); c = 1.7 * np.cos(t)
ok('C1 kappa_4(a cos) = -3 a^4/8', abs(((c ** 4).mean() - 3 * (c ** 2).mean() ** 2) / (-3 * 1.7 ** 4 / 8) - 1) < 0.01)
nz = 2000; a = 2 / np.sqrt(0.25 + g[:nz] ** 2)
Kpred = -(3 / 8) * (a ** 4).sum() / ((a ** 2).sum() / 2) ** 2
X = np.concatenate([(a[None, :] * np.cos(rng.uniform(0, 2 * math.pi, (2000, nz)))).sum(1) for _ in range(100)])
k2 = X.var(); Kmc = ((X - X.mean()) ** 4).mean() / k2 ** 2 - 3; skew = ((X - X.mean()) ** 3).mean() / k2 ** 1.5
ok('C2 Monte Carlo kurtosis of the limit law (2,000 zeros, 2e5 draws)', abs(Kmc - Kpred) < 4 * math.sqrt(24 / X.size),
   'MC %.4f formula %.4f (full K_E %.4f), skew %.4f' % (Kmc, Kpred, float(KE), skew))
ok('C3 Monte Carlo skewness 0', abs(skew) < 4 * math.sqrt(6 / X.size))

# ---------- D, E, F
H = math.log(2) / 1386; U0 = math.log(1e6)
SH = {'M0.1': 191, 'M0.5': 811, 'M1': 1386, 'M2': 2197}


def cum(Y):
    Y = np.asarray(Y, dtype=np.float64); n = Y.size
    m = Y.sum() / n
    k2 = ((Y - m) ** 2).sum() / n; k3 = ((Y - m) ** 3).sum() / n; k4 = ((Y - m) ** 4).sum() / n - 3 * k2 * k2
    return dict(k2=k2, k3=k3, k4=k4, g1=k3 / k2 ** 1.5, g2=k4 / k2 ** 2)


def allstats(E, n):
    out = {'E': cum(E[1:n + 1])}
    for key, k in SH.items():
        out[key] = cum(math.exp(k * H / 2) * E[1 + k:n + 1 + k] - E[1:n + 1])
    return out


import sympy
nsub = int(math.floor(math.log(30) / H))                    # base points with x <= 3e7
xs = np.exp(U0 + H * np.arange(nsub + 2197 + 1))
XM = int(xs[-1]) + 1
pr = np.fromiter(sympy.primerange(2, XM + 1), dtype=np.int64)
ok('D0 pi(5e7) from sympy = 3001134', int(np.searchsorted(pr, 5 * 10 ** 7, 'right')) == 3001134)
vals = [pr.astype(np.float64)]; logs = [np.log(pr.astype(np.longdouble))]
for p in pr[pr <= int(XM ** 0.5) + 1]:
    q = int(p) ** 2
    while q <= XM:
        vals.append(np.array([float(q)])); logs.append(np.array([math.log(int(p))], dtype=np.longdouble)); q *= int(p)
vals = np.concatenate(vals); logs = np.concatenate(logs); o = np.argsort(vals, kind='stable')
cs = np.concatenate(([0.0], np.cumsum(logs[o]))).astype(np.longdouble)
psi_s = cs[np.searchsorted(vals[o], xs, 'right')].astype(np.float64)
ok('D1 psi(1e6) = 999586.597', abs(float(cs[np.searchsorted(vals[o], 1e6, 'right')]) - 999586.597) < 1e-3)
E_s = (psi_s - xs) / np.sqrt(xs)
sub = allstats(E_s, nsub)
print('   sub-window [1e6, 3e7] (sympy): ' + '; '.join('%s g1 %+.4f g2 %+.4f' % (k, v['g1'], v['g2']) for k, v in sub.items()))
if scr and os.path.exists(os.path.join(scr, 'psi_grid.npy')):
    psi = np.load(os.path.join(scr, 'psi_grid.npy'))
    ok('D2 psi grid of r216.py against sympy on the sub-window (relative 1e-12)', np.max(np.abs(psi[:xs.size] - psi_s) / psi_s) < 1e-12,
       'max abs diff %.2e' % np.max(np.abs(psi[:xs.size] - psi_s)))
    x = np.exp(U0 + H * np.arange(psi.size)); E = (psi - x) / np.sqrt(x)
    sub2 = allstats(E, nsub)
    ok('D3 estimators on the sub-window agree to 1e-9', all(abs(sub[k][q] - sub2[k][q]) < 1e-9 for k in sub for q in sub[k]))
    # E: direct matrix zero sum on every 64th point
    Ez = np.load(os.path.join(scr, 'E_zero40.npy'))
    jj = np.arange(0, psi.size, 64); u = U0 + H * jj
    Ed = np.empty(jj.size)
    for i0 in range(0, jj.size, 40):
        uu = u[i0:i0 + 40]
        Ed[i0:i0 + 40] = -2 * (np.exp(1j * np.outer(uu, g)) / (0.5 + 1j * g)).real.sum(1)
    xx = np.exp(u); Ed += (-math.log(2 * math.pi) - 0.5 * np.log1p(-xx ** -2.0)) / np.sqrt(xx)
    ok('E1 zero sum: matrix evaluation against the recurrence of r216.py (1e-9)', np.abs(Ed - Ez[jj]).max() < 1e-9, '%.1e' % np.abs(Ed - Ez[jj]).max())
    ok('E2 rms(E_primes - E_zeros) on these points near sqrt(tail variance) 0.00958', 0.007 < np.sqrt(np.mean((E[jj] - Ez[jj]) ** 2)) < 0.012,
       '%.5f' % np.sqrt(np.mean((E[jj] - Ez[jj]) ** 2)))
    # F: rules from scratch
    zr = json.load(open(os.path.join(D, 'r216_zero.json'))); pj = json.load(open(os.path.join(D, 'r216_primes.json')))
    n = zr['N']; full = allstats(E, n); fz = allstats(Ez, n)
    ok('F0 primes cumulants agree with r216_primes.json', all(abs(full[k][q] - pj['primes'][k][q]) < 1e-10 for k in full for q in full[k]))
    ok('F0b zero-side cumulants agree with r216_zero.json', all(abs(fz[k][q] - zr['pred40'][k][q]) < 1e-10 for k in fz for q in fz[k]))
    allA = True; pcs = []
    for k in full:
        y = {'E': None, 'M0.1': math.exp(191 * H), 'M0.5': math.exp(811 * H), 'M1': 2.0, 'M2': math.exp(2197 * H)}[k]
        if y is None:
            V = float(c1) - z2; lim = float(c1)
        else:
            w2 = np.abs((y ** (0.5 + 1j * g) - 1) / (0.5 + 1j * g)) ** 2
            lim = float((y - 1) * Dfr(y - 1)); V = lim - float(2 * w2.sum())
        Y = Ez[1:n + 1] if y is None else math.sqrt(y) * Ez[1 + SH[k]:n + 1 + SH[k]] - Ez[1:n + 1]
        m2, m4, m6 = (Y ** 2).mean(), (Y ** 4).mean(), (Y ** 6).mean(); rn = math.sqrt(n); sv = math.sqrt(V)
        t2 = 5 * (2 * math.sqrt(m2) * sv + math.sqrt(2) * V) / rn + 1e-9
        t3 = 5 * 3 * math.sqrt(m4) * sv / rn + 1e-9
        t4 = 5 * (4 * math.sqrt(m6) + 12 * m2 ** 1.5) * sv / rn + 1e-9
        ok('F1 tolerances of %s as registered' % k, abs(t2 / zr['tol'][k]['k2'] - 1) < 1e-6 and abs(t3 / zr['tol'][k]['k3'] - 1) < 1e-6 and abs(t4 / zr['tol'][k]['k4'] - 1) < 1e-6)
        d = (full[k]['k2'] - fz[k]['k2'] - V, full[k]['k3'] - fz[k]['k3'], full[k]['k4'] - fz[k]['k4'])
        good = abs(d[0]) <= t2 and abs(d[1]) <= t3 and abs(d[2]) <= t4; allA &= good
        print('   RA %-5s diff/tol  k2 %+.2e/%.2e (%.1f sd)  k3 %+.2e/%.2e (%.1f sd)  k4 %+.2e/%.2e (%.1f sd)  %s'
              % (k, d[0], t2, 5 * d[0] / t2, d[1], t3, 5 * d[1] / t3, d[2], t4, 5 * d[2] / t4, good))
        for q in ('g1', 'g2'):
            pcs.append(100 * np.mean(np.array(zr['null'][k][q]) < full[k][q]))
    ok('F2 RA passes (15 inequalities)', allA)
    ok('F3 RB passes (10 percentiles inside the range of the draws)', all(0 < p < 100 for p in pcs), ' '.join('%.1f' % p for p in pcs))
    # an independent null: 40 draws by shifting the origin (phases gamma * U, U random and far), first 3,000 zeros, direct sums on every 8th point
    rs = np.random.default_rng(11); g3 = g[:3000]; a3 = -2 / (0.5 + 1j * g3)
    j8 = np.arange(0, n + 2197 + 1, 8); st8 = np.exp(1j * g3 * H * 8)
    G2 = []
    for _ in range(40):
        ph = np.exp(1j * g3 * (U0 + rs.uniform(1e3, 1e6))); e = np.empty(j8.size)
        for i in range(j8.size):
            e[i] = (a3 * ph).real.sum(); ph *= st8
        yv = e[:n // 8]; yv = yv - yv.mean(); G2.append((yv ** 4).mean() / (yv ** 2).mean() ** 2 - 3)
    sdn = np.std(zr['null']['E']['g2']); mn = np.mean(zr['null']['E']['g2'])
    ok('F4 shifted-origin null (40 draws, 3,000 zeros) agrees with the FFT null for g2 of E', abs(np.mean(G2) - mn) < 4 * sdn / math.sqrt(40) and 0.6 < np.std(G2) / sdn < 1.5,
       'mean %.3f sd %.3f against %.3f, %.3f' % (np.mean(G2), np.std(G2), mn, sdn))
    # F5 (information): the variance offset k2_primes - k2_zeros - V at other truncations
    xg = np.exp(U0 + H * np.arange(n + 1)); det = (-math.log(2 * math.pi) - 0.5 * np.log1p(-xg ** -2.0)) / np.sqrt(xg)
    for nzz in (10000, 20000):
        gz = g[:nzz]; az = -2 / (0.5 + 1j * gz); stz = np.exp(1j * gz * H); e = np.empty(n + 1)
        for j in range(n + 1):
            if j % 400 == 0:
                ph = np.exp(1j * gz * (U0 + j * H))
            e[j] = (az * ph).real.sum(); ph = ph * stz
        e += det
        V = float(c1) - float(2 * np.sum(1 / (0.25 + gz ** 2)))
        kp = np.var(E[1:n + 1]); kz = np.var(e[1:])
        sd = (2 * math.sqrt(kz * V) + math.sqrt(2) * V) / math.sqrt(n)
        print('   F5 E with %d zeros: V %.3e, mean (E_primes - E_zeros)^2 %.3e, k2_primes - k2_zeros - V = %+.3e (%.1f model sd)'
              % (nzz, V, np.mean((E[1:n + 1] - e[1:]) ** 2), kp - kz - V, (kp - kz - V) / sd))
else:
    print('   (no scratch grid given: parts D2-F skipped)')
print('%d checks passed' % nchk)
