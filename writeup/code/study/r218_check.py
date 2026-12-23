#!/usr/bin/env python3
"""Round 218, independent check.  Usage: r218_check.py <scratch dir with psi_[ABCD].npy, Z_[ABCD].npy>

Nothing is imported from r218.py.  Parts:
 A  c_1 and sum 1/|rho|^4 from mpmath (log xi at 0) and from the 100,000 zeros; the zero list
 B  g(y) written again (mpmath) against the zeros; exact tail masses V_N for E and the M's
 C  the tail two-point function C_N(m h) by direct summation, all lags (N = 100,000), against r218's values
 D  psi from sympy primes on [1e6, 3e7] for the four grids against the sieve
 E  zero sums by direct matrix evaluation on every 97th point of each grid
 F  every d_N with estimators written again; Delta_N; the exact sd of all 24 rows by direct correlation (no FFT)
 G  the variance formula against a random-phase Monte Carlo where the omitted zeros are known (kept 3,000, band to 23,000)
 H  rules R1-R4 recomputed; exploratory split of mean R^2 - V
"""
import sys, os, json, math
import numpy as np
import mpmath as mp
import time
T0 = time.time()

if len(sys.argv) != 2:
    print('usage: r218_check.py <scratch dir>')
    sys.exit(2)
scr = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, '..', '..', 'data', 'study')
g = np.loadtxt(os.path.join(HERE, '..', '..', 'data', 'riemann', 'odlyzko_zeros1.txt'))
gf = np.loadtxt(os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt'))
zj = json.load(open(os.path.join(D, 'r218_zero.json')))
pj = json.load(open(os.path.join(D, 'r218_primes.json')))
fails = []
nchk = 0


def ok(name, cond, info=''):
    global nchk
    nchk += 1
    print(('PASS ' if cond else 'FAIL ') + name + ('  ' + info if info else ''))
    if not cond:
        fails.append(name)


# ---------- A
mp.mp.dps = 40
lnxi = lambda s: mp.log(1 - s) + mp.log(-mp.zeta(s)) + mp.loggamma(s / 2 + 1) - s / 2 * mp.log(mp.pi)
s1 = -mp.diff(lnxi, 0, 1); s2 = -mp.diff(lnxi, 0, 2)
c1 = float(2 * s1); S4 = float(2 * (2 * s1 + s2))
ok('A1 c_1 = 0.0461914', abs(c1 - 0.0461914179) < 5e-11, '%.10f' % c1)
ok('A2 sum_all 1/|rho|^4 = 7.420127288e-5 (the constant is quoted to 10 digits: 1e-14)', abs(S4 - 7.420127288e-5) < 1e-14, '%.12e' % S4)
z4 = float(2 * np.sum(1 / (0.25 + g ** 2) ** 2))
ok('A3 the same from 100,000 zeros (tail < 1e-14)', 0 < S4 - z4 < 1e-14, 'gap %.2e' % (S4 - z4))
ok('A4 Odlyzko list against the flint list (first 40,000, 1e-8)', np.abs(g[:40000] - gf).max() < 1e-8, '%.2e' % np.abs(g[:40000] - gf).max())
T = g[-1]; Nsm = T / (2 * math.pi) * math.log(T / (2 * math.pi * math.e)) + 7 / 8
ok('A5 zero count: 100,000 zeros, smooth N(T) within 1.5', g.size == 100000 and abs(Nsm - 100000) < 1.5 and np.all(np.diff(g) > 0), '%.2f' % Nsm)
NS = [5000, 10000, 20000, 40000, 100000]
VE = {n: c1 - float(2 * np.sum(1 / (0.25 + g[:n] ** 2))) for n in NS}
for n in NS:
    Tn = g[n - 1]
    ok('A6 exact tail mass at N = %d against the integral (ln(T/2pi)+1)/(pi T), 1e-7 absolute' % n,
       abs(VE[n] - (math.log(Tn / 2 / math.pi) + 1) / (math.pi * Tn)) < 1e-7, 'V = %.6e' % VE[n])

# ---------- B
mp.mp.dps = 30


def lam(n):
    p = [q for q in range(2, n + 1) if n % q == 0][0]
    while n % p == 0:
        n //= p
    return mp.log(p) if n == 1 else mp.mpf(0)


def cy_mp(y):
    y = mp.mpf(y)
    Gy = sum(lam(n) * (y / n - 1) for n in range(2, int(mp.floor(y)) + 1)) - y * mp.log(y) + (1 + mp.euler) * y
    triv = mp.nsum(lambda j: y ** (-2 * j) / (2 * j * (2 * j + 1)), [1, mp.inf])
    return (Gy - mp.log(2 * mp.pi) + triv) / mp.sqrt(y)


ok('B1 c_y(1) = c_1', abs(float(cy_mp(1)) - c1) < 1e-12)
for y in (1.5, 7.3, 31.5, 100.0):
    zs = float(2 * np.sum(np.cos(g * math.log(y)) / (0.25 + g ** 2)))
    ok('B2 g(y)/sqrt y against the zeros at y = %g (1e-8)' % y, abs(float(cy_mp(y)) - zs) < 1e-8, '%.10f diff %+.1e' % (cy_mp(y), float(cy_mp(y)) - zs))
# at a prime power n the curve has a corner (slope jump Lambda(n)/sqrt n in ln y), so the omitted zeros leave -Lambda(n)/(sqrt(n) pi T) there
for n_ in (2, 3, 31):
    zs = float(2 * np.sum(np.cos(g * math.log(n_)) / (0.25 + g ** 2)))
    pred = -float(lam(n_)) / (math.sqrt(n_) * math.pi * g[-1])
    ok('B4 tail two-point function at the prime-power lag ln %d: C = -Lambda(n)/(sqrt(n) pi T) (5e-8)' % n_, abs(float(cy_mp(n_)) - zs - pred) < 5e-8,
       'C %.4e predicted %.4e' % (float(cy_mp(n_)) - zs, pred))
H1 = math.log(2) / 1386; H2 = math.log(2) / 1000; U0 = math.log(1e6)
GRD = {'A': (H1, 0.0, [191, 811, 1386, 2197]), 'B': (H2, 0.0, [138, 585, 1000, 1585]), 'C': (H1, 0.5, [191, 811, 1386, 2197]), 'D': (H2, 0.5, [138, 585, 1000, 1585])}
ST = ['E', 'M0.1', 'M0.5', 'M1', 'M2']
Vown = {}
for gn, (h, off, ks) in GRD.items():
    for s, k in zip(ST[1:], ks):
        y = math.exp(k * h)
        lim = (1 + y) * c1 - 2 * math.sqrt(y) * float(cy_mp(y))
        for n in NS:
            gg = g[:n]
            Vown[(gn, s, n)] = lim - float(2 * np.sum((1 + y - 2 * math.sqrt(y) * np.cos(gg * k * h)) / (0.25 + gg ** 2)))
    for n in NS:
        Vown[(gn, 'E', n)] = VE[n]
dv = max(abs(Vown[(gn, s, n)] - zj['rows_data']['%s W1 %s' % (gn, s)]['per_N'][str(n)]['V']) for gn in GRD for s in ST for n in NS)
ok('B3 exact tail masses of all statistics, grids and N agree with r218_zero.json (1e-11)', dv < 1e-11, '%.1e' % dv)

# ---------- C: C_N(m h) for N = 100,000 at all lags, direct
la = np.zeros(40001); sv = np.ones(40001, dtype=bool)
for p in range(2, 40001):
    if sv[p]:
        sv[2 * p::p] = False
        q = p
        while q <= 40000:
            la[q] = math.log(p); q *= p


def cy_np(v):
    y = np.exp(v); out = np.empty(v.size)
    idx = np.arange(1, 40001)
    cps = np.concatenate(([0.0], np.cumsum(la[1:]))); cA = np.concatenate(([0.0], np.cumsum(la[1:] / idx)))
    n = np.floor(y).astype(int)
    Gy = y * cA[n] - cps[n] - y * v + (1 + float(mp.euler)) * y
    t = 1 / y
    triv = np.full(v.size, 1 - math.log(2)); m = t < 1
    triv[m] = -0.5 * np.log((1 - t[m]) * (1 + t[m])) + 1 - 0.5 * np.log((1 + t[m]) / (1 - t[m])) / t[m]
    out = (Gy - math.log(2 * math.pi) + triv) / np.sqrt(y)
    return out


w = 2 / (0.25 + g ** 2)
Cdir = {}
for tag, h, n in (('h1', H1, 20614), ('h2', H2, 14873)):
    lags = np.arange(n); kept = np.empty(n)
    for i0 in range(0, n, 64):
        kept[i0:i0 + 64] = np.cos(np.outer(lags[i0:i0 + 64] * h, g)) @ w
    c = cy_np(lags * h) - kept; c[0] = c1 - kept[0]
    Cdir[tag] = c
    ref = zj['C_lags'][tag]['100000']
    dm = max(abs(c[int(m)] - v) for m, v in ref.items())
    ok('C1 C_100000(m h) by direct summation against r218 at the stored lags, lattice %s (1e-10)' % tag, dm < 1e-10, '%.1e; C(0) = %.6e' % (dm, c[0]))
    Cm = np.load(os.path.join(scr, 'C_%s.npy' % tag))[4]
    ok('C2 the same at all %d lags (1e-10)' % n, np.abs(Cm[:n] - c).max() < 1e-10, '%.1e' % np.abs(Cm[:n] - c).max())
    ok('C3 the tail is nearly white on the lattice: max |C(m)/C(0)|, m >= 1, below 0.06', np.abs(c[1:]).max() / c[0] < 0.06, '%.4f' % (np.abs(c[1:]).max() / c[0]))

# ---------- D: psi from sympy on the sub-window
import sympy
XM = int(9.05e7)
pr = np.fromiter(sympy.primerange(2, XM + 1), dtype=np.int64)
ok('D0 pi(5e7) from sympy = 3001134', int(np.searchsorted(pr, 5 * 10 ** 7, 'right')) == 3001134)
vals = [pr.astype(np.float64)]; logs = [np.log(pr.astype(np.longdouble))]
for p in pr[pr <= int(XM ** 0.5) + 1]:
    q = int(p) ** 2
    while q <= XM:
        vals.append(np.array([float(q)])); logs.append(np.array([math.log(int(p))], dtype=np.longdouble)); q *= int(p)
vals = np.concatenate(vals); logs = np.concatenate(logs); o = np.argsort(vals, kind='stable')
cs = np.concatenate(([0.0], np.cumsum(logs[o]))).astype(np.longdouble); vs = vals[o]
ok('D1 psi(1e6) = 999586.597', abs(float(cs[np.searchsorted(vs, 1e6, 'right')]) - 999586.597) < 1e-3)
sc = json.load(open(os.path.join(scr, 'sieve_checks.json')))
ok('D2 sieve pass: pi(1e9) = 50847534 and grid A identical to round 216', sc['pi_1e9'] == 50847534 and sc['gridA_identical_to_r216'] is True)
PSI = {}; UG = {}
for gn, (h, off, ks) in GRD.items():
    PSI[gn] = np.load(os.path.join(scr, 'psi_%s.npy' % gn))
    UG[gn] = U0 + (np.arange(PSI[gn].size) + off) * h
    x = np.exp(UG[gn]); m = x <= 9.0e7
    ps = cs[np.searchsorted(vs, x[m], 'right')].astype(np.float64)
    ok('D3 psi grid %s against sympy on x <= 9e7 (%d points, relative 1e-12)' % (gn, int(m.sum())), np.max(np.abs(PSI[gn][m] - ps) / ps) < 1e-12, 'max abs %.1e' % np.max(np.abs(PSI[gn][m] - ps)))
del pr, vals, logs, cs, vs

# ---------- E: zero sums, direct
ZS = {}
for gn in GRD:
    ZS[gn] = np.load(os.path.join(scr, 'Z_%s.npy' % gn))
    jj = np.arange(0, UG[gn].size, 97); u = UG[gn][jj]; xx = np.exp(u)
    det = (-math.log(2 * math.pi) - 0.5 * np.log1p(-xx ** -2.0)) / np.sqrt(xx)
    e40 = np.empty(jj.size); e100 = np.empty(jj.size)
    for i0 in range(0, jj.size, 32):
        M = (np.exp(1j * np.outer(u[i0:i0 + 32], g)) / (0.5 + 1j * g)).real
        e100[i0:i0 + 32] = -2 * M.sum(1); e40[i0:i0 + 32] = -2 * M[:, :40000].sum(1)
    d1 = np.abs(e100 + det - ZS[gn][4][jj]).max(); d2 = np.abs(e40 + det - ZS[gn][3][jj]).max()
    ok('E1 zero sum on grid %s, every 97th point, N = 40,000 and 100,000 (1e-9)' % gn, max(d1, d2) < 1e-9, '%.1e %.1e' % (d2, d1))

# ---------- F: estimators again
def var(Y):
    Y = np.asarray(Y, dtype=np.float64)
    return float(((Y - Y.sum() / Y.size) ** 2).sum() / Y.size)


def rows_of(gn):
    h, off, ks = GRD[gn]
    N = int(math.floor(math.log(1e4) / h + 1e-9)); i0 = 1 if off == 0 else 0
    out = [('W1', s, k, i0, i0 + N) for s, k in zip(ST, [0] + ks)]
    out.append(('W2', 'E', 0, i0 + N, i0 + N + ks[-1]))
    return out


def stat(F, k, a, b, h):
    return F[a:b] if k == 0 else math.exp(k * h / 2) * F[a + k:b + k] - F[a:b]


own = {}; maxd = 0.0; maxD = 0.0; avecs = {}
for gn, (h, off, ks) in GRD.items():
    x = np.exp(UG[gn]); E = (PSI[gn] - x) / np.sqrt(x)
    for (w_, s, k, a, b) in rows_of(gn):
        key = '%s %s %s' % (gn, w_, s); Yp = stat(E, k, a, b, h); own[key] = {}
        for i, n in enumerate(NS):
            Yz = stat(ZS[gn][i], k, a, b, h)
            own[key][n] = dict(d=var(Yp) - var(Yz) - Vown[(gn, s, n)], k2z=var(Yz), mR2=float(((Yp - Yz) ** 2).mean()))
            maxd = max(maxd, abs(own[key][n]['d'] - pj['rows'][key]['per_N'][str(n)]['d']))
        for n in NS:
            Dl = (own[key][100000]['k2z'] - own[key][n]['k2z']) - (Vown[(gn, s, n)] - Vown[(gn, s, 100000)])
            own[key][n]['Delta'] = Dl
            maxD = max(maxD, abs(Dl - zj['rows_data'][key]['per_N'][str(n)]['Delta']))
        Yz = stat(ZS[gn][4], k, a, b, h); yt = Yz - Yz.mean(); av = np.zeros(E.size)
        if k == 0:
            av[a:b] = 2 * yt / (b - a)
        else:
            av[a:b] -= 2 * yt / (b - a); av[a + k:b + k] += 2 * math.exp(k * h / 2) * yt / (b - a)
        avecs[key] = av
ok('F1 all 120 values d_N agree with r218_primes.json (1e-10)', maxd < 1e-10, '%.1e' % maxd)
ok('F2 all Delta_N agree with the registered zero-side values (1e-10)', maxD < 1e-10, '%.1e' % maxD)
ok('F3 known rows: d_40000 on grid A, W1 = round 216 (-6.5108e-5, -1.16112e-4, -1.03382e-4, -3.10457e-4, -2.99841e-4) to 1e-7',
   all(abs(own['A W1 ' + s][40000]['d'] - v) < 1e-7 for s, v in zip(ST, [-6.510763592897095e-05, -0.00011611191092045225, -0.0001033823282074603, -0.00031045729848658277, -0.00029984064058607984])))
rows = zj['rows']; Sig = np.array(zj['Sigma']); Cor = np.array(zj['Corr'])
sd_own = np.empty(len(rows)); rel = 0.0
for i, key in enumerate(rows):
    gn = key[0]; C = Cdir['h1' if GRD[gn][0] == H1 else 'h2']; a = avecs[key]; n = a.size
    r = np.correlate(a, a, 'full')[n - 1:]                 # r(m) = sum a_i a_{i+m}, m >= 0
    vlin = C[0] * r[0] + 2 * float(np.dot(C[1:n], r[1:]))
    sd_own[i] = math.sqrt(vlin)
    vl = zj['rows_data'][key]['per_N']['100000']['var_lin']
    rel = max(rel, abs(vlin - vl) / vl)
ok('F4 a^T C a of the 24 rows by direct correlation with the directly summed C against r218 (relative 1e-8; none can be zero: all > 4e-10)', rel < 1e-8, '%.1e' % rel)
quad = max(1 - sd_own[i] / math.sqrt(Sig[i, i]) for i in range(len(rows)))
ok('F5 the Gaussian term Var(mean R^2) changes no sd by more than 2 %', 0 <= quad < 0.02, '%.4f' % quad)
# one off-diagonal block element, direct
a = avecs['A W1 E']; b = avecs['A W1 M1']; n = a.size; C = Cdir['h1']
rp = np.correlate(b, a, 'full')            # index n-1+m: sum_i b_{i+m} a_i
cab = C[0] * rp[n - 1] + float(np.dot(C[1:n], rp[n:] + rp[n - 2::-1]))
ok('F6 covariance of E and M1 on grid A by direct correlation (linear part within 2 % of Sigma)', abs(cab / Sig[rows.index('A W1 E'), rows.index('A W1 M1')] - 1) < 0.02,
   'corr %.3f' % (cab / (sd_own[rows.index('A W1 E')] * sd_own[rows.index('A W1 M1')])))

# ---------- G: variance formula against Monte Carlo with a known band
h = H1; u = UG['A']; a0, b0 = 1, 1 + 18416; J = b0 - a0; ub = u[a0:b0]
gk = g[:3000]; gb = g[3000:23000]
Zk = np.zeros(J)
for i0 in range(0, J, 512):
    Zk[i0:i0 + 512] = -2 * ((np.exp(1j * np.outer(ub[i0:i0 + 512], gk)) / (0.5 + 1j * gk)).real).sum(1)
at = 2 * (Zk - Zk.mean()) / J
ah = np.empty(gb.size, dtype=complex)
for i0 in range(0, gb.size, 400):
    ah[i0:i0 + 400] = np.exp(1j * np.outer(gb[i0:i0 + 400], ub)) @ at
var_f = float(np.sum(2 * np.abs(ah) ** 2 / (0.25 + gb ** 2)))
Vb = float(2 * np.sum(1 / (0.25 + gb ** 2)))
true_lin = float(-2 * np.sum((ah / (0.5 + 1j * gb)).real))          # 2 cov(Z_3000, band) with the true phases
rng = np.random.default_rng(2181); LF = 1 << 20
bins = np.rint(gb * h * LF / (2 * math.pi)).astype(np.int64) % LF
amp = -2.0 / (0.5 + 1j * gb)
draws = []
for _ in range(300):
    ph = amp * np.exp(1j * rng.uniform(0, 2 * math.pi, gb.size))
    A = np.bincount(bins, weights=ph.real, minlength=LF) + 1j * np.bincount(bins, weights=ph.imag, minlength=LF)
    B = (np.fft.ifft(A)[:J] * LF).real
    draws.append(float(np.dot(at, B)))
sdm = float(np.std(draws))
ok('G1 sd of the cross term, formula against 300 random-phase draws (kept 3,000, band 3,001..23,000; within 15 %)', abs(sdm / math.sqrt(var_f) - 1) < 0.15,
   'formula %.3e MC %.3e; white %.3e; true phases give %+.3e (%+.2f sd)' % (math.sqrt(var_f), sdm, math.sqrt(Vb * float(np.dot(at, at))), true_lin, true_lin / math.sqrt(var_f)))
ok('G2 mean of the cross term over the draws is zero (4 se)', abs(np.mean(draws)) < 4 * sdm / math.sqrt(300), '%+.2e' % np.mean(draws))
# share of the variance from band zeros within 1000 of a multiple of 2 pi/h
Om = 2 * math.pi / h; near = np.abs(gb - Om * np.rint(gb / Om)) <= 1000
share = float(np.sum(2 * np.abs(ah[near]) ** 2 / (0.25 + gb[near] ** 2))) / var_f; mass = float(2 * np.sum(1 / (0.25 + gb[near] ** 2))) / Vb
ok('G3 aliasing: the band zeros within 1000 of 2 pi/h = 12563.7 carry more than half of the variance', share > 0.5, 'variance share %.3f with %.3f of the tail mass (%d of %d zeros)' % (share, mass, int(near.sum()), gb.size))

# ---------- H: rules
m0 = np.array([zj['rows_data'][k]['per_N']['100000']['m0'] for k in rows])
sdr = np.sqrt(np.diag(Sig))
zz = np.array([(own[k][100000]['d'] + m0[i]) / sdr[i] for i, k in enumerate(rows)])
ident = max(abs((own[k][n]['d'] - own[k][n]['Delta']) - own[k][100000]['d']) for k in rows for n in NS)
dz = max(abs(zz[i] - pj['z'][k]) for i, k in enumerate(rows))
ok('H0 z of the 24 rows agree with r218_primes.json (1e-6)', dz < 1e-6)
R1 = ident <= 1e-9
known = np.array([k.startswith('A W1') for k in rows]); blind = ~known
chi_all = float(zz @ np.linalg.solve(Cor, zz)); chi_b = float(zz[blind] @ np.linalg.solve(Cor[np.ix_(blind, blind)], zz[blind]))
nout = int((np.abs(zz) > 2).sum())
eb = [rows.index(k) for k in ('B W1 E', 'C W1 E', 'D W1 E')]
zbar = float(zz[eb].mean()); zsd = math.sqrt(float(np.ones(3) @ Cor[np.ix_(eb, eb)] @ np.ones(3))) / 3
R2 = nout == 0 and chi_all <= 36.415
R3 = chi_b <= 30.144 and abs(zbar) <= 2 * zsd
r4 = [own['%s W1 E' % gn][100000]['mR2'] - VE[100000] for gn in 'ABCD']
R4 = all(abs(v) <= 2.5e-6 for v in r4)
print('     rule R1 (identity, own numbers): max %.1e  %s' % (ident, 'pass' if R1 else 'fail'))
print('     rule R2: %d of 24 outside 2 sd (%s), chi2 = %.2f (limit 36.415)  %s' % (nout, ', '.join('%s %+.2f' % (rows[i], zz[i]) for i in np.nonzero(np.abs(zz) > 2)[0]), chi_all, 'pass' if R2 else 'fail'))
print('     rule R3: blind chi2 = %.2f (limit 30.144), mean z of E W1 on B, C, D = %+.3f (sd %.3f)  %s' % (chi_b, zbar, zsd, 'pass' if R3 else 'fail'))
print('     rule R4: mean R^2 - V = %s  %s' % (' '.join('%+.2e' % v for v in r4), 'pass' if R4 else 'fail'))
rr = pj['rules']
ok('H1 rule outcomes R1-R4 agree with r218_primes.json', (R1, R2, R3, R4) == (rr['R1'], rr['R2'], rr['R3'], rr['R4']) and abs(chi_all - rr['chi2_all']) < 1e-6 and abs(chi_b - rr['chi2_blind']) < 1e-6)
# with this file's own sd (linear part only) the count outside 2 sd
zo = np.array([(own[k][100000]['d'] + m0[i]) / sd_own[i] for i, k in enumerate(rows)])
print('     with the directly computed sd (linear part): outside 2 sd: %s' % ', '.join('%s %+.2f' % (rows[i], zo[i]) for i in np.nonzero(np.abs(zo) > 2)[0]))
# grid dependence at N = 40,000 (E, W1)
print('     d_40000 (E, W1): ' + '  '.join('%s %+.3e (predicted %+.3e)' % (gn, own['%s W1 E' % gn][40000]['d'], own['%s W1 E' % gn][40000]['Delta']) for gn in 'ABCD'))
ok('H2 no grid-independent negative offset: d_40000 (E, W1) on B, C, D each above -6.5e-5 + 2 sd', all(own['%s W1 E' % gn][40000]['d'] > -6.5e-5 + 2 * sdr[rows.index('%s W1 E' % gn)] for gn in 'BCD'))
# exploratory (not registered): mean R^2 - V by quarter of W1, N = 100,000, the four grids pooled
qs = []
for q in range(4):
    v = []
    for gn, (h_, off, ks) in GRD.items():
        x = np.exp(UG[gn]); E = (PSI[gn] - x) / np.sqrt(x); N = int(math.floor(math.log(1e4) / h_ + 1e-9)); i0 = 1 if off == 0 else 0
        R = (E - ZS[gn][4])[i0:i0 + N]; v.append(float((R[q * N // 4:(q + 1) * N // 4] ** 2).mean()) - VE[100000])
    qs.append(np.mean(v))
print('     exploratory: mean R^2 - V (N = 100,000, four grids pooled) by quarter of ln x in [1e6, 1e10]: ' + ' '.join('%+.2e' % v for v in qs) + '  (V = %.3e)' % VE[100000])
print('%d checks, %d failed, %.0f s' % (nchk, len(fails), time.time() - T0))
if fails:
    print('FAIL: ' + '; '.join(fails))
    sys.exit(1)
print('PASS')
