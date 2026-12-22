"""Round 213, independent check of r213.py (registration round213.txt, Validation).
Own primes (sympy.primerange), L(y) by direct summation (no cumulative table), T by its series, the integrals
of R6 by Gauss-Legendre quadrature between consecutive integers, the Fourier transforms of D4 by scipy.quad,
R7 by counting coprime pairs.  Reads r213.json only to compare.  About 2 minutes, < 500 MB."""
import json, math, os
import numpy as np
from sympy import primerange
from scipy.integrate import quad

EG = float(np.euler_gamma); L2PI = math.log(2 * math.pi)
C1 = 2 + EG - math.log(4 * math.pi); A0, B0 = -L2PI, 1 + EG
HERE = os.path.dirname(os.path.abspath(__file__))
REF = json.load(open(os.path.join(HERE, '..', '..', 'data', 'study', 'r213.json')))
OUT = os.path.join(HERE, '..', '..', 'data', 'study', 'r213_check.json')
R = {}; ok = True
def rule(name, cond, **kw):
    global ok
    R[name] = dict(kw, ok=bool(cond)); ok &= bool(cond)
    print(name, 'OK' if cond else 'FAIL', kw)

def table(n):
    ks, ls = [], []
    for p in primerange(2, n + 1):
        q = p; lp = math.log(p)
        while q <= n:
            ks.append(q); ls.append(lp); q *= p
    o = np.argsort(ks)
    return np.array(ks, dtype=np.float64)[o], np.array(ls)[o]

K, LAM = table(2 * 10 ** 7)

def Ldirect(y):
    m = K <= y
    return math.fsum(LAM[m] * (y / K[m] - 1))

def Tser(y):
    if y == 1.0: return 1 - math.log(2)
    nt = int(min(4e6, 40 / math.log(y))) + 5
    j = np.arange(1, nt, dtype=np.float64)
    return float(np.sum(np.exp(-2 * j * math.log(y)) / (2 * j * (2 * j + 1))))

def g(y, A=A0, B=B0):
    return Ldirect(y) - y * math.log(y) + Tser(y) + A + B * y

# ---- code checks, D1, D2 ----
g1 = g(1.0)
D = lambda d: ((2 + d) * g1 - 2 * g(1 + d)) / d
rule('check_g1_D1', abs(g1 - 0.046191) < 1e-6 and abs(D(1.0) - 0.187597) < 1e-6, g1=g1, D1=D(1.0))
d = 1e-5
rule('D2_sieve_constant', abs(D(d) - math.log(1 / d) - (1 - EG - L2PI)) < 1e-3, value=D(d) - math.log(1 / d), target=1 - EG - L2PI)
# D2 as a relation between A and B: for shifted constants the limit moves by dA - dB
Dab = lambda d, A, B: ((2 + d) * g(1.0, A, B) - 2 * g(1 + d, A, B)) / d
rule('D1_D_shift_is_A-B', abs(Dab(0.7, A0 + 0.3, B0 - 0.2) - D(0.7) - 0.5) < 1e-12 and abs(Dab(3.3, A0 + 0.3, B0 - 0.2) - D(3.3) - 0.5) < 1e-12)

# ---- R1 on the full grid by direct sums ----
yG1 = 1e6 * 10 ** (np.arange(2001) / 2000.0)
PG1 = np.array([Ldirect(y) - y * math.log(y) + Tser(y) for y in yG1])
Bhat = -float(np.mean(PG1 / yG1))
rule('R1', abs(Bhat - B0) <= 5e-5 and abs(Bhat - REF['R1']['Bhat']) < 1e-9, Bhat=Bhat, ref=REF['R1']['Bhat'])

# ---- R2 on every 10th point of G2 ----
yG2 = (10 * 10 ** (6 * np.arange(20001) / 20000.0))[::10]
PG2 = np.array([Ldirect(y) - y * math.log(y) + Tser(y) for y in yG2])
lo = np.max((-C1 * np.sqrt(yG2) - PG2 - A0) / yG2); hi = np.min((C1 * np.sqrt(yG2) - PG2 - A0) / yG2)
mx = float(np.max(np.abs(PG2 + A0 + B0 * yG2) / np.sqrt(yG2)))
rule('R2_subgrid', lo <= B0 <= hi and hi - lo <= 3.0e-5 and mx <= C1 and lo <= REF['R2']['B_lo'] + 1e-12 and hi >= REF['R2']['B_hi'] - 1e-12,
     lo_minus_B0=float(lo - B0), hi_minus_B0=float(hi - B0), max_c=mx)

# ---- R3 on the reduced window x <= 2e7 ----
nj = int(math.floor(math.log(1e4) / math.log1p(1e-4) + 1e-9))
xj = 1e4 * (1 + 1e-4) ** np.arange(nj + 1); xj = xj[xj <= 2e7]
cs = np.concatenate([[0.0], np.cumsum(LAM)])
psi = cs[np.searchsorted(K, xj, side='right')]
c1r = float(np.mean((psi - xj) ** 2 / xj))
rule('R3_reduced', abs(c1r - REF['R3']['c1hat_x<=2e7']) < 1e-9 and len(xj) == REF['R3']['points_x<=2e7'], c1_reduced=c1r, ref=REF['R3']['c1hat_x<=2e7'])

# ---- R4: own g on the grid (python cumulative sums), Simpson instead of trapezoid ----
V = math.log(1e7); dv = 1e-3
v = np.arange(0, V + dv / 2, dv); v = v[v <= V]
if len(v) % 2 == 0: v = v[:-1]
y = np.exp(v); y[0] = 1.0
s1 = np.concatenate([[0.0], np.cumsum(LAM / K)]); s0 = cs
i = np.searchsorted(K, y, side='right')
Tv = np.array([Tser(t) for t in y])
c = (y * s1[i] - s0[i] - y * np.log(y) + Tv + A0 + B0 * y) * np.exp(-v / 2)
# spot check of the cumulative route against direct sums
spot = max(abs((y[q] * s1[i[q]] - s0[i[q]]) - Ldirect(y[q])) for q in (1, 500, 5000, 12000, 16000))
w = np.exp(-v * v / 18)
sw = np.ones(len(v)); sw[1:-1:2] = 4; sw[2:-1:2] = 2
def S(f, t): return 2 * dv / 3 * float(np.sum(sw * f * w * np.cos(t * v)))
hM = -(v + 2) * np.exp(-v / 2)
St = [S(c, t) for t in range(11)]; Sn = [S(c + hM, t) for t in range(11)]
rule('R4', max(abs(s) for s in St) <= 1e-4 and max(Sn) <= -5e-5 and spot < 1e-6
     and max(abs(a - b) for a, b in zip(Sn, REF['R4']['S_noM'])) < 1e-5,
     max_abs_S_true=max(abs(s) for s in St), S_noM_0=Sn[0], S_noM_10=Sn[10], spot=spot)

# ---- D4: Fourier transforms by quad ----
def FT(h, t): return 2 * quad(lambda u: h(u) * math.cos(t * u), 0, 80, limit=400)[0]
dev = 0.0
for t in (0.0, 1.0, 2.0, 5.0):
    dev = max(dev, abs(FT(lambda u: -(u + 2) * math.exp(-u / 2), t) + 1 / (0.25 + t * t) ** 2))
    for b, al in ((0.0, 2.5), (3.0, 1.0), (1.7, 1.4)):
        pred = ((b - 1) * (0.5 - 2 * t * t) + al * (0.25 + t * t)) / (0.25 + t * t) ** 2
        dev = max(dev, abs(FT(lambda u: ((b - 1) * u + al) * math.exp(-u / 2), t) - pred))
rule('D4_FT_formula', dev < 1e-7, max_dev=dev)

# ---- R6: Z(N, y) with the integral by Gauss-Legendre between consecutive integers ----
I0 = 3 + EG + EG ** 2 + 2 * (-0.0728158454836767) - math.log(4 * math.pi) - math.pi ** 2 / 8
def gvec(u):
    ii = np.searchsorted(K, u, side='right')
    T = np.where(u > 50, 1 / (6 * u ** 2) + 1 / (20 * u ** 4), 0.0)
    m = u <= 50
    um = np.where(m, u, 2.0)
    T = np.where(m, -0.5 * np.log1p(-um ** -2.0) - um * np.arctanh(1 / um) + 1, T)
    return u * s1[ii] - s0[ii] - u * np.log(u) + T + A0 + B0 * u
xg, wg = np.polynomial.legendre.leggauss(10)
def int_g(W):
    tot = quad(lambda u: g(u) / u, 1, 2, limit=200)[0]         # the (d/2) ln d point at u = 1
    edges = np.concatenate([np.arange(2, math.floor(W) + 1, dtype=np.float64), [W]])
    a, b = edges[:-1], edges[1:]
    u = 0.5 * (a + b)[:, None] + 0.5 * (b - a)[:, None] * xg[None, :] * (1 - 1e-15)
    tot += float(np.sum(0.5 * (b - a)[:, None] * wg[None, :] * gvec(u) / u))
    return tot
zs = {}
for yy in (1.0, 3.7):
    N = 10 ** 4
    n = np.arange(1, N + 1, dtype=np.float64)
    gv = gvec(n * yy); gv[0] = g(yy)
    intpart = int_g(N * yy)
    zs[str(yy)] = float(np.sum(gv / n)) - gv[-1] / (2 * N) - I0 - intpart
rule('R6_N1e4', all(abs(zs[k] - REF['R6']['y=%g' % float(k)]['Z_10000']) < 2e-6 for k in zs), Z=zs,
     ref=[REF['R6']['y=1']['Z_10000'], REF['R6']['y=3.7']['Z_10000']])
# I_0 is tested by Z -> 0: with I_0 = 0 the limit would be 3.7e-5
z5 = [REF['R6'][k]['Z_100000'] for k in ('y=1', 'y=1.5', 'y=2', 'y=3.7')]
rule('I0_seen', max(abs(z) for z in z5) < I0 / 10, max_Z_1e5=max(abs(z) for z in z5), I0=I0)

# ---- R7: neutrality over the period by counting coprime pairs ----
mx7 = 0.0
for ps in ((2, 3, 5), (2, 3, 5, 7), (2, 3, 5, 7, 11)):
    P = int(np.prod(ps)); n = np.arange(P)
    cop = np.ones(P, dtype=bool)
    for p in ps: cop &= n % p != 0
    dens = cop.mean()
    for k in (2, 3, 4, 5, 6, 7, 9, 10):
        tot = 0.0
        kn = (k * n) % P
        for j in range(P):
            tot += np.count_nonzero(cop & cop[(kn + j) % P]) / P / dens ** 2 - 1
        mx7 = max(mx7, abs(tot))
rule('R7_period_sum', mx7 < 1e-9, max_abs=mx7)

R['all_ok'] = bool(ok)
json.dump(R, open(OUT, 'w'), indent=1)
print('ALL OK' if ok else 'FAILURES')
