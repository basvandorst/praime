#!/usr/bin/env python3
"""Round 207: iterate the duality (registered in writeup/data/study/preregister/round207.txt).

Tests: R1 rigidity of the density-matched image of the zeros; R2 convergence of the fluctuation sum at
Re s = 0.3, 0.5; controls C1 Poisson, C2 lattice, C3 CUE; R3 additive dual of the zeros = primes;
R4 naive Euler product over the zeros near s = 0; K1-K3 balance of Kulikov's bound; E1 exploratory.
Run: (ulimit -v 800000; timeout 1200 nice python3 writeup/code/study/r207.py)
Output: writeup/data/study/r207.json
"""
import json, math, os, sys, time
import numpy as np
from scipy.special import loggamma
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ZEROS = os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt')
OUT = os.path.join(HERE, '..', '..', 'data', 'study', 'r207.json')
t0 = time.time()
g = np.loadtxt(ZEROS)
assert len(g) == 40000 and np.all(np.diff(g) > 0)
PI = math.pi

# ---------- smooth counting function and unfolding
def theta(T):
    T = np.asarray(T, dtype=float)
    return loggamma(0.25 + 0.5j * T).imag - 0.5 * T * math.log(PI)

def Ns(T):
    return theta(T) / PI + 1.0

xz = Ns(g)                                   # unfolded zeros
n = np.arange(1, len(g) + 1)

# ---------- Riemann's R in u = ln x (Gram series) and its inverse
MT = 120
COEF = np.array([1.0 / (m * float(mp.factorial(m)) * float(mp.zeta(m + 1))) for m in range(1, MT + 1)])
DCOEF = COEF * np.arange(1, MT + 1)          # dR/du = sum DCOEF[m-1] u^(m-1)

def G(u):
    u = np.asarray(u, dtype=float); acc = np.zeros_like(u)
    for c in COEF[::-1]:
        acc = (acc + c) * u
    return 1.0 + acc

def dG(u):
    u = np.asarray(u, dtype=float); acc = np.zeros_like(u)
    for c in DCOEF[::-1]:
        acc = acc * u + c
    return acc

def Rinv_u(y):
    """u with R(e^u) = y, y >= 1: Newton from above (G increasing and convex in u)."""
    y = np.asarray(y, dtype=float)
    u = np.log(2.0 + 2.0 * y * np.log(y + 1.0))
    for _ in range(80):
        d = (G(u) - y) / dG(u)
        u = u - d
        if np.max(np.abs(d)) < 1e-13:
            break
    return np.maximum(u, 0.0)

GLx, GLw = np.polynomial.legendre.leggauss(48)

def smooth_integral(Y, s):
    """int_0^Y (R^{-1}(y+1))^(-s) dy, Gauss-Legendre on geometric panels in y."""
    edges = [0.0, 0.25]
    while edges[-1] < Y:
        edges.append(min(Y, edges[-1] * 1.5))
    tot = 0j
    for a, b in zip(edges[:-1], edges[1:]):
        y = 0.5 * (b - a) * GLx + 0.5 * (a + b)
        tot += 0.5 * (b - a) * np.sum(GLw * np.exp(-s * Rinv_u(y + 1.0)))
    return tot

SV = [complex(sig, t) for sig in (0.3, 0.5) for t in (0.0, 1.0, 5.0, 14.134725)]
_cache = {}
def fluct(x, Ys, svals):
    """T_Y(s) for the sorted unit-density point set x."""
    u = Rinv_u(x + 1.0)
    res = {}
    for s in svals:
        terms = np.exp(-s * u)
        cs = np.concatenate([[0], np.cumsum(terms)])
        for Y in Ys:
            k = int(np.searchsorted(x, Y, side='right'))
            if (Y, s) not in _cache:
                _cache[(Y, s)] = smooth_integral(Y, s)
            res[(Y, s)] = cs[k] - _cache[(Y, s)]
    return res

def supdev(x):
    k = np.arange(1, len(x) + 1)
    return float(max(np.max(np.abs(k - x)), np.max(np.abs(k - 1 - x))))

res = {}
# ---------- R1
supS = supdev(xz)
ygrid = 0.005 + 0.01 * np.arange(int(39990 / 0.01))
dev = np.searchsorted(xz, ygrid, side='right') - ygrid
rmsS = float(np.sqrt(np.mean(dev ** 2))); meanS = float(np.mean(dev))
del dev, ygrid
uz = Rinv_u(xz + 1.0)
pmax = float(np.exp(uz[-1]))
res['R1'] = dict(supS=supS, rmsS=rmsS, meanS=meanS, p_first=float(np.exp(uz[0])), p_last=pmax,
                 sup_over_ln=supS / math.log(pmax),
                 ok=bool(supS <= 2.5 and supS / math.log(pmax) <= 0.2 and 0.25 <= rmsS <= 0.60))
# variant L for the record: p'_n = li^{-1}(x_n)
mp.mp.dps = 20
res['variant_L'] = dict(p_first=float(mp.findroot(lambda z: mp.li(z) - xz[0], 1.7)),
                        p_last=float(mp.findroot(lambda z: mp.li(z) - xz[-1], 4.8e5)))

# ---------- R2
YS = [5000.0, 10000.0, 20000.0, 39990.0]
X20 = float(np.exp(Rinv_u(np.array([20001.0]))[0]))
fz = fluct(xz, YS, SV)
r2 = []
for s in SV:
    d = abs(fz[(39990.0, s)] - fz[(20000.0, s)])
    lim = 4 * X20 ** (-s.real)
    bound = supS * (2 + abs(s) / s.real) * X20 ** (-s.real)
    r2.append(dict(sigma=s.real, t=s.imag, T=[[fz[(Y, s)].real, fz[(Y, s)].imag] for Y in YS],
                   delta=d, limit=lim, exact_bound=bound, ok=bool(d <= lim), bound_ok=bool(d <= bound)))
res['R2'] = dict(X=X20, rows=r2, ok=all(r['ok'] for r in r2), bound_ok=all(r['bound_ok'] for r in r2))
dz = {s: abs(fz[(39990.0, s)] - fz[(20000.0, s)]) for s in SV}

# ---------- C1 Poisson
d03, d05, sups = [], [], []
for seed in range(20):
    rng = np.random.default_rng(207000 + seed)
    xp = np.sort(rng.uniform(0, 40000, 40000))
    fp = fluct(xp, [20000.0, 39990.0], [SV[0], SV[4]])
    d03.append(abs(fp[(39990.0, SV[0])] - fp[(20000.0, SV[0])]))
    d05.append(abs(fp[(39990.0, SV[4])] - fp[(20000.0, SV[4])]))
    sups.append(supdev(xp))
m03, m05, msup = float(np.median(d03)), float(np.median(d05)), float(np.median(sups))
res['C1'] = dict(med_delta_03=m03, med_delta_05=m05, med_sup=msup, zeros_delta_03=dz[SV[0]],
                 zeros_delta_05=dz[SV[4]], ratio_03=m03 / dz[SV[0]], ratio_05=m05 / dz[SV[4]],
                 deltas_03=[float(v) for v in d03], deltas_05=[float(v) for v in d05],
                 ok=bool(m03 >= 1.0 and m05 >= 0.08 and m03 >= 10 * dz[SV[0]] and m05 >= 10 * dz[SV[4]]
                         and msup >= 60))
# ---------- C2 lattice
xl = np.arange(1, 40001) - 0.5
fl = fluct(xl, YS, SV)
c2 = [dict(sigma=s.real, t=s.imag, delta=abs(fl[(39990.0, s)] - fl[(20000.0, s)]), limit=X20 ** (-s.real))
      for s in SV]
res['C2'] = dict(sup=supdev(xl), rows=c2, ok=bool(abs(supdev(xl) - 0.5) < 1e-12 and
                                               all(r['delta'] <= r['limit'] for r in c2)))
# ---------- C3 CUE (size 1500) against the first 1500 zeros and Poisson
from scipy.stats import unitary_group
_cache.clear()
X750 = float(np.exp(Rinv_u(np.array([751.0]))[0]))
S2 = [SV[0], SV[4]]
def small(x):
    f = fluct(x, [750.0, 1490.0], S2)
    return [abs(f[(1490.0, s)] - f[(750.0, s)]) for s in S2]
c3 = dict(X=X750, limit=[8 * X750 ** (-0.3), 8 * X750 ** (-0.5)], zeros=small(xz[:1500]),
          zeros_sup=supdev(xz[:1500]), cue=[])
for seed in range(3):
    U = unitary_group.rvs(1500, random_state=207100 + seed)
    ang = np.sort(np.mod(np.angle(np.linalg.eigvals(U)), 2 * PI)) * 1500 / (2 * PI)
    del U
    c3['cue'].append(dict(sup=supdev(ang), delta=small(ang)))
ps = [supdev(np.sort(np.random.default_rng(207200 + k).uniform(0, 1500, 1500))) for k in range(20)]
c3['poisson_med_sup'] = float(np.median(ps))
c3['ok'] = bool(all(c['sup'] <= 4 and c['delta'][0] <= c3['limit'][0] and c['delta'][1] <= c3['limit'][1]
                    for c in c3['cue']) and c3['zeros'][0] <= c3['limit'][0]
                and c3['zeros'][1] <= c3['limit'][1] and c3['poisson_med_sup'] >= 15)
res['C3'] = c3

# ---------- R3 additive dual of the zeros
sig = 0.002
r3 = []
for q in (2, 3, 4, 5, 7, 8, 9, 11, 6, 10, 12):
    val = sig * float(np.sum(np.exp(-g * sig) * np.cos(g * math.log(q))))
    lam = {2: math.log(2), 3: math.log(3), 4: math.log(2), 5: math.log(5), 7: math.log(7), 8: math.log(2),
           9: math.log(3), 11: math.log(11)}.get(q, 0.0)
    pred = -lam / (2 * PI * math.sqrt(q))
    r3.append(dict(q=q, value=val, pred=pred, ok=bool(abs(val - pred) <= 0.01)))
res['R3'] = dict(sigma=sig, rows=r3, ok=all(r['ok'] for r in r3))

# ---------- R4 naive Euler product over the zeros near 0
Z2 = PI ** 2 / 6; Z2P = float(mp.zeta(2, derivative=1)); EG = float(mp.euler)
def Lnaive(s):
    return float(-np.sum(np.log1p(-np.exp(-g * s))))
def Q(s):
    main = Z2 / (2 * PI * s) * (math.log(1 / s) - EG - math.log(2 * PI) + Z2P / Z2)
    return Lnaive(s) - main - 0.875 * math.log(1 / s), main
r4 = []
for s in (0.002, 0.004, 0.008, 0.016):
    q_, main = Q(s)
    r4.append(dict(s=s, L=Lnaive(s), main=main, Q=q_))
res['R4'] = dict(rows=r4, d1=abs(r4[0]['Q'] - r4[1]['Q']), d2=abs(r4[1]['Q'] - r4[2]['Q']),
                 ok=bool(abs(r4[0]['Q'] - r4[1]['Q']) <= 0.05 and abs(r4[1]['Q'] - r4[2]['Q']) <= 0.10))

# ---------- K1-K3 balance of Kulikov's inequality
def Scount(W):
    return float(np.searchsorted(g, W, side='right') - Ns(np.array([W]))[0])
LIM = 4_000_000
sv = np.ones(LIM + 1, dtype=bool); sv[:2] = False
for i in range(2, int(LIM ** 0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
primes = np.flatnonzero(sv); del sv
pp = [1]
for p in primes:
    q = int(p)
    while q <= LIM:
        pp.append(q); q *= int(p)
    if p * p > LIM:
        break
pp = np.array(sorted(set(pp) | set(int(p) for p in primes)), dtype=np.int64)   # 1 and all prime powers
def balance_int(W, c):
    m = np.arange(2, LIM, dtype=float)
    v = 2 * m - 3 - 4 * W * c * np.log(m)
    k = int(np.argmin(v)); assert 0 < k < len(m) - 1
    return float(v[k]) + 2 * float(np.searchsorted(g, W, side='right')), float(m[k])
def balance_pp(W, c):
    j = np.arange(1, len(pp), dtype=float)                 # j points b_1..b_j below b_{j+1}
    v = 2 * j - 1 - 4 * W * c * np.log(pp[1:].astype(float))
    k = int(np.argmin(v)); assert 0 < k < len(j) - 1
    return float(v[k]) + 2 * float(np.searchsorted(g, W, side='right')), float(pp[1:][k])
k1, k2, k3 = [], [], []
for W in (100, 300, 1000, 3000, 10000, 30000):
    S = Scount(W)
    D1, m1 = balance_int(W, 1 / (4 * PI)); p1 = -1.25 + 2 * S
    D2, m2 = balance_int(W, 1 / (2 * PI)); p2 = -(W / PI) * (math.log(2 * W / PI) - 1) - 1.25 + 2 * S
    k1.append(dict(W=W, S=S, D=D1, pred=p1, argmin=m1, ok=bool(abs(D1 - p1) <= 0.2)))
    k2.append(dict(W=W, D=D2, pred=p2, argmin=m2, ok=bool(abs(D2 - p2) <= 0.2)))
    if W >= 1000:
        D3, m3 = balance_pp(W, 1 / (4 * PI)); D4, m4 = balance_pp(W, 1 / (2 * PI))
        k3.append(dict(W=W, D_4pi=D3, argmin_4pi=m3, D_2pi=D4, argmin_2pi=m4, minus_W_over_pi=-W / PI,
                       heur=-(W / PI) * math.log(math.log(W)), ok=bool(D3 <= -W / PI)))
res['K1'] = dict(rows=k1, ok=all(r['ok'] for r in k1))
res['K2'] = dict(rows=k2, ok=all(r['ok'] for r in k2))
res['K3'] = dict(rows=k3, ok=all(r['ok'] for r in k3))

# ---------- E1 exploratory: Beurling integers of the image systems
sys.setrecursionlimit(10000)
def beurling_integers(P, X, cap=6_000_000):
    out = [1.0]
    P = [float(p) for p in P if p <= X]
    def rec(nv, i):
        for j in range(i, len(P)):
            q = nv * P[j]
            if q > X:
                break
            out.append(q)
            if len(out) > cap:
                raise OverflowError
            rec(q, j)
    rec(1.0, 0)
    return np.sort(np.array(out))
def e1(P, X=2e5):
    try:
        v = beurling_integers(P, X)
    except OverflowError:
        return dict(skipped='more than 6e6 integers')
    cnt = np.arange(1, len(v) + 1, dtype=float)
    msk = v >= 2e4
    a = float(np.sum(cnt[msk] * v[msk]) / np.sum(v[msk] ** 2))
    E = cnt - a * v
    out = dict(count=int(len(v)), a=a, sup_E_over_sqrt=float(np.max(np.abs(E[msk]) / np.sqrt(v[msk]))),
               rms_E_over_sqrt=float(np.sqrt(np.mean(E[msk] ** 2 / v[msk]))))
    for lo, hi in ((2e4, 6e4), (6e4, 2e5)):
        mm = (v >= lo) & (v < hi)
        out['rmsE_%g_%g' % (lo, hi)] = float(np.sqrt(np.mean(E[mm] ** 2)))
    return out
res['E1'] = dict(
    true_primes=e1(primes[primes <= 200000]),
    zeros_image=e1(np.exp(uz)),
    lattice_image=e1(np.exp(Rinv_u(xl + 1.0))),
    poisson_image=e1(np.exp(Rinv_u(np.sort(np.random.default_rng(207300).uniform(0, 40000, 40000)) + 1.0))))

# ---------- post-registration additions (not rules; see the note, "slips")
# (i) the registered Y are integers, where #{x_n <= Y} - Y = 0: the boundary term vanished. Real Y:
_cache.clear()
rngY = np.random.default_rng(207400)
Yr = np.sort(rngY.uniform(20000, 39990, 60))
post = dict(S_at_registered_Y=[float(np.searchsorted(xz, Y, side='right') - Y) for Y in YS], rows=[])
for s in (SV[0], SV[3], SV[4]):
    f = fluct(xz, list(Yr) + [39990.0], [s])
    ref = f[(39990.0, s)]
    devs = np.array([abs(f[(Y, s)] - ref) for Y in Yr])
    Sy = np.array([np.searchsorted(xz, Y, side='right') - Y for Y in Yr])
    xy = np.exp(Rinv_u(Yr + 1.0))
    post['rows'].append(dict(sigma=s.real, t=s.imag, limit_T=[ref.real, ref.imag], max_dev=float(devs.max()),
                             max_dev_minus_boundary=float(np.max(np.abs(devs - np.abs(Sy) * xy ** (-s.real)))),
                             supS_X=supS * X20 ** (-s.real)))
# (ii) R3 at other sigma: the remainder is proportional to sigma
post['R3_sigma'] = []
for sg in (0.001, 0.002, 0.004):
    row = dict(sigma=sg)
    for q in (2, 6, 7):
        row['q%d' % q] = sg * float(np.sum(np.exp(-g * sg) * np.cos(g * math.log(q))))
    post['R3_sigma'].append(row)
# (iii) a pole of ln Z_A at i (1/2) ln 2 and i (1/2) ln 3 (k = 2 term F(2s)/2): sigma Re L -> -Lambda/(8 pi sqrt q) ...
def ReL(sg, tau):
    z = np.exp(-g * (sg + 1j * tau))
    return float(-np.sum(np.log(np.abs(1 - z))))
post['halfpole'] = [dict(sigma=sg, tau=lab, value=sg * ReL(sg, tau))
                    for sg in (0.001, 0.002) for lab, tau in (('ln2/2', 0.5 * math.log(2)),
                    ('ln3/2', 0.5 * math.log(3)), ('ln2', math.log(2)), ('ln6', math.log(6)), ('0.5', 0.5))]
res['post'] = post

res['seconds'] = time.time() - t0
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    return o
json.dump(clean(res), open(OUT, 'w'), indent=1)
for k in ('R1', 'R2', 'C1', 'C2', 'C3', 'R3', 'R4', 'K1', 'K2', 'K3'):
    print(k, 'PASS' if res[k]['ok'] else 'FAIL')
print('seconds', round(res['seconds'], 1))
