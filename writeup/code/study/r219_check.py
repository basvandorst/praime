#!/usr/bin/env python3
"""Round 219, independent check.  Usage: r219_check.py <scratch dir (unused, kept for symmetry)>

Recomputes from scratch, with sympy primes and its own estimators:
  C1  D(delta), c1 by mpmath; D(1) = 0.187597, c1 = 0.0461914
  C2  int_0^inf sin^2 v / v^2 ln v dv = (pi/2)(1 - gamma - ln 2)   (derivation D3)
  C3  e(H), H <= 100, by a direct double loop over the twin singular series (sympy.factorint)
  C4  proportional cells: dyadic windows k = 0, 1 at delta = 1e-5 .. 0.1 from sympy primes to 4.5e6
  C5  fixed-H check window [0, 2e7), H = 1e3, 1e4, from sympy primes to 2.02e7; its prediction by quadrature
  C6  first small-H block (1.008e9, 1.008e9 + 4e6], all 14 H, from sympy primes
  C7  the off-diagonal term O of one dyadic cell (k = 5, delta = 0.1) by a direct time-domain sum over 40,000 zeros
  C8  dictionary constants by quadrature
Reads writeup/data/study/r219_theory.json, r219_zero.json, r219_primes.json.  Ends with PASS/FAIL, exit 1 on failure.
"""
import sys, os, json, math
import numpy as np
import sympy
import mpmath as mp
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'study')
EG = float(mp.euler); PI = math.pi
CMS = 1 - EG - math.log(2 * PI)
fails = []


def check(name, cond, info=''):
    print('%-4s %s  %s' % ('PASS' if cond else 'FAIL', name, info))
    if not cond:
        fails.append(name)


def Dmp(d):
    d = mp.mpf(d); y = 1 + d
    s = mp.mpf(0)
    for n in range(2, int(mp.floor(y + mp.mpf(10) ** -15)) + 1):
        f = sympy.factorint(n)
        if len(f) == 1:
            s += mp.log(list(f)[0]) * (y / n - 1)
    return float(mp.log(1 / d) - mp.euler - mp.log(2 * mp.pi) + 2 * mp.log(y) + (2 + d) / d * mp.log(1 + d / 2) - 2 / d * s)


def psi_table(limit):
    """sorted prime powers <= limit and the cumulative sums of Lambda (plain float sums via math.fsum blocks)."""
    pr = list(sympy.primerange(2, limit + 1))
    q = []; l = []
    for p in pr:
        if p * p > limit:
            break
        lp = math.log(p); t = p
        while t <= limit:
            q.append(t); l.append(lp); t *= p
    big = [p for p in pr if p * p > limit]
    q = np.array(q + big, dtype=np.int64); l = np.array(l + [math.log(p) for p in big])
    o = np.argsort(q, kind='stable'); q = q[o]; l = l[o]
    return q, np.concatenate(([0.0], np.cumsum(l)))


def psi_at(q, cl, x):
    return cl[np.searchsorted(q, x, 'right')]


def main():
    th = json.load(open(os.path.join(OUT, 'r219_theory.json')))
    zz = json.load(open(os.path.join(OUT, 'r219_zero.json')))
    pp = json.load(open(os.path.join(OUT, 'r219_primes.json')))
    mp.mp.dps = 30
    # C1
    check('C1 D(1)', abs(Dmp(1) - 0.187597) < 1e-6, '%.7f' % Dmp(1))
    c1 = float(2 + mp.euler - mp.log(4 * mp.pi))
    check('C1 c1', abs(c1 - 0.0461914) < 1e-7 and abs(th['c1'] - c1) < 1e-12, '%.8f' % c1)
    s = math.log(2) / 2 ** 18
    ks = {1e-5: 4, 1e-4: 38, 1e-3: 378, 1e-2: 3763, 1e-1: 36046, 1.0: 2 ** 18}
    worst = 0
    for d, k in ks.items():
        dd = math.exp(k * s) - 1
        worst = max(worst, abs(Dmp(dd) - th['prop_pred']['long|%g' % d]['D']))
    check('C1 D(delta_k), six values, mpmath', worst < 1e-10, 'max diff %.1e' % worst)
    worst = max(abs(r['diff']) for r in th['D_zero_check'])
    check('C1 D from 40,000 zeros + tail (r219 theory), five delta', worst < 1e-5, 'max diff %.1e' % worst)
    # own zero sum at delta = 0.5 with the plain smooth tail
    g = np.loadtxt(os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt'))
    T = g[-1]; y = 1.5
    head = 2 * np.sum((1 + y - 2 * math.sqrt(y) * np.cos(g * math.log(y))) / (0.25 + g * g)) / 0.5
    tail = 2 * (1 + y) * (math.log(T / (2 * PI)) + 1) / (2 * PI * T) / 0.5
    check('C1 D(0.5) from zeros, own sum and plain tail', abs(head + tail - Dmp(0.5)) < 1e-5, 'diff %.1e' % (head + tail - Dmp(0.5)))
    # C2
    A = 2000 * PI
    v1 = quad(lambda v: math.sin(v) ** 2 / v ** 2 * math.log(v), 0, 1, limit=200)[0]
    v2 = sum(quad(lambda v: math.sin(v) ** 2 / v ** 2 * math.log(v), a, a + 20 * PI, limit=400)[0] for a in np.arange(1, A, 20 * PI) if a + 20 * PI <= A + 1)
    last = 1 + 20 * PI * int((A - 1) // (20 * PI))
    val = v1 + v2 + (math.log(last) + 1) / (2 * last)
    check('C2 int sin^2 v/v^2 ln v = (pi/2)(1 - gamma - ln 2)', abs(val - PI / 2 * (1 - EG - math.log(2))) < 2e-5, '%.6f vs %.6f' % (val, PI / 2 * (1 - EG - math.log(2))))
    # C3
    C2 = 1.0
    for p in sympy.primerange(3, 2000000):
        C2 *= 1 - 1.0 / (p - 1) ** 2
    def Sg(h):
        if h % 2:
            return 0.0
        v = 2 * C2
        for p in sympy.factorint(h):
            if p > 2:
                v *= (p - 1) / (p - 2)
        return v
    worst = 0
    for H in [1, 2, 3, 4, 6, 8, 12, 16, 30, 64, 100]:
        f = 2.0 / H * sum((H - h) * (Sg(h) - 1) for h in range(1, H))
        e = f + math.log(H) - 2 + EG + math.log(2 * PI)
        worst = max(worst, abs(e - th['e'][str(H)]['e']))
    f15 = 2.0 / 1.5 * (1.5 - 1) * (Sg(1) - 1)
    worst = max(worst, abs(f15 + math.log(1.5) - 2 + EG + math.log(2 * PI) - th['e']['1.5']['e']))
    check('C3 e(H), H <= 100 and H = 1.5, direct', worst < 1e-5, 'max diff %.1e (twin constant %.9f)' % (worst, C2))
    # C4
    q, cl = psi_table(20200000)
    check('C4 psi(1e6)', abs(psi_at(q, cl, 10 ** 6) - 999586.597) < 1e-3, '%.4f' % psi_at(q, cl, 10 ** 6))
    worst = 0; n = 2 ** 18
    for kwin in (0, 1):
        j = kwin * n + np.arange(n)
        x = 1e6 * np.exp(s * j)
        w = 1 - np.cos(2 * PI * (np.arange(n) + 0.5) / n)
        for d in (1e-5, 1e-4, 1e-3, 1e-2, 1e-1):
            k = ks[d]; dd = math.exp(k * s) - 1
            x2 = 1e6 * np.exp(s * (j + k))
            De = psi_at(q, cl, x2) - psi_at(q, cl, x) - dd * x
            M = float(np.sum(w * De ** 2 / (dd * x)) / np.sum(w))
            worst = max(worst, abs(M - pp['prop']['dy%02d|%g' % (kwin, d)]['M']))
    check('C4 dyadic cells k = 0, 1, five delta, sympy primes', worst < 1e-6, 'max |M - M_r219| = %.1e' % worst)
    # C5
    worst = 0
    for H in (1000, 10000):
        x = np.arange(0, 20000000, 1000)
        De = psi_at(q, cl, x + H) - psi_at(q, cl, x) - H
        V = float(np.mean(De.astype(float) ** 2) / H)
        worst = max(worst, abs(V - pp['fix']['chk0-2e7|%d' % H]['V']))
    check('C5 fixed-H check window [0, 2e7), H = 1e3, 1e4', worst < 1e-6, 'max |V - V_r219| = %.1e' % worst)
    # prediction of a registered fixed-H cell by quadrature (D smooth for delta < 1)
    H = 1e5
    Ds = lambda d: math.log(1 / d) - EG - math.log(2 * PI) + 2 * math.log1p(d) + (2 + d) / d * math.log1p(d / 2)
    pq = quad(lambda x: Ds(H / x), 1e10, 2e10, epsabs=0, epsrel=1e-12)[0] / 1e10 + th['e']['100000.0']['e']
    check('C5 prediction [1e10, 2e10), H = 1e5 by quadrature', abs(pq - th['fix_pred']['1e10-2e10|100000']['pred']) < 1e-6,
          '%.6f vs %.6f' % (pq, th['fix_pred']['1e10-2e10|100000']['pred']))
    # C6
    lo = 1008000000; CH = 4000000
    lam = np.zeros(CH)
    for p in sympy.primerange(lo + 1, lo + CH + 1):
        lam[p - lo - 1] = math.log(p)
    for p in sympy.primerange(2, int(math.isqrt(lo + CH)) + 1):
        t = p * p
        while t <= lo + CH:
            if t > lo:
                lam[t - lo - 1] += math.log(p)
            t *= p
    worst = 0
    for Hs, c in pp['small'].items():
        H = int(Hs)
        win = np.convolve(lam, np.ones(H), 'valid') - H          # sums over n+1..n+H, n = lo .. lo+CH-H
        tot = float(np.sum(win ** 2))
        check_cnt = win.size == c['block0_cnt']
        worst = max(worst, abs(tot - c['block0_sum']) / tot if check_cnt else 1e9)
    check('C6 first small-H block, 14 values of H, sympy primes', worst < 1e-10, 'max relative |sum - sum_r219| = %.1e' % worst)
    # C7
    d = math.exp(36046 * s) - 1; L = math.log(2); c0 = math.log(1e6) + 5.5 * L
    N = 32768
    t = c0 - L / 2 + L * (np.arange(N) + 0.5) / N
    w = 1 - np.cos(2 * PI * (np.arange(N) + 0.5) / N)
    f = np.zeros(N)
    for i in range(0, g.size, 100):
        gg = g[i:i + 100]
        a = (np.exp((0.5 + 1j * gg) * math.log(1 + d)) - 1) / (0.5 + 1j * gg)
        f += 2 * (a[:, None] * np.exp(1j * np.outer(gg, t))).real.sum(axis=0)
    a2 = 2 * np.sum(np.abs((np.exp((0.5 + 1j * g) * math.log(1 + d)) - 1) / (0.5 + 1j * g)) ** 2)
    Odir = float(np.sum(w * f * f) / np.sum(w) / d - a2 / d)
    Oj = zz['dyadic']['O40']['0.1'][5]
    check('C7 O (dyadic k = 5, delta = 0.1) by direct time-domain sum', abs(Odir - Oj) < 2e-4, '%.6f vs %.6f' % (Odir, Oj))
    check('C7 primes against that O', abs(pp['prop']['dy05|0.1']['r'] - Odir) < 1e-3, 'r = %.6f' % pp['prop']['dy05|0.1']['r'])
    # C8
    for nm, a, b, X, target in [('[0, X]', 0.0, 1.0, 1.0, CMS - 1), ('[X, 2X]', 1.0, 2.0, 1.0, CMS + 2 * math.log(2) - 1)]:
        Hh = 1e-7
        v = quad(lambda x: math.log(x / Hh) + CMS, a, b)[0] / (b - a) - math.log(X / Hh)
        check('C8 constant for fixed H, uniform on %s' % nm, abs(v - target) < 1e-8, '%.6f' % v)
    # rules as stored
    check('rules R0-R6 in r219_primes.json', all(pp['rules'].values()), str(pp['rules']))
    print('\n%s (%d failed)' % ('ALL PASS' if not fails else 'FAIL', len(fails)))
    sys.exit(1 if fails else 0)


if __name__ == '__main__':
    if len(sys.argv) != 2:
        print(__doc__); print('usage: r219_check.py <scratch dir>'); sys.exit(2)
    main()
