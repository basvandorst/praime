
"""Lemma 5B check: shifts s_v = (p'^{-1} mod q)/q over a (lambda, slope)-cell of the hyperbola band.

For Y and a band position x: slope sigma = Y/x^2, lambda-cell lambda in [1, 2] (n = q p' in
[(sqrt(Y)/2)^(2/3), sqrt(Y)^(2/3)]), slope cell sigma in [sigma, 1.2 sigma]. Enumerate primitive
(q, p'), compute s_v exactly, the depth phase {2 sqrt(n Y)} with 50-digit decimals, the 1-d
Kolmogorov discrepancy of s, the 2-d KS distance of (phase, s), and the two regime ratios:
Weil ratio q*delta_q / sqrt(q sigma) (Lemma 5 nontrivial iff >> 1) and L_p/q (Lemma 5B iff >> 1).
"""
import sys, math
from math import gcd, isqrt
from decimal import Decimal, getcontext
import numpy as np
getcontext().prec = 50

def omega(q):
    c = 0; d = 2
    while d * d <= q:
        if q % d == 0:
            c += 1
            while q % d == 0: q //= d
        d += 1
    return c + (1 if q > 1 else 0)

def phi(q):
    r = q; d = 2; m = q
    while d * d <= m:
        if m % d == 0:
            r -= r // d
            while m % d == 0: m //= d
        d += 1
    if m > 1: r -= r // m
    return r

def disc1(xs):
    xs = np.sort(xs); N = len(xs); i = np.arange(1, N + 1)
    return max(np.max(i / N - xs), np.max(xs - (i - 1) / N))

def ks2(a, b, grid=64):
    # sup over a grid of corners of |empirical - uniform| for the box [0,u)x[0,v)
    N = len(a); best = 0.0
    us = np.linspace(0, 1, grid + 1)
    A = np.sort(a)
    for u in us:
        sel = b[a < u]
        if len(sel) == 0:
            best = max(best, 0.0); continue
        sel = np.sort(sel)
        for v in us:
            emp = np.searchsorted(sel, v) / N
            best = max(best, abs(emp - u * v))
    return best

def cell(Y, xexp, lam=(1.0, 2.0), eta=0.2):
    x = Y ** xexp
    sigma = Y / x / x
    n1 = (lam[0] * math.sqrt(Y) / 2) ** (2 / 3); n2 = (lam[1] * math.sqrt(Y) / 2) ** (2 / 3)
    s1, s2 = sigma, sigma * (1 + eta)
    qmin = max(1, int(math.sqrt(n1 / s2))); qmax = int(math.sqrt(n2 / s1)) + 1
    S, PH, Q, LP = [], [], [], {}
    Yd = Decimal(Y)
    for q in range(qmin, qmax + 1):
        plo = max(int(math.ceil(max(n1 / q, s1 * q))), 1)
        phi_ = int(math.floor(min(n2 / q, s2 * q)))
        if phi_ < plo: continue
        LP[q] = phi_ - plo + 1
        for p in range(plo, phi_ + 1):
            if gcd(p, q) != 1: continue
            inv = pow(p, -1, q) if q > 1 else 0
            S.append(inv / q); Q.append(q)
            n = q * p
            g = (Decimal(4) * Decimal(n) * Yd).sqrt()
            PH.append(float(g - int(g)))
    S = np.array(S); PH = np.array(PH); Q = np.array(Q)
    N = len(S)
    qs = np.array(sorted(LP));
    # regime ratios at the typical q
    qt = float(np.median(Q)) if N else float('nan')
    Lp = np.mean([LP[q] for q in LP]) if LP else float('nan')
    delta_q = (qmax - qmin) / max(qt, 1)
    weil_ratio = qt * delta_q / math.sqrt(qt * sigma)
    bound5B = np.mean([2 ** omega(q) / phi(q) + q * q / (phi(q) * LP[q]) for q in LP if LP[q] > 0])
    out = dict(Y=Y, xexp=xexp, x=x, sigma=sigma, n_range=(n1, n2), q_range=(qmin, qmax), N=N,
               q_typ=qt, Lp_mean=Lp, Lp_over_q=Lp / qt, weil_ratio=weil_ratio,
               disc_s=float(disc1(S)) if N else None, ks2=float(ks2(PH, S)) if N else None,
               disc_phase=float(disc1(PH)) if N else None, bound5B=float(bound5B), rootN=N ** -0.5 if N else None)
    return out

if __name__ == '__main__':
    Y = float(sys.argv[1]) if len(sys.argv) > 1 else 1e12
    Y = int(Y)
    for xe in (0.34, 0.37, 0.40, 0.42, 0.45, 0.48, 0.50):
        o = cell(Y, xe)
        print(f"Y=1e{round(math.log10(Y))} x=Y^{xe}: sigma={o['sigma']:.1f} q~{o['q_typ']:.0f} N={o['N']} "
              f"L_p/q={o['Lp_over_q']:.2f} Weil={o['weil_ratio']:.2f} | D(s)={o['disc_s']:.4f} "
              f"D(phase)={o['disc_phase']:.4f} KS2={o['ks2']:.4f} | bound5B={o['bound5B']:.3f} N^-1/2={o['rootN']:.4f}")
