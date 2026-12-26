#!/usr/bin/env python3
# gapH199: exceptional set of the one-interval formula, checked against the divisor lemma.
# For each Y and block [X, 2X]: true strict-vertex status of b+(x) = (x, floor(Y/x)+1) on the lower hull of
# the band extended by 3R on both sides (Lemma A: global status), against Phi_x = 1[alpha >= 1 - m_W(beta')].
# Every mismatch is tested for the divisor condition of the lemma: exists 1<=k<=K1(x) with
# (x-k)|Y or (x-k)|(Y-1) or (x+k)|(Y+1), K1 = 1.2006 gamma^(-1/3).
import math, json, sys, time
from fractions import Fraction
import numpy as np

def hull_vertex_flags(xs, ys):
    """strict lower hull (monotone chain, cross <= 0 pops). returns set of x-values that are strict vertices."""
    hull = []
    for p in zip(xs.tolist(), ys.tolist()):
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            cr = (q[0] - o[0]) * (p[1] - o[1]) - (q[1] - o[1]) * (p[0] - o[0])
            if cr <= 0: hull.pop()
            else: break
        hull.append(p)
    return set(h[0] for h in hull)

def ndiv(n):
    d = 1; m = n; p = 2
    while p * p <= m:
        if m % p == 0:
            e = 0
            while m % p == 0: m //= p; e += 1
            d *= e + 1
        p += 1 if p == 2 else 2
    if m > 1: d *= 2
    return d

def model(Y, blk):
    """float model: alpha, a = 1 - min_{k<=W}(k^2 gamma + ||k beta'||), kmin, W, K1"""
    x = blk.astype(np.float64)
    gam = Y / x ** 3
    x2 = blk * blk
    bp = (Y % x2).astype(np.float64) / x2.astype(np.float64)
    al = (Y % blk).astype(np.float64) / x
    W = (1.1447 * gam ** (-1 / 3)).astype(int) + 2
    K1 = 1.2006 * gam ** (-1 / 3)
    best = np.full(len(blk), np.inf); kmin = np.zeros(len(blk), dtype=int)
    for k in range(1, int(W.max()) + 1):
        v = k * k * gam + np.abs(k * bp - np.round(k * bp))
        ok = (k <= W) & (v < best)
        best = np.where(ok, v, best); kmin = np.where(ok, k, kmin)
    return al, 1 - best, kmin, W, K1

def exact_model(Y, x):
    """exact rational a_x and alpha_x, minimiser over k <= W (Lemma D window), using Fractions"""
    gam = Fraction(Y, x ** 3); bp = Fraction(Y % (x * x), x * x); al = Fraction(Y % x, x)
    W = int(1.1447 * float(gam) ** (-1 / 3)) + 2
    best = None; kb = 0
    for k in range(1, W + 1):
        t = k * bp; t -= math.floor(t); dist = min(t, 1 - t)
        v = k * k * gam + dist
        if best is None or v < best: best, kb = v, k
    return al, 1 - best, kb

def run(Y, etas):
    A = math.isqrt(Y)
    d3 = (ndiv(Y - 1), ndiv(Y), ndiv(Y + 1))
    X0 = int(Y ** (1 / 3 + min(e for e in etas if e != 'top')))
    R = lambda x: 2 * x ** 1.5 / math.sqrt(Y)
    lo = max(2, X0 - int(3 * R(X0)) - 5); hi = A + int(3 * R(A)) + 5
    xs = np.arange(lo, hi + 1, dtype=np.int64)
    t0 = time.time()
    V = hull_vertex_flags(xs, Y // xs + 1)
    t_hull = time.time() - t0
    out = dict(Y=Y, A=A, d=dict(Ym1=d3[0], Y=d3[1], Yp1=d3[2]), hull_range=(lo, hi), n_hull=len(xs), t_hull=round(t_hull, 1), blocks=[])
    for eta in etas:
        if eta == 'top': X = A // 2; blk = np.arange(X + 1, A + 1, dtype=np.int64)
        else: X = int(Y ** (1 / 3 + eta)); blk = np.arange(X, 2 * X + 1, dtype=np.int64)
        al, a, kmin, W, K1 = model(Y, blk)
        phi = al >= a
        tru = np.array([int(x) in V for x in blk.tolist()])
        # recheck mismatches and near-ties exactly
        cand = np.where((phi != tru) | (np.abs(al - a) < 1e-7))[0]
        mism = []
        for i in cand.tolist():
            x = int(blk[i]); ale, ae, kb = exact_model(Y, x); ph = int(ale >= ae)
            if ph != int(tru[i]):
                k1 = K1[i]; expl = []
                for k in range(1, int(math.floor(k1)) + 1):
                    if Y % (x - k) == 0: expl.append(('x-k|Y', k))
                    if (Y - 1) % (x - k) == 0: expl.append(('x-k|Y-1', k))
                    if (Y + 1) % (x + k) == 0: expl.append(('x+k|Y+1', k))
                mism.append(dict(x=x, phi=ph, true=int(tru[i]), kmin=kb, K1=round(float(k1), 2), alpha_minus_a=float(ale - ae),
                                 explained=bool(expl), expl=expl))
        Xf = float(X)
        bound = 2.40 * Xf * Y ** (-1 / 3) * sum(d3)
        # divisors of Y-1, Y, Y+1 in [X - K1max, 2X + K1max] (P3)
        K1max = float(K1.max()); ndiv_in = 0
        for M in (Y - 1, Y, Y + 1):
            m = int(X - K1max) - 1; top = int(blk[-1] + K1max) + 1
            # count divisors of M in (m, top]
            c = 0
            for dd in range(max(1, m + 1), top + 1):
                if M % dd == 0: c += 1
            ndiv_in += c
        out['blocks'].append(dict(eta=eta, X=int(X), n=len(blk), V_true=int(tru.sum()), V_model=int(phi.sum()),
                                  n_mismatch=len(mism), n_explained=sum(m['explained'] for m in mism),
                                  bound_P2=round(bound, 1), P2_holds=len(mism) <= bound,
                                  divisors_near_block=ndiv_in, P3_holds=len(mism) <= ndiv_in,
                                  K1_range=(round(float(K1.min()), 1), round(K1max, 1)), mismatches=mism))
        print(f"Y={Y} eta={eta} X={X} n={len(blk)} Vtrue={int(tru.sum())} Vmodel={int(phi.sum())} mism={len(mism)} "
              f"explained={sum(m['explained'] for m in mism)} boundP2={bound:.1f} divnear={ndiv_in}", flush=True)
    return out

if __name__ == '__main__':
    Ys = [int(a) for a in sys.argv[1:]] or [10 ** 9, 10 ** 9 + 7, 1008000000, 3265920000]
    res = []
    for Y in Ys:
        res.append(run(Y, [0.02, 0.03, 0.06, 'top']))
    tag = sys.argv[1] if len(sys.argv) > 1 else 'small'
    json.dump(res, open(f'excset_{tag}.json', 'w'), indent=1)
