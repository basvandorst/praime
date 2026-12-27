#!/usr/bin/env python3
"""h238 (ideas 11, 12): does the band-divisor count of Y move the vertex fluctuation?

For each sampled Y and the top block B = (A/2, A], A = isqrt(Y):
  V_true  = number of strict lower-hull vertices of b+(x) = (x, floor(Y/x)+1) with x in B
  V_model = sum_x 1[alpha_x >= 1 - min_{k<=W}(k^2 gamma + ||k beta'||)]   (the Phi of Lemma E1)
  E       = V_true - V_model  (signed), n_mis = number of columns where they differ
  nD      = number of divisors of Y-1, Y, Y+1 in [A/2 - K1, A + K1]      (Lemma E1's variable)
  dtot    = d(Y-1) + d(Y) + d(Y+1)                                       (E1's bound variable)

Hull: a strict vertex must lie strictly below every chord (x-k, x+k); that necessary test is run
vectorised for k <= Kpre and the exact monotone chain then runs on the survivors only, which is
exact because the filter keeps every true vertex.  Checked against h199's full chain in verify.py.

Usage: mine.py <Ye> <npts> <seed> <mode:rand|wheel> <out.json>
"""
import json, math, sys
import numpy as np
from sympy import factorint

CP = 0.692543
K0C = 1.1447


def chain_vertices(xs, ys):
    """x-values of the strict lower hull of the given points (monotone chain, cross <= 0 pops)."""
    hull = []
    for p in zip(xs.tolist(), ys.tolist()):
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            if (q[0] - o[0]) * (p[1] - o[1]) - (q[1] - o[1]) * (p[0] - o[0]) <= 0:
                hull.pop()
            else:
                break
        hull.append(p)
    return set(h[0] for h in hull)


def true_vertex_set(Y, lo, hi, Kpre):
    """strict lower-hull vertices among x in [lo, hi] of (x, floor(Y/x)+1), using the chord filter."""
    xs = np.arange(lo - Kpre, hi + Kpre + 1, dtype=np.int64)
    ys = Y // xs + 1
    n = xs.size
    keep = np.ones(n, dtype=bool)
    for k in range(1, Kpre + 1):
        # strictly below the chord through (x-k, y_{x-k}) and (x+k, y_{x+k}):  2*y_x < y_{x-k} + y_{x+k}
        c = np.zeros(n, dtype=bool)
        c[k:n - k] = 2 * ys[k:n - k] < ys[0:n - 2 * k] + ys[2 * k:n]
        c[:k] = True; c[n - k:] = True          # edges: keep, the chain settles them
        keep &= c
    sx, sy = xs[keep], ys[keep]
    return chain_vertices(sx, sy), int(keep.sum()), xs.size


def model_count(Y, blk):
    """V_model on the integer block, exact alpha and beta' from integer remainders."""
    x = blk.astype(np.float64)
    gam = Y / x ** 3
    x2 = blk * blk
    bp = (Y % x2).astype(np.float64) / x2.astype(np.float64)
    al = (Y % blk).astype(np.float64) / x
    W = (K0C * gam ** (-1 / 3.0)).astype(int) + 2
    K1 = 1.2006 * gam ** (-1 / 3.0)
    best = np.full(blk.size, np.inf)
    for k in range(1, int(W.max()) + 1):
        v = k * k * gam + np.abs(k * bp - np.round(k * bp))
        ok = (k <= W) & (v < best)
        best = np.where(ok, v, best)
    a = 1.0 - best
    return (al >= a), a, al, K1


def divisors_in(M, lo, hi):
    """number of divisors of M in [lo, hi], by factorisation (exact)."""
    f = factorint(M)
    divs = [1]
    for p, e in f.items():
        divs = [d * p ** i for d in divs for i in range(e + 1)]
    nd = len(divs)
    return sum(1 for d in divs if lo <= d <= hi), nd


def wheel_ok(Y, z):
    """Y even and Y-1, Y+1 free of every prime < z (the best a wheel can do on three consecutive)."""
    if Y % 2:
        return False
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        if p >= z:
            break
        if (Y - 1) % p == 0 or (Y + 1) % p == 0:
            return False
    return True


def run(Ye, npts, seed, mode, out):
    Y0 = 10 ** Ye
    span = max(10 ** (Ye - 1), 10 ** 6)
    z = math.log(Y0)
    rng = np.random.default_rng(seed)
    Ys, tries = [], 0
    while len(Ys) < npts:
        cand = int(Y0 + rng.integers(0, span))
        tries += 1
        if mode == 'wheel' and not wheel_ok(cand, z):
            continue
        Ys.append(cand)
    Ys = sorted(set(Ys))

    rows = []
    for Y in Ys:
        A = math.isqrt(Y)
        X = A // 2
        blk = np.arange(X + 1, A + 1, dtype=np.int64)
        phi, a, al, K1 = model_count(Y, blk)
        Kpre = int(math.ceil(K1.max())) + 2
        Vset, nkeep, nscan = true_vertex_set(Y, X + 1, A, Kpre)
        tru = np.fromiter((int(x) in Vset for x in blk.tolist()), dtype=bool, count=blk.size)
        mis = np.nonzero(tru != phi)[0]
        lo, hi = int(X + 1 - K1.max()) - 1, int(A + K1.max()) + 1
        nD = 0; dtot = 0; nD_part = []
        for M in (Y - 1, Y, Y + 1):
            c, nd = divisors_in(M, lo, hi)
            nD += c; dtot += nd; nD_part.append(c)
        rows.append(dict(Y=Y, A=A, X=X, n=int(blk.size), V_true=len(Vset & set(blk.tolist())),
                         V_model=int(phi.sum()), n_mis=int(mis.size),
                         sgn_E=int(tru[mis].astype(int).sum() - (~tru[mis]).astype(int).sum()) if mis.size else 0,
                         nD=nD, nD_part=nD_part, dtot=dtot, K1max=round(float(K1.max()), 2),
                         keep_frac=round(nkeep / nscan, 5), wheel=bool(wheel_ok(Y, z))))
    res = dict(Ye=Ye, Y0=Y0, span=span, npts=len(rows), seed=seed, mode=mode, z=z, tries=tries,
               mu_law=CP * math.log(2) * Y0 ** (1 / 3.0), rows=rows)
    json.dump(res, open(out, 'w'))
    V = np.array([r['V_true'] for r in rows], float)
    Vm = np.array([r['V_model'] for r in rows], float)
    nD = np.array([r['nD'] for r in rows], float)
    print(f"Ye={Ye} mode={mode} n={len(rows)} tries={tries} V_true={V.mean():.2f}+-{V.std(ddof=1):.2f} "
          f"V_model={Vm.mean():.2f} mu_law={res['mu_law']:.2f} nD={nD.mean():.3f} "
          f"n_mis={np.mean([r['n_mis'] for r in rows]):.3f} max_mis={max(r['n_mis'] for r in rows)}")


if __name__ == '__main__':
    run(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5])
