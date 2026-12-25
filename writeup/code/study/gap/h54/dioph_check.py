#!/usr/bin/env python3
"""gapH54: numerical checks for PROOF3D.md.

(1) Diophantine lemma for the torsion translation sigma_v of L_v = Z^3 cap v^perp:
    d(k sigma_v, L_v)^2 = min{|y|^2 : y in Z^3, <y,v> = k} - k^2/n  (n = |v|^2),
    hence d^2 >= 1 - {k^2/n} >= 1/n whenever n does not divide k^2, and d^2 >= 1 if n | k^2, n does not divide k.
(2) Dual lemma: for xi in L_v^* with |xi|^2 <= K^2/sqrt(n) (scaled |xi'| <= K), K^2 <= sqrt(n)/2:
    || <xi, sigma_v> || >= 1/(sqrt(2) |v|).
(3) Discrepancy of the Kronecker run m sigma_v mod L_v, m in [m0, m0+M), against the ETK bound.
"""
import sys, math, random
import numpy as np
from math import gcd
from fractions import Fraction

random.seed(54)

def egcd(a, b):
    if b == 0:
        return (a, 1, 0)
    g, x, y = egcd(b, a % b)
    return (g, y, x - (a // b) * y)

def w_vector(v):
    """integer w with <w, v> = 1 (v primitive)."""
    a, b, c = v
    g1, x1, y1 = egcd(abs(a), abs(b))
    x1 *= (1 if a >= 0 else -1); y1 *= (1 if b >= 0 else -1)
    # x1 a + y1 b = g1
    g, x2, y2 = egcd(g1, abs(c))
    y2 *= (1 if c >= 0 else -1)
    # x2 g1 + y2 c = g = 1
    w = (x2 * x1, x2 * y1, y2)
    assert w[0] * a + w[1] * b + w[2] * c == 1
    return w

def basis_Lv(v):
    """Gauss-reduced integer basis of L_v = Z^3 cap v^perp from the generators e_i - v_i w."""
    w = np.array(w_vector(v), dtype=np.int64)
    v = np.array(v, dtype=np.int64)
    gens = [np.eye(3, dtype=np.int64)[i] - v[i] * w for i in range(3)]
    # the three generators span a rank-2 lattice; pick two independent ones and reduce the third into them
    # simple approach: integer row reduction via repeated Gauss reduction on all pairs
    B = [g for g in gens if np.any(g)]
    # Lagrange/Gauss reduction generalised: repeat pairwise reductions until stable, then drop zero vectors
    changed = True
    while changed:
        changed = False
        B = [g for g in B if np.any(g)]
        B.sort(key=lambda g: int(g @ g))
        for i in range(len(B)):
            for j in range(len(B)):
                if i == j: continue
                gi, gj = B[i], B[j]
                nj = int(gj @ gj)
                if nj == 0: continue
                q = int(round(int(gi @ gj) / nj))
                if q != 0:
                    B[i] = gi - q * gj
                    changed = True
        # if three vectors remain, one is in the span of the others: reduce fully
    B = [g for g in B if np.any(g)]
    assert len(B) == 2, (v, B)
    b1, b2 = B
    assert int(b1 @ v) == 0 and int(b2 @ v) == 0
    # covolume check: |b1 x b2| = |v| for a basis of L_v (primitive v)
    cr = np.cross(b1, b2)
    assert int(cr @ cr) == int(v @ v), (v, b1, b2)
    return w, b1, b2

def random_primitive(maxnorm):
    while True:
        v = tuple(random.randint(-maxnorm, maxnorm) for _ in range(3))
        n = sum(x * x for x in v)
        if 0 < n <= maxnorm * maxnorm and gcd(gcd(abs(v[0]), abs(v[1])), abs(v[2])) == 1:
            return v

def check_dioph(nv=500, maxnorm=60):
    viol = 0; tested = 0; worst_ratio = 10.0; exact_fail = 0
    for _ in range(nv):
        v = random_primitive(maxnorm)
        n = sum(x * x for x in v)
        w, b1, b2 = basis_Lv(v)
        vv = np.array(v, dtype=float)
        sigma = np.array(w, dtype=float) - vv / n  # projection of w onto v^perp
        B = np.stack([b1, b2]).astype(float)       # 2 x 3
        G = B @ B.T
        Ginv = np.linalg.inv(G)
        ks = np.arange(1, n)
        P = ks[:, None] * sigma[None, :]           # k sigma
        coords = (P @ B.T) @ Ginv                  # real coordinates in basis
        c0 = np.floor(coords)
        best = np.full(len(ks), np.inf)
        for di in (-1, 0, 1, 2):
            for dj in (-1, 0, 1, 2):
                L = (c0 + np.array([di, dj])) @ B
                d2 = np.sum((P - L) ** 2, axis=1)
                best = np.minimum(best, d2)
        # exactness: best + k^2/n must be an integer (= |y|^2)
        y2 = best + ks ** 2 / n
        exact_fail += int(np.sum(np.abs(y2 - np.round(y2)) > 1e-6))
        frac = (ks ** 2 % n) / n
        lower = np.where(ks ** 2 % n != 0, 1 - frac, 1.0)
        viol += int(np.sum(best < lower - 1e-9))
        tested += len(ks)
        worst_ratio = min(worst_ratio, float(np.min(best * n)))  # best * n >= 1 claimed
    return tested, viol, exact_fail, worst_ratio

def check_dual(nv=200, maxnorm=60):
    """xi = projection of z in Z^3 onto v^perp, <z,v> = k; |xi|^2 = |z|^2 - k^2/n; alpha = <xi, sigma> = -k/n mod 1.
    Claim: |xi|^2 <= K^2/sqrt(n) with K^2 <= sqrt(n)/2 and xi not in L_v  =>  ||k/n|| >= 1/(sqrt(2)|v|)."""
    viol = 0; tested = 0
    for _ in range(nv):
        v = random_primitive(maxnorm)
        n = sum(x * x for x in v); sq = math.sqrt(n)
        K2 = sq / 2.0
        bound = K2 / sq  # = 1/2: |xi|^2 <= 1/2 in unscaled units
        # enumerate z in a box: |z|^2 <= k^2/n + 1/2 with k = <z,v>; z within radius ~ |k|/|v| + 1; use |z| <= R0
        R0 = int(maxnorm * 1.2) + 2
        rng = np.arange(-R0, R0 + 1)
        Z = np.array(np.meshgrid(rng, rng, rng, indexing='ij')).reshape(3, -1).T
        vv = np.array(v)
        k = Z @ vv
        xi2 = np.sum(Z * Z, axis=1) - k.astype(float) ** 2 / n
        sel = (xi2 <= bound + 1e-12) & (k % n != 0)
        kk = k[sel]
        dist = np.abs(kk / n - np.round(kk / n))
        tested += int(sel.sum())
        viol += int(np.sum(dist < 1 / (math.sqrt(2) * sq) - 1e-12))
    return tested, viol

def star_discrepancy_2d(pts):
    """crude star discrepancy on [0,1)^2 via a grid of test boxes (upper bound of the true value up to grid error)."""
    pts = np.asarray(pts); M = len(pts)
    grid = np.linspace(0, 1, 41)[1:]
    D = 0.0
    xs = np.sort(pts[:, 0])
    for a in grid:
        sel = pts[:, 0] < a
        ys = np.sort(pts[sel, 1])
        for b in grid:
            cnt = np.searchsorted(ys, b)
            D = max(D, abs(cnt / M - a * b))
    return D

def check_kronecker():
    out = []
    for v in [(31, 7, 2), (20, 20, 1), (33, 4, 0), (17, 23, 29)]:
        n = sum(x * x for x in v)
        w, b1, b2 = basis_Lv(v)
        l1 = math.sqrt(min(int(b1 @ b1), int(b2 @ b2)))
        vv = np.array(v, dtype=float)
        sigma = np.array(w, dtype=float) - vv / n
        B = np.stack([b1, b2]).astype(float)
        Ginv = np.linalg.inv(B @ B.T)
        for H in (10, 30, 100, 300):
            M = int(H * math.sqrt(n))
            m0 = random.randint(0, n - 1)
            ms = np.arange(m0, m0 + M)
            P = ms[:, None] * sigma[None, :]
            coords = ((P @ B.T) @ Ginv) % 1.0
            D = star_discrepancy_2d(coords)
            K = math.sqrt(H)
            bound = 1 / K + math.sqrt(2) * (K + n ** 0.25 * math.log(n) / l1) / H
            out.append((v, n, round(l1, 2), H, M, round(D, 4), round(bound, 3)))
    return out

if __name__ == '__main__':
    t, viol, ef, worst = check_dioph()
    print(f"Diophantine lemma: tested {t} pairs (v,k); violations of d^2 >= 1-{{k^2/n}} (or 1): {viol}; "
          f"non-integer |y|^2: {ef}; min of n*d^2 over all tested: {worst:.6f} (claim >= 1)")
    t2, v2 = check_dual()
    print(f"Dual lemma: tested {t2} characters with |xi|^2 <= 1/2, xi not in L_v; violations of ||k/n|| >= 1/(sqrt2 |v|): {v2}")
    print("Kronecker run m*sigma_v mod L_v: (v, n, l1(L_v), H, M, star discrepancy, ETK bound with K = sqrt H)")
    for row in check_kronecker():
        print(row)
