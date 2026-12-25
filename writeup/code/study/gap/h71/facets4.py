#!/usr/bin/env python3
"""Exact per-direction facet count for conv(rB cap Z^4), B the unit 4-ball.
Facet with primitive outward normal v iff the first non-empty lattice hyperplane <x,v> = m
(m = floor(r|v|), floor(r|v|)-1, ...) meeting the open ball holds >= 4 affinely independent points.
Uses the hyperoctahedral symmetry: representatives 0 <= v1 <= v2 <= v3 <= v4 with multiplicity.
usage: facets4.py r numin [hist]      (r real; cut at nu = r^1.5/|v|^2.5 >= numin)
"""
import sys, math, itertools
import numpy as np
from math import gcd

def egcd(a, b):
    if b == 0:
        return (1 if a >= 0 else -1, 0, abs(a))
    x1, y1, g = egcd(b, a % b)
    return (y1, x1 - (a // b) * y1, g)

def unimodular_for(v):
    """U (4x4 integer, det +-1) with v @ U = (1,0,0,0). Columns 1..3 span L_v, column 0 is w."""
    U = np.eye(4, dtype=object)
    row = [int(x) for x in v]
    # successive column operations to clear row[1..3] into row[0]
    for i in range(1, 4):
        a, b = row[0], row[i]
        if b == 0:
            continue
        x, y, g = egcd(a, b)  # x a + y b = g
        # new col0 = x*col0 + y*coli ; new coli = (-b/g)*col0 + (a/g)*coli  (det = (x a + y b)/g = 1)
        c0 = U[:, 0].copy(); ci = U[:, i].copy()
        U[:, 0] = x * c0 + y * ci
        U[:, i] = (-b // g) * c0 + (a // g) * ci
        row[0], row[i] = g, 0
    if row[0] < 0:
        U[:, 0] = -U[:, 0]; row[0] = -row[0]
    assert row[0] == 1
    return U

def lll(B, delta=0.99):
    """LLL on rows of integer matrix B (small entries); returns reduced rows (int64)."""
    B = [np.array(r, dtype=np.int64) for r in B]
    n = len(B)
    def gso(B):
        Bs = []; mu = np.zeros((n, n))
        for i in range(n):
            v = B[i].astype(float)
            for j in range(i):
                mu[i, j] = np.dot(B[i], Bs[j]) / np.dot(Bs[j], Bs[j])
                v = v - mu[i, j] * Bs[j]
            Bs.append(v)
        return Bs, mu
    Bs, mu = gso(B); k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            q = round(mu[k, j])
            if q:
                B[k] = B[k] - q * B[j]; Bs, mu = gso(B)
        if np.dot(Bs[k], Bs[k]) >= (delta - mu[k, k - 1] ** 2) * np.dot(Bs[k - 1], Bs[k - 1]):
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]; Bs, mu = gso(B); k = max(k - 1, 1)
    return B

def direction_data(v):
    U = unimodular_for(v)
    w = np.array([int(x) for x in U[:, 0]], dtype=np.int64)
    K = lll([[int(x) for x in U[:, i]] for i in range(1, 4)])
    K = np.array(K, dtype=np.int64)            # 3 x 4, rows span L_v
    assert np.all(K @ np.array(v, dtype=np.int64) == 0) and int(w @ np.array(v, dtype=np.int64)) == 1
    return w, K

def facet_dir(r, v, w, K, maxj=100000):
    """returns (is_facet, jfirst, npts)"""
    v = np.array(v, dtype=np.int64); n = int(v @ v); r2 = r * r
    nv = math.sqrt(n)
    G = (K @ K.T).astype(float); Ginv = np.linalg.inv(G)
    half = np.sqrt(np.diag(Ginv))             # box half-widths per unit radius
    m0 = math.floor(r * nv)
    for j in range(maxj):
        m = m0 - j
        rho2 = r2 - m * m / n
        if rho2 <= 0:
            return (False, j, 0)
        rho = math.sqrt(rho2)
        x0 = m * w
        d = (m / n) * v.astype(float) - x0.astype(float)   # centre minus base point
        c = Ginv @ (K @ d)                                  # centre coords
        lo = np.floor(c - rho * half - 1e-9).astype(int); hi = np.ceil(c + rho * half + 1e-9).astype(int)
        rng = [np.arange(lo[i], hi[i] + 1) for i in range(3)]
        C = np.array(np.meshgrid(*rng, indexing='ij')).reshape(3, -1).T   # candidates
        X = x0[None, :] + C @ K
        inside = (X * X).sum(1) < r2 * (1 - 1e-12)
        cnt = int(inside.sum())
        if cnt > 0:
            P = C[inside]
            if cnt < 4:
                return (False, j, cnt)
            D = (P[1:] - P[0]).astype(float)
            rk = np.linalg.matrix_rank(D, tol=1e-6)
            return (rk == 3, j, cnt)
    return (False, -1, 0)

def multiplicity(v):
    nz = sum(1 for x in v if x != 0)
    perms = 24
    for val in set(v):
        c = v.count(val); perms //= math.factorial(c)
    return perms * (2 ** nz)

def reps(vmax2):
    V = int(math.isqrt(vmax2))
    for v4 in range(1, V + 1):
        for v3 in range(0, v4 + 1):
            for v2 in range(0, v3 + 1):
                for v1 in range(0, v2 + 1):
                    n = v1*v1 + v2*v2 + v3*v3 + v4*v4
                    if n > vmax2: continue
                    if gcd(gcd(v1, v2), gcd(v3, v4)) != 1: continue
                    yield (v1, v2, v3, v4), n

def run(r, numin, hist=False):
    vmax = (r ** 1.5 / numin) ** 0.4
    vmax2 = int(vmax * vmax)
    tot = 0; ndir = 0; byn = {}
    for v, n in reps(vmax2):
        w, K = direction_data(v)
        f, j, c = facet_dir(r, v, w, K)
        mult = multiplicity(list(v)); ndir += mult
        if f:
            tot += mult; byn[n] = byn.get(n, 0) + mult
    return tot, ndir, vmax2, byn

if __name__ == '__main__':
    r = float(sys.argv[1]); numin = float(sys.argv[2])
    tot, ndir, vmax2, byn = run(r, numin, len(sys.argv) > 3)
    Om = 2 * math.pi ** 2 * r ** 2.4
    print(f"RES r={r} numin={numin} vmax2={vmax2} ndir={ndir} f3={tot} f3/Omega4={tot/Om:.5f}")
    if len(sys.argv) > 3:
        for n in sorted(byn): print("HIST", n, byn[n])
