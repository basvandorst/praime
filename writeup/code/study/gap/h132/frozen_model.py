#!/usr/bin/env python3
"""gapH132 (loop 863): model prediction of the frozen-direction deficit at Y = g^2 r.
Directions (q, p') primitive, p' >= q, tangent x_v = sqrt(Y q/p') in (z, A]; lambda = 2 n^{3/2}/sqrt(Y), n = q p'.
Frozen iff r q p' is a square: q = r1 a^2, p' = r2 b^2, r = r1 r2, gcd(r1 a, r2 b) = 1; then G = 2 g r a b is an integer
and the depth phase is phi = 0 exactly.  Deficit per frozen direction: f(lambda, s; 0) - P_v, P_v = mean over phi.
Profile in j (Y = g^2 r + j): phi_j = {-2 sqrt(n (Y+j))}.  f from h120/hullmodel.py (copied, exact union-of-arcs).
usage: frozen_model.py g r [jmax]  -> prints total predicted deficit and per-x-octave split; writes json.
"""
import sys, math, json
import numpy as np
from math import gcd, isqrt

def union_measure(iv):
    iv = sorted(iv); tot = 0.0; cur_a = None; cur_b = -1e9
    for a, b in iv:
        if b <= a: continue
        if a > cur_b:
            if cur_a is not None: tot += cur_b - cur_a
            cur_a, cur_b = a, b
        else: cur_b = max(cur_b, b)
    if cur_a is not None: tot += cur_b - cur_a
    return tot

def arc_pieces(c, h):
    c = c % 1.0; out = []
    lo, hi = c - h, c + h
    out.append((max(lo, 0.0), min(hi, 1.0)))
    if lo < 0: out.append((lo + 1.0, 1.0))
    if hi > 1: out.append((0.0, hi - 1.0))
    return out

def f_exact(lam, s, phi, n=None):
    j = 0
    while True:
        d = j + phi
        W = math.sqrt(8 * d / lam + ((d / n) ** 2 if n else 0.0))
        if W >= 1: break
        j += 1
    if W >= 2: Bp = [(0.0, 1.0)]
    else: Bp = arc_pieces(-j * s + 0.5, (W - 1) / 2)
    if j == 0: return min(1.0, W - 1)
    pieces = []
    for i in range(j):
        d = i + phi
        Wi = math.sqrt(8 * d / lam + ((d / n) ** 2 if n else 0.0))
        Ai = arc_pieces(-i * s, Wi / 2)
        for (a, b) in Ai:
            for (c, e) in Bp:
                lo, hi = max(a, c), min(b, e)
                if hi > lo: pieces.append((lo, hi))
    return sum(e - c for c, e in Bp) - union_measure(pieces)

NPHI = 96
pg = (np.arange(NPHI) + 0.5) / NPHI
LAMBDA = 40.0

def factor_pairs(r):
    """all (r1, r2) with r1 r2 = r"""
    return [(d, r // d) for d in range(1, r + 1) if r % d == 0]

def frozen_dirs(g, r):
    Y = g * g * r
    z = int(round(Y ** (1 / 3))); A = isqrt(Y)
    n_max = (LAMBDA * math.sqrt(Y) / 2) ** (2 / 3)
    out = []
    for r1, r2 in factor_pairs(r):
        amax = isqrt(int(n_max // r1)) + 1
        for a in range(1, amax + 1):
            q = r1 * a * a
            if q * q > n_max: break
            bmax = isqrt(int(n_max // (q * r2))) + 1
            for b in range(1, bmax + 1):
                p = r2 * b * b
                if p < q or q * p > n_max: continue
                if gcd(q, p) != 1: continue
                xv = math.sqrt(Y * q / p)
                if not (z < xv <= A): continue
                n = q * p
                lam = 2 * n ** 1.5 / math.sqrt(Y)
                s = (pow(p, -1, q) / q) if q > 1 else 0.0
                out.append((q, p, n, lam, s, xv))
    return out, z, A

def predict(g, r, js=(0,)):
    dirs, z, A = frozen_dirs(g, r)
    Y = g * g * r
    rows = []
    tot = {j: 0.0 for j in js}
    for q, p, n, lam, s, xv in dirs:
        Pv = float(np.mean([f_exact(lam, s, ph, n) for ph in pg]))
        d0 = f_exact(lam, s, 0.0, n) - Pv
        rows.append(dict(q=q, p=p, n=n, lam=lam, s=s, x=xv, oct=math.log2(xv / z), P=Pv, d0=d0))
        for j in js:
            if j == 0: tot[j] += d0
            else:
                G = 2 * math.sqrt(n * (Y + j))
                phi = (-G) % 1.0
                tot[j] += f_exact(lam, s, phi, n) - Pv
    return rows, tot, z, A

if __name__ == "__main__":
    g = int(sys.argv[1]); r = int(sys.argv[2]); jmax = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    js = list(range(-jmax, jmax + 1)) if jmax else [0]
    rows, tot, z, A = predict(g, r, js)
    Y = g * g * r
    T = Y ** (1 / 6)
    octs = {}
    for row in rows:
        k = int(row["oct"]); octs[k] = octs.get(k, 0.0) + row["d0"]
    print(f"Y={Y} g={g} r={r} z={z} A={A} T={T:.2f} frozen dirs={len(rows)} predicted deficit at j=0: {tot[0]:.2f} = {tot[0]/T:.3f} T")
    print("per x-octave (log2(x/z)):", {k: round(v, 2) for k, v in sorted(octs.items())})
    top = [row for row in rows if row["x"] > A - 3 * math.sqrt(A)]
    print("directions with x_v in [A - 3 sqrt A, A]:", len(top), "deficit there", round(sum(t["d0"] for t in top), 2))
    json.dump(dict(Y=Y, g=g, r=r, z=z, A=A, T=T, rows=rows, profile={str(j): v for j, v in tot.items()}, octaves=octs),
              open(f"model_{g}_{r}.json", "w"))
