# Pair counts D_j(c) by degree, uniform fibres, near-divisor identity, structure of the core. Usage: run2.py q nlist
import sys, itertools, json, time
import numpy as np
from collections import Counter, defaultdict
from lib_h3 import *
q = int(sys.argv[1]); ns = [int(v) for v in sys.argv[2].split(",")]
out = {}

def cls_index(c, q):
    e = 0
    for i, ci in enumerate(c): e += ci * q ** i
    return e

def gtable(q, m):
    N = q ** m; e = np.arange(N); Dg = np.zeros((N, m), dtype=np.int64)
    for i in range(m): Dg[:, i] = e % q; e //= q
    T = np.zeros((N, N), dtype=np.int64)
    for i in range(m):
        c = Dg[:, i][:, None] + Dg[:, i][None, :]
        for j in range(i): c = c + Dg[:, j][:, None] * Dg[:, i - 1 - j][None, :]
        T += (c % q) * q ** i
    return T

def hist(q, d, m):
    """class histogram of monics of degree d (as array over class index)."""
    N = q ** m; H = np.zeros(N, dtype=np.int64)
    if d == 0: H[0] = 1; return H
    if d >= m: H[:] = q ** (d - m); return H
    for a in monics(q, d): H[cls_index(cls(a, m), q)] += 1
    return H

for n in ns:
    for m in range(n // 2 + 1, n):
        t0 = time.time(); N = q ** m; T = gtable(q, m)
        inv = np.zeros(N, dtype=np.int64)
        for e in range(N): inv[e] = np.nonzero(T[e] == 0)[0][0]
        Dj = {}
        for j in range(0, n + 1):
            A = hist(q, j, m); B = hist(q, n - j, m)
            D = np.zeros(N, dtype=np.int64)
            for ca in np.nonzero(A)[0]:
                D += A[ca] * B[T[inv[ca]]]      # c -> c * ca^{-1}
            Dj[j] = D
        k = n - m
        unif = all((Dj[j] == q ** k).all() for j in range(n + 1) if j >= m or n - j >= m)
        core = [j for j in range(n + 1) if k < j < m]
        Dtot = sum(Dj.values())
        # near-divisor identity on a sample of classes: D_j(c) = #{a deg j : deg(g mod a) < k}
        nd_ok = 0; nd_tot = 0
        rng = np.random.default_rng(1)
        sample = rng.choice(N, size=min(N, 12), replace=False)
        for e in sample:
            c = []; ee = int(e)
            for i in range(m): c.append(ee % q); ee //= q
            g = [0] * (n + 1); g[n] = 1
            for i in range(1, m + 1): g[n - i] = c[i - 1]
            g = tuple(g)
            for j in core:
                cnt = 0
                for a in monics(q, j):
                    R = divmod_(g, a, q)[1]
                    if deg(R) < k: cnt += 1
                nd_tot += 1; nd_ok += (cnt == Dj[j][e])
        # structure
        rec = {"q": q, "n": n, "m": m, "h": q ** k, "uniform_outside_core": bool(unif), "core_j": core,
               "near_divisor_checks": [int(nd_ok), int(nd_tot)],
               "distinct_Dj": {j: int(len(np.unique(Dj[j]))) for j in core},
               "distinct_D": int(len(np.unique(Dtot))),
               "D_mod4_hist": {int(v): int(c) for v, c in zip(*np.unique(Dtot % 4, return_counts=True))},
               "Dj_mean_over_qk": {j: float(Dj[j].mean() / q ** k) for j in core},
               "Dj_std_over_sqrt": {j: float(Dj[j].std() / q ** (k / 2)) for j in core},
               "Dj_values": {j: sorted(int(v) for v in np.unique(Dj[j])) for j in core if len(np.unique(Dj[j])) <= 12},
               "time": round(time.time() - t0, 1)}
        # affine orbits: t -> lam t + beta acts on classes; count orbits and check D constant on them
        if N <= 4096:
            idx_of = lambda c: cls_index(c, q)
            def act(c, lam, beta):
                g = [0] * (n + 1); g[n] = 1
                for i in range(1, m + 1): g[n - i] = c[i - 1]
                # f(lam t + beta) then make monic
                h = ()
                base = (beta % q, lam % q)
                pw = (1,)
                for kk in range(n + 1):
                    if g[kk]:
                        term = tuple((g[kk] * v) % q for v in pw)
                        h = tuple((x + y) % q for x, y in itertools.zip_longest(h, term, fillvalue=0))
                    pw = mul(pw, base, q)
                h = trim(h); lead = pow(h[-1], -1, q); h = tuple((v * lead) % q for v in h)
                return cls(h, m)
            seen = np.zeros(N, dtype=bool); orbits = 0; const = True
            for e in range(N):
                if seen[e]: continue
                orbits += 1
                c = []; ee = e
                for i in range(m): c.append(ee % q); ee //= q
                c = tuple(c); vals = set()
                for lam in range(1, q):
                    for beta in range(q):
                        e2 = cls_index(act(c, lam, beta), q); seen[e2] = True; vals.add(int(Dtot[e2]))
                if len(vals) > 1: const = False
            rec["affine_orbits"] = orbits; rec["D_constant_on_orbits"] = const
        out["%d_%d" % (n, m)] = rec
        print(json.dumps(rec), flush=True)
json.dump(out, open("run2_q%d.json" % q, "w"), indent=1)
