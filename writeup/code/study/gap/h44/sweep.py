"""Sweep r = sqrt(n) over a window of n; record f2/Omega, f0, number of lattice points on the sphere."""
import sys, json, numpy as np, time
sys.path.insert(0, ".")
from hull3 import surface_points, fvector
from math import pi, isqrt

def r3(n):
    c = 0
    m = isqrt(n)
    for x in range(-m, m + 1):
        rem = n - x * x
        k = isqrt(rem)
        for y in range(-k, k + 1):
            z2 = rem - y * y
            z = isqrt(z2)
            if z * z == z2:
                c += 1 if z == 0 else 2
    return c

n0, n1, step = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
out = []
t0 = time.time()
for n in range(n0, n1, step):
    r = np.sqrt(n)
    P = surface_points(r)
    f0, f1, f2, _ = fvector(P)
    aff = 4 * pi * r ** 1.5
    rep = r3(n)
    out.append(dict(n=n, r=float(r), f0=f0, f2=f2, ratio=f2 / aff, on_sphere=rep, n_mod_8=n % 8))
    print(f"n={n} r={r:.3f} f0={f0} f2={f2} f2/Omega={f2/aff:.4f} f0/Omega={f0/aff:.4f} r3={rep} n%8={n%8}", flush=True)
json.dump(out, open(f"sweep_{n0}_{n1}_{step}.json", "w"))
a = np.array([d["ratio"] for d in out]); rep = np.array([d["on_sphere"] for d in out]); m8 = np.array([d["n_mod_8"] for d in out])
print(f"mean f2/Omega = {a.mean():.4f} +- {a.std(ddof=1)/np.sqrt(len(a)):.4f}, sd {a.std(ddof=1):.4f}, N={len(a)}  ({time.time()-t0:.0f}s)")
print(f"  n%8==7 (no points on sphere): mean {a[m8==7].mean():.4f} (N={np.sum(m8==7)})")
print(f"  r3 == 0: mean {a[rep==0].mean():.4f} N={np.sum(rep==0)}; r3 > 0: mean {a[rep>0].mean():.4f} N={np.sum(rep>0)}")
print(f"  corr(ratio, r3) = {np.corrcoef(a, rep)[0,1]:.3f}")
