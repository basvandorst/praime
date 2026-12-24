# Dual-square formula for the integer-window and sieved near field, with the Moebius structure made explicit.
#  S^(z)_k = sum_{e | Q_z} mu(e) chi_k(e) S_e(k),   S_e(k) = sum_{j' = e mod 4, j' in [x1/e, x2/e)} chi_k(j')   (j = e j'),
#  S_e(k) = (2/sqrt k) sum_{m=1}^{(k-1)/2} chi_k(m) X_e(m),  X_e = Re/Im of e(m c_e/k) D_e(m/k)  (exact, Gauss sum).
#  E[S^(z)^2] = (4/k) sum_{e,e'} mu(e) mu(e') sum_{m m' e e' = square} rho(m m' e e') X_e(m) X_e'(m')  (+ o(1)).
# argv: x1 x2 tag M ngrid zmax
import numpy as np, math, sys, json, time
from sympy import primerange, factorint, divisors
from sympy.functions.combinatorial.numbers import mobius
from common import *
x1, x2, tag, M, ngrid, zmax = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
bands = [(0.9, 1.1), (1.2, 2.0), (4.0, 5.5)]
zs = [z for z in [2, 3, 5, 7, 11, 13] if z <= zmax]
xc, js = cell(x1, x2)
P = sum(1 for p in primerange(x1, x2) if p % 4 == 1)
Mz = {z: int(sieve_mask(js, z).sum()) for z in zs}
kmax = int(5.5 * xc) + 2
spf = spf_sieve(kmax)
g = np.ones(M + 1)
for q in primerange(3, M + 1): g[q::q] *= q / (q + 1)
def gval(t):
    r = 1.0
    for q in factorint(int(t)):
        if q > 2: r *= q / (q + 1)
    return r
def sqfree(t): return all(v == 1 for v in factorint(t).values())
sqf_all = np.array([d for d in range(1, M + 1) if sqfree(d)], dtype=np.int64)
Qmax = 1
for q in primerange(3, zmax + 1): Qmax *= q
# pair lists per squarefree s | Qmax: (m, m') = (g u a^2, g v b^2), u v = s, g squarefree coprime to s
pairs = {}
for s in divisors(Qmax):
    L1, L2 = [], []
    for u in divisors(s):
        v = s // u
        for gg in sqf_all:
            if math.gcd(int(gg), s) != 1 or gg * u > M or gg * v > M: continue
            a = np.arange(1, math.isqrt(M // (gg * u)) + 1); b = np.arange(1, math.isqrt(M // (gg * v)) + 1)
            m1, m2 = np.meshgrid(gg * u * a * a, gg * v * b * b, indexing="ij")
            L1.append(m1.ravel()); L2.append(m2.ravel())
    pairs[s] = (np.concatenate(L1), np.concatenate(L2))
print(f"[{tag}] P={P} Mz={Mz} pairs(s=1)={len(pairs[1][0])}", flush=True)

def e(x): return np.exp(2j * np.pi * x)
def D(L1, N, t): return e(L1 * t) * (e(N * t) - 1) / (e(t) - 1)
def window_e(ee):
    e4 = ee % 4
    L1 = -((-(x1 - ee * e4)) // (4 * ee)); L2 = -((-(x2 - ee * e4)) // (4 * ee))
    return L1, L2 - L1
m_all = np.arange(1, M + 1, dtype=np.int64)
def X_e(k, ee):
    inv4 = pow(4, -1, int(k)); e4 = ee % 4; c = (e4 * inv4) % k
    L1, N = window_e(ee)
    A = e(m_all * c / k) * D(L1, N, m_all / k)
    return A.real if k % 4 == 1 else A.imag

# per z: list of (e, e', mu mu', m-index, m'-index, rho)
plan = {}
for z in zs:
    Q = 1
    for q in primerange(3, z + 1): Q *= q
    items = []
    for ee in divisors(Q):
        for ep in divisors(Q):
            s = ee * ep // math.gcd(ee, ep) ** 2
            m1, m2 = pairs[s]
            mm = m1 * m2
            rho = g[m1] * g[m2] / g[np.gcd(m1, m2)] * gval(ee * ep) / np.array([gval(math.gcd(int(ee * ep), int(t))) for t in np.unique(mm)])[np.unique(mm, return_inverse=True)[1]]
            items.append((ee, ep, int(mobius(ee)) * int(mobius(ep)), m1 - 1, m2 - 1, rho))
    plan[z] = items

out = {"x1": x1, "x2": x2, "xc": xc, "P": P, "Mz": Mz, "M": M, "bands": {}}
t0 = time.time()
for (a, b) in bands:
    ks = odd_squarefree(int(a * xc), int(b * xc), spf)
    for cls in (1, 3):
        kk = ks[ks % 4 == cls]; kk = kk[np.linspace(0, len(kk) - 1, min(ngrid, len(kk))).astype(int)]
        res = {}
        Xcache = {}
        for z in zs:
            ES = np.zeros(len(kk))
            for i, k in enumerate(kk):
                k = int(k)
                if k not in Xcache: Xcache[k] = {}
                tot = 0.0
                for (ee, ep, mu, i1, i2, rho) in plan[z]:
                    for t in (ee, ep):
                        if t not in Xcache[k]: Xcache[k][t] = X_e(k, t)
                    tot += mu * np.dot(rho * Xcache[k][ee][i1], Xcache[k][ep][i2])
                ES[i] = 4.0 / k * tot
            V = (P / Mz[z]) ** 2 * ES.mean() / P - P / Mz[z]
            raw = ES.mean() / Mz[z] - 1
            res[z] = {"V": float(V), "raw": float(raw), "kstd": float(ES.std() / Mz[z])}
            print(f"[{tag}] band [{a},{b}] class {cls} z={z}: V={V:+.4f} raw={raw:+.4f} (k-spread {ES.std()/Mz[z]:.3f})  t={time.time()-t0:.0f}s", flush=True)
        out["bands"][f"{a}-{b}|{cls}"] = {"nk": len(kk), "res": res}
json.dump(out, open(f"formula2_{tag}_M{M}.json", "w"), indent=1)
