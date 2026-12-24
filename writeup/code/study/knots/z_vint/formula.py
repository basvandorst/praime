# Dual-square formula for the integer-window (and sieved) near field.
#  S^(z)_k = sum_{j in [x1,x2), j = 1 (4), (j,Q_z)=1} chi_k(j),  chi_k = (./k) Jacobi, k odd squarefree.
#  Gauss expansion + geometric sums:  S = (2/sqrt k) sum_{n>=1} chi_k(n) X_k(n),
#     A_k(n) = sum_{e | gcd(n,Q)} mu(e) e((n/e) c_e / k) D_e(n/(e k)),  X = Re A (k = 1 mod 4) or Im A (k = 3 mod 4),
#     c_e = (e mod 4) * 4^{-1} mod k,  D_e(t) = sum_{l = L1_e}^{L2_e - 1} e(l t)  (j = e (4 l + e mod 4) in the window).
#  Family average over squarefree k in a band:  E[chi_k(n n')] = rho(n n') if n n' is a square, else ~ 0, so
#     E[S^2] = (4/k) sum_{n n' = square} rho(n n') X_k(n) X_k(n')  (+ o(1)),  rho = prod_{q odd | n n'} q/(q+1).
# argv: x1 x2 tag M ngrid
import numpy as np, math, sys, json, time
from sympy import primerange, factorint, divisors
from sympy.functions.combinatorial.numbers import mobius
from common import *
x1, x2, tag, M, ngrid = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
bands = [(0.9, 1.1), (1.2, 2.0), (4.0, 5.5)]
zs = [2, 3, 5, 7, 11, 13]
xc, js = cell(x1, x2)
P = sum(1 for p in primerange(x1, x2) if p % 4 == 1)
Mz = {z: int(sieve_mask(js, z).sum()) for z in zs}
kmax = int(5.5 * xc) + 2
spf = spf_sieve(kmax)
# coprimality density g(t) = prod_{q odd | t} q/(q+1), t <= M
g = np.ones(M + 1)
for q in primerange(3, M + 1): g[q::q] *= q / (q + 1)
# square pairs (n, n') = (d a^2, d b^2), max <= M, with rho = g(n) g(n') / g(gcd)
sqf = [d for d in range(1, M + 1) if all(v == 1 for v in factorint(d).values())]
NN, NP, RHO = [], [], []
for d in sqf:
    amax = math.isqrt(M // d)
    a = np.arange(1, amax + 1); n = d * a * a
    n1, n2 = np.meshgrid(n, n, indexing="ij"); n1 = n1.ravel(); n2 = n2.ravel()
    NN.append(n1); NP.append(n2); RHO.append(g[n1] * g[n2] / g[np.gcd(n1, n2)])
NN = np.concatenate(NN); NP = np.concatenate(NP); RHO = np.concatenate(RHO)
MX = np.maximum(NN, NP)
cuts = [c for c in (300, 1000, 3000, 10000, 30000, 100000) if c <= M]
print(f"[{tag}] P={P} Mz={Mz} pairs={len(NN)}", flush=True)

def e(x): return np.exp(2j * np.pi * x)
def D(L1, N, t):
    # sum_{l=L1}^{L1+N-1} e(l t), t real array, exact geometric sum (t not integer)
    return e(L1 * t) * (e(N * t) - 1) / (e(t) - 1)

def window_e(ee):
    e4 = ee % 4
    L1 = -((-(x1 - ee * e4)) // (4 * ee))          # ceil((x1 - e e4)/(4e))
    L2 = -((-(x2 - ee * e4)) // (4 * ee))
    return L1, L2 - L1

def X_of(k, z, n):
    cls = k % 4
    Q = 1
    for q in primerange(3, z + 1): Q *= q
    inv4 = pow(4, -1, int(k))
    A = np.zeros(len(n), dtype=complex)
    for ee in divisors(Q):
        mu = int(mobius(ee)); e4 = ee % 4; c = (e4 * inv4) % k
        L1, N = window_e(ee)
        sel = (n % ee == 0)
        m = n[sel] // ee
        A[sel] += mu * e(m * c / k) * D(L1, N, m / k)
    return A.real if cls == 1 else A.imag

out = {"x1": x1, "x2": x2, "xc": xc, "P": P, "Mz": Mz, "M": M, "bands": {}}
t0 = time.time()
n_all = np.arange(1, M + 1, dtype=np.int64)
for (a, b) in bands:
    ks = odd_squarefree(int(a * xc), int(b * xc), spf)
    for cls in (1, 3):
        kk = ks[ks % 4 == cls]; kk = kk[np.linspace(0, len(kk) - 1, min(ngrid, len(kk))).astype(int)]
        res = {}
        for z in zs:
            ES = np.zeros((len(kk), len(cuts)))
            for i, k in enumerate(kk):
                X = X_of(int(k), z, n_all)
                prod = RHO * X[NN - 1] * X[NP - 1]
                for ci, c in enumerate(cuts): ES[i, ci] = (4.0 / k) * prod[MX <= c].sum()
            Vc = [(P / Mz[z]) ** 2 * ES[:, ci].mean() / P - P / Mz[z] for ci in range(len(cuts))]
            raw = ES[:, -1].mean() / Mz[z] - 1
            res[z] = {"V_by_cut": Vc, "raw": raw, "V": Vc[-1], "kstd": float(ES[:, -1].std() / Mz[z])}
            print(f"[{tag}] band [{a},{b}] class {cls} z={z}: V(cut)=" + " ".join(f"{v:+.4f}" for v in Vc) + f"  raw={raw:+.4f} t={time.time()-t0:.0f}s", flush=True)
        out["bands"][f"{a}-{b}|{cls}"] = {"nk": len(kk), "res": res}
json.dump(out, open(f"formula_{tag}.json", "w"), indent=1)
