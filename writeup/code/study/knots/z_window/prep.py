# Predictions for the window test (no Legendre symbol of any prime is computed here).
# Windows relative to each modulus k: W_a(k) = [k(1-a/2), k(1+a/2)), a in A; plus L = [0, 4k) (lattice-complete for j = 1 mod 4).
# (i) exact dual-square formula (z_vint/formula2 structure) for the integer window (z=2) and sieved z=3,5,7, per class, per window;
# (ii) HL Goldbach term chi(-1) E[C_HL]/P - [even] 2P/k, with C_HL from the window's prime positions and the singular series;
# (iii) HL square-shift own term 1.0790 (E N1)^2 / P (PNT density 2/ln), class 1 only.
import numpy as np, math, sys, json, time
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor, odd_squarefree
from sympy import primerange, factorint, divisors
from sympy.functions.combinatorial.numbers import mobius
XC = 350000; A = [0.1, 0.2, 0.3, 0.5, 1.0, 1.5, 2.0]; WIN = [("a%.1f" % a, a) for a in A] + [("L", None)]
M = int(sys.argv[1]) if len(sys.argv) > 1 else 3000; NG = int(sys.argv[2]) if len(sys.argv) > 2 else 60
zs = [2, 3, 5, 7]; zmax = 7
spf = spf_sieve(int(1.06 * XC) + 2)
ks_all = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)
primes = np.array([p for p in primerange(5, int(4.2 * XC) + 10) if p % 4 == 1], dtype=np.int64)
isp = np.zeros(int(4.2 * XC) + 20, dtype=bool); isp[primes] = True
C2 = 0.6601618158468696
def sing(n):
    r = 2 * C2
    for q in factor(n, spf if n <= len(spf) - 1 else None) if n <= len(spf) - 1 else factorint(n):
        if q > 2: r *= (q - 1) / (q - 2)
    return r
def bounds(k, name, a):
    if name == "L": return 0, 4 * k
    return int(math.ceil(k * (1 - a / 2))), int(math.ceil(k * (1 + a / 2)))
F_HL = 1.0
for q in primerange(5, 200000):
    if q % 4 == 1: F_HL *= 1 + 1 / (q - 1) ** 2

# ---- (i) exact formula machinery (from formula2.py, window per k) ----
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
pairs = {}
for s in divisors(Qmax):
    L1, L2 = [], []
    for u in divisors(s):
        v = s // u
        for gg in sqf_all:
            if math.gcd(int(gg), s) != 1 or gg * u > M or gg * v > M: continue
            a_ = np.arange(1, math.isqrt(M // (gg * u)) + 1); b_ = np.arange(1, math.isqrt(M // (gg * v)) + 1)
            m1, m2 = np.meshgrid(gg * u * a_ * a_, gg * v * b_ * b_, indexing="ij")
            L1.append(m1.ravel()); L2.append(m2.ravel())
    pairs[s] = (np.concatenate(L1), np.concatenate(L2))
plan = {}
for z in zs:
    Q = 1
    for q in primerange(3, z + 1): Q *= q
    items = []
    for ee in divisors(Q):
        for ep in divisors(Q):
            s = ee * ep // math.gcd(ee, ep) ** 2
            m1, m2 = pairs[s]; mm = m1 * m2
            u, inv = np.unique(mm, return_inverse=True)
            rho = g[m1] * g[m2] / g[np.gcd(m1, m2)] * gval(ee * ep) / np.array([gval(math.gcd(int(ee * ep), int(t))) for t in u])[inv]
            items.append((ee, ep, int(mobius(ee)) * int(mobius(ep)), m1 - 1, m2 - 1, rho))
    plan[z] = items
m_all = np.arange(1, M + 1, dtype=np.int64)
def e(x): return np.exp(2j * np.pi * x)
def X_e(k, ee, x1, x2):
    inv4 = pow(4, -1, int(k)); e4 = ee % 4; c = (e4 * inv4) % k
    L1 = -((-(x1 - ee * e4)) // (4 * ee)); L2 = -((-(x2 - ee * e4)) // (4 * ee)); N = L2 - L1
    t = m_all / k
    Aa = e(m_all * c / k) * e(L1 * t) * (e(N * t) - 1) / (e(t) - 1)
    return Aa.real if k % 4 == 1 else Aa.imag
def Mz_count(x1, x2, z):
    # number of j = 1 mod 4 in [x1, x2) coprime to odd primes <= z (exact by inclusion-exclusion)
    Q = 1
    for q in primerange(3, z + 1): Q *= q
    tot = 0
    for d in divisors(Q):
        e4 = d % 4
        L1 = -((-(x1 - d * e4)) // (4 * d)); L2 = -((-(x2 - d * e4)) // (4 * d))
        tot += int(mobius(d)) * (L2 - L1)
    return tot

out = {"XC": XC, "M": M, "NG": NG, "windows": {}}
t0 = time.time()
for name, a in WIN:
    for cls in (1, 3):
        kk = ks_all[ks_all % 4 == cls]; kk = kk[np.linspace(0, len(kk) - 1, min(NG, len(kk))).astype(int)]
        rec = {"formula": {}, "P": [], "G": [], "Q": [], "twoPk": []}
        ES = {z: np.zeros(len(kk)) for z in zs}; Mzs = {z: np.zeros(len(kk)) for z in zs}
        for i, k in enumerate(kk):
            k = int(k); x1, x2 = bounds(k, name, a)
            Xc = {}
            for z in zs:
                tot = 0.0
                for (ee, ep, mu, i1, i2, rho) in plan[z]:
                    for tt in (ee, ep):
                        if tt not in Xc: Xc[tt] = X_e(k, tt, x1, x2)
                    tot += mu * np.dot(rho * Xc[ee][i1], Xc[ep][i2])
                ES[z][i] = 4.0 / k * tot; Mzs[z][i] = Mz_count(x1, x2, z)
            # HL terms from the window's primes
            pw = primes[(primes >= x1) & (primes < x2)]; P = len(pw); rec["P"].append(P)
            qq = 2 * k - pw; ok = (qq >= max(x1, 5)) & (qq < x2)
            CH = sing(2 * k) * (1.0 / np.log(qq[ok])).sum() if ok.any() else 0.0
            sgn = 1 if cls == 1 else -1
            rec["G"].append((sgn * CH - (2.0 * P * P / k if cls == 1 else 0.0)) / P)
            rec["twoPk"].append(2.0 * P / k)
            if cls == 1:
                mm = np.arange(2, int(math.sqrt(max(x2 - k, k - x1)) ) + 2, 2); E1 = 0.0
                v = k + mm * mm; v = v[v < x2]; E1 += (2 / np.log(v)).sum()
                v = k - mm * mm; v = v[(v >= x1) & (v >= 5)]; E1 += (2 / np.log(v)).sum()
                rec["Q"].append(F_HL * E1 * E1 / P)
            else: rec["Q"].append(0.0)
        for z in zs:
            Mz = Mzs[z]
            # V_z = E[S^2]/Mz - 1 (raw normalisation, used throughout here) and the z_vint normalisation needs P: report raw
            rec["formula"][z] = float(np.mean(ES[z] / Mz) - 1)
        for key in ("P", "G", "Q", "twoPk"): rec[key] = float(np.mean(rec[key]))
        out["windows"][f"{name}|{cls}"] = rec
        print(f"{name} class {cls}: P={rec['P']:.0f} G={rec['G']:+.4f} Q={rec['Q']:+.4f} 2P/k={rec['twoPk']:.4f} | formula raw V: " + " ".join(f"z{z}={rec['formula'][z]:+.4f}" for z in zs), f" t={time.time()-t0:.0f}s", flush=True)
json.dump(out, open("pred.json", "w"), indent=1)
