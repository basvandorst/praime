# Corrected derived rule (sigma-rule): on arc (u,v) the condition (uk+t) = 0 mod v fixes k mod v_odd, hence chi_k(v_odd) is
# determined; only the free part n_red = 2^(a+a') t t' is averaged:  E chi_k(m)chi_k(m') = chi_k(v_o v_o') rho'(|n_red|) 1[square] (sign for class 3),
# rho'(s^2) = prod_{q | s odd, q not | v_o v_o'} q/(q+1).  Pairs with gcd(k, v_o v_o') > 1 are taken exactly and reported apart.
# argv: x1 x2 cls nk seed V T
import numpy as np, math, sys, time
from sympy import primerange
from common import *
x1, x2, cls, nk, seed, V, T = [int(a) for a in sys.argv[1:8]]
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
pset = set(primes.tolist())
spf = spf_sieve(int(1.1 * xc) + 2)
rng = np.random.default_rng(seed)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf)
arcs = [(u, v) for v in range(1, V + 1) for u in range(0, v // 2 + 1) if math.gcd(u, v) == 1 and 2 * u <= v]
def oddpart(v):
    while v % 2 == 0: v //= 2
    return v
def twoexp(v):
    a = 0
    while v % 2 == 0: v //= 2; a += 1
    return a
odd_primes = list(primerange(3, 2 * T * V + 2))
def rho_prime(s, excl):  # s>=1 int, excl: set of odd primes to exclude
    r = 1.0; x = s
    for q in odd_primes:
        if q * q > x: break
        if x % q == 0:
            if q not in excl: r *= q / (q + 1)
            while x % q == 0: x //= q
    if x > 2 and x not in excl: r *= x / (x + 1)
    return r
def major_sets(k):
    M, Tt, Vv, Ai = [], [], [], []
    half = (k - 1) // 2
    for ai, (u, v) in enumerate(arcs):
        lo = u * k - T; hi = u * k + T
        mlo = -((-lo) // v); mhi = hi // v
        mm = np.arange(max(mlo, 1), min(mhi, half) + 1, dtype=np.int64)
        if len(mm) == 0: continue
        M.append(mm); Tt.append(mm * v - u * k); Vv.append(np.full(len(mm), v)); Ai.append(np.full(len(mm), ai))
    M = np.concatenate(M); Tt = np.concatenate(Tt); Vv = np.concatenate(Vv); Ai = np.concatenate(Ai)
    assert len(np.unique(M)) == len(M)
    return M, Tt, Vv, Ai
pool = ks[ks % 4 == cls]; nk = min(nk, len(pool))
kk = np.sort(rng.choice(pool, nk, replace=False))
# cache of rho' by (s, excl-key)
rho_cache = {}
def jac_small(n, k, spf):  # chi_k(n) for small positive n via tables
    return int(jacobi_col(k, np.array([n], dtype=np.int64), spf)[0])
rows = []; vv_ex = {}; vv_der = {}; t0 = time.time()
for k in kk:
    k = int(k); half = (k - 1) // 2
    cnt = np.bincount(primes % k, minlength=k).astype(np.float64)
    W = np.conj(np.fft.fft(cnt)); X = (W.real if cls == 1 else W.imag)[1:half + 1]
    chi = jacobi_col(k, np.arange(1, half + 1, dtype=np.int64), spf).astype(np.float64)
    S = int(jacobi_col(k, primes, spf).astype(np.int64).sum())
    C = sum(1 for p in primes if (2 * k - p) in pset)
    Vk = (S * S - P) / P
    diag = ((C if cls == 1 else -C) - (2 * P * P / k if cls == 1 else 0.0)) / P
    off = Vk - diag
    M, Tt, Vv, Ai = major_sets(k)
    Xm = X[M - 1]; chim = chi[M - 1]
    A = float((chim * Xm).sum()); dA = float((Xm ** 2 * chim ** 2).sum())
    f = 4.0 / (k * P)
    offMM = f * (A * A - dA)
    Qe = np.outer(chim * Xm, chim * Xm); np.fill_diagonal(Qe, 0.0)
    # derived (sigma rule), built per pair of arcs
    Qd = np.zeros_like(Qe); gcdmask = np.zeros_like(Qe, dtype=bool)
    uv = np.unique(Vv)
    vo = {int(v): oddpart(int(v)) for v in uv}; te = {int(v): twoexp(int(v)) for v in uv}
    chi_vo = {int(v): (jac_small(vo[int(v)], k, spf) if vo[int(v)] > 1 else 1) for v in uv}
    for vi in uv:
        for vj in uv:
            I = np.nonzero(Vv == vi)[0]; J = np.nonzero(Vv == vj)[0]
            vi, vj = int(vi), int(vj)
            g = math.gcd(k, vo[vi] * vo[vj])
            if g > 1:
                gcdmask[np.ix_(I, J)] = True; continue
            sig = chi_vo[vi] * chi_vo[vj]
            excl = set(q for q in odd_primes if (vo[vi] * vo[vj]) % q == 0 and q <= vo[vi] * vo[vj])
            n_red = (2 ** (te[vi] + te[vj])) * np.outer(Tt[I], Tt[J])
            an = np.abs(n_red); s = np.rint(np.sqrt(an.astype(np.float64))).astype(np.int64); issq = (s * s == an) & (an > 0)
            E = np.zeros(an.shape)
            if issq.any():
                idx = np.nonzero(issq)
                for a, b in zip(*idx):
                    key = (int(s[a, b]), frozenset(excl))
                    if key not in rho_cache: rho_cache[key] = rho_prime(int(s[a, b]), excl)
                    E[a, b] = rho_cache[key]
            if cls == 3: E = E * np.sign(n_red)
            Qd[np.ix_(I, J)] = sig * E * np.outer(Xm[I], Xm[J])
    np.fill_diagonal(Qd, 0.0)
    der_cop = f * Qd[~gcdmask].sum(); ex_cop = f * Qe[~gcdmask].sum(); ex_gcd = f * Qe[gcdmask].sum()
    for vi in uv:
        for vj in uv:
            if vj < vi: continue
            sel = np.ix_(Vv == vi, Vv == vj); w = 1 if vi == vj else 2
            vv_ex.setdefault((int(vi), int(vj)), []).append(f * Qe[sel].sum() * w)
            vv_der.setdefault((int(vi), int(vj)), []).append(f * (Qd[sel].sum() + (Qe[sel] * gcdmask[sel]).sum()) * w)
    rows.append([Vk, diag, off, offMM, ex_cop, der_cop, ex_gcd, der_cop + ex_gcd])
rows = np.array(rows); mean = rows.mean(0); se = rows.std(0) / math.sqrt(nk)
hdr = ["V_k", "diag", "off", "offMM_exact", "exact_coprime", "derived_coprime", "exact_gcd>1", "derived+gcd_exact"]
print(f"cell [{x1},{x2}) class {cls}: nk={nk} V={V} T={T} | t={time.time()-t0:.0f}s")
for h, m_, s_ in zip(hdr, mean, se): print(f"   {h:18s} {m_:+.4f} ± {s_:.4f}")
print("   exact by (v,v'):  ", ", ".join(f"({a},{b}) {np.mean(c):+.4f}" for (a, b), c in sorted(vv_ex.items()) if abs(np.mean(c)) >= 0.003 or abs(np.mean(vv_der[(a,b)])) >= 0.003))
print("   derived by (v,v'):", ", ".join(f"({a},{b}) {np.mean(c):+.4f}" for (a, b), c in sorted(vv_der.items()) if abs(np.mean(c)) >= 0.003 or abs(np.mean(vv_ex[(a,b)])) >= 0.003))
np.save(f"rows3_{x1}_{cls}_V{V}T{T}.npy", rows)
