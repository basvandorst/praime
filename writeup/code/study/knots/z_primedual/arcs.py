# Major-arc decomposition of the prime-weight dual sum.
# S_k = (2/sqrt k) sum_{m=1}^{(k-1)/2} chi_k(m) X(m),  X = Re/Im W(m),  W(m) = sum_p e(mp/k)  (FFT of the residue counts).
# off_k = (S_k^2 - P)/P - diag_k,  diag_k = (chi(-1) C_k - 2P^2/k [even])/P  (exact Parseval).
# Major arcs: m v = u k + t, |t| <= T, v <= V  =>  chi_k(m) = chi_k(t) chi_k(v)  (exact).
# Derived: E_k chi_k(t v t' v') = rho(|n|) 1[|n| square] (sign(n) for class 3).
# argv: x1 x2 nk seed V T [kfile]
import numpy as np, math, sys, time
from sympy import primerange, factorint
from common import *
x1, x2, nk, seed, V, T = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
pset = set(primes.tolist())
spf = spf_sieve(int(1.1 * xc) + 2)
rng = np.random.default_rng(seed)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf)
# rho on squares: rho(n) = prod_{q | n, q>2} q/(q+1); for n = s^2 use s
RMAX = T * V + 1
rho_s = np.ones(RMAX + 1)
for q in primerange(3, RMAX + 1): rho_s[q::q] *= q / (q + 1)
def rho_sq(n):  # n>0 array: rho(n)*1[n square]
    s = np.sqrt(n.astype(np.float64)); si = np.rint(s).astype(np.int64)
    ok = si * si == n
    out = np.zeros(len(n)); out[ok] = rho_s[si[ok]]
    return out
# Farey arcs u/v in [0, 1/2]
arcs = []
for v in range(1, V + 1):
    for u in range(0, v // 2 + 1):
        if math.gcd(u, v) != 1: continue
        if 2 * u > v: continue
        arcs.append((u, v))
# arcs: u/v with 0 <= u/v <= 1/2 ; (0,1) and (1,2) included
def major_sets(k):
    """arrays of m, t, v, arc index for all major-arc m in [1,(k-1)/2]"""
    M, Tt, Vv, Ai = [], [], [], []
    half = (k - 1) // 2
    for ai, (u, v) in enumerate(arcs):
        # m v = u k + t  -> m = (u k + t)/v integer, |t| <= T
        lo = (u * k - T); hi = (u * k + T)
        mlo = -((-lo) // v); mhi = hi // v
        mm = np.arange(max(mlo, 1), min(mhi, half) + 1, dtype=np.int64)
        if len(mm) == 0: continue
        tt = mm * v - u * k
        M.append(mm); Tt.append(tt); Vv.append(np.full(len(mm), v, dtype=np.int64)); Ai.append(np.full(len(mm), ai, dtype=np.int64))
    M = np.concatenate(M); Tt = np.concatenate(Tt); Vv = np.concatenate(Vv); Ai = np.concatenate(Ai)
    # uniqueness check
    assert len(np.unique(M)) == len(M), "overlapping arcs: reduce T or V"
    return M, Tt, Vv, Ai
hdr = ["V_k", "diag", "off", "offMM_exact", "offMM_der", "offMm", "offmm", "off_der_v1only", "off_der_sameArc", "off_der_crossArc"]
t0 = time.time()
for cls in (1, 3):
    pool = ks[ks % 4 == cls]
    kk = np.sort(rng.choice(pool, nk, replace=False))
    rows = []; vv_acc = {}
    gauss_err = 0.0
    for k in kk:
        k = int(k); half = (k - 1) // 2
        cnt = np.bincount(primes % k, minlength=k).astype(np.float64)
        W = np.conj(np.fft.fft(cnt))  # W[m] = sum_p e(mp/k)
        X = (W.real if cls == 1 else W.imag)[1:half + 1]
        chi = jacobi_col(k, np.arange(1, half + 1, dtype=np.int64), spf).astype(np.float64)
        col = jacobi_col(k, primes, spf).astype(np.int64); S = int(col.sum())
        Sg = (2.0 / math.sqrt(k)) * float((chi * X).sum())
        gauss_err = max(gauss_err, abs(Sg - S))
        C = sum(1 for p in primes if (2 * k - p) in pset)
        Vk = (S * S - P) / P
        diag = ((C if cls == 1 else -C) - (2 * P * P / k if cls == 1 else 0.0)) / P
        off = Vk - diag
        M, Tt, Vv, Ai = major_sets(k)
        Xm = X[M - 1]; chim = chi[M - 1]
        # sanity: chi(m) = chi(t) chi(v) exactly (only check sign where gcd fine) -- skip, trust algebra
        A = float((chim * Xm).sum()); dA = float((chim ** 2 * Xm ** 2).sum())
        Sfull = float((chi * X).sum())
        B = Sfull - A
        offMM = (4.0 / (k * P)) * (A * A - dA)
        offMm = (4.0 / (k * P)) * (2 * A * B)
        offmm = off - offMM - offMm
        # derived: pairs within major set with E chi(t v t' v')
        n1 = Tt * Vv
        NN = np.outer(n1, n1)                      # n = t v t' v'
        sgn = np.sign(NN); absn = np.abs(NN).ravel()
        E = rho_sq(absn).reshape(NN.shape)
        if cls == 3: E = E * sgn
        np.fill_diagonal(E, 0.0)
        XX = np.outer(Xm, Xm)
        Q = E * XX
        off_der = (4.0 / (k * P)) * Q.sum()
        same = (Ai[:, None] == Ai[None, :])
        off_same = (4.0 / (k * P)) * Q[same].sum()
        off_cross = off_der - off_same
        v1 = (Vv == 1)
        off_v1 = (4.0 / (k * P)) * Q[np.ix_(v1, v1)].sum()
        # by (v, v') pair
        for vi in np.unique(Vv):
            for vj in np.unique(Vv):
                if vj < vi: continue
                sel = np.ix_(Vv == vi, Vv == vj)
                val = (4.0 / (k * P)) * Q[sel].sum() * (1 if vi == vj else 2)
                vv_acc.setdefault((int(vi), int(vj)), []).append(val)
        rows.append([Vk, diag, off, offMM, off_der, offMm, offmm, off_v1, off_same, off_cross])
    rows = np.array(rows); mean = rows.mean(0); se = rows.std(0) / math.sqrt(nk)
    print(f"cell [{x1},{x2}) class {cls}: nk={nk} V={V} T={T} | #major m = {len(M)} | max Gauss error {gauss_err:.2e} | t={time.time()-t0:.0f}s")
    for h, m_, s_ in zip(hdr, mean, se): print(f"   {h:16s} {m_:+.4f} ± {s_:.4f}")
    print("   derived by (v,v'):", ", ".join(f"({a},{b}) {np.mean(c):+.4f}" for (a, b), c in sorted(vv_acc.items()) if abs(np.mean(c)) >= 0.002))
    sys.stdout.flush()
