# As arcs.py, one class per process, many k; adds exact per-(v,v') groups, same/cross split of the exact major part,
# and the square-shift own term own1_k = (N1^2 - N1)/P per k for correlation.  argv: x1 x2 cls nk seed V T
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
RMAX = T * V + 1
rho_s = np.ones(RMAX + 1)
for q in primerange(3, RMAX + 1): rho_s[q::q] *= q / (q + 1)
def rho_sq(n):
    si = np.rint(np.sqrt(n.astype(np.float64))).astype(np.int64); ok = si * si == n
    out = np.zeros(len(n)); out[ok] = rho_s[si[ok]]; return out
arcs = [(u, v) for v in range(1, V + 1) for u in range(0, v // 2 + 1) if math.gcd(u, v) == 1 and 2 * u <= v]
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
hdr = ["V_k", "diag", "off", "offMM_exact", "offMM_der", "offMm", "offmm", "exact_same", "exact_cross", "der_same", "der_cross", "own1"]
rows = []; vv_ex = {}; vv_der = {}
t0 = time.time()
sq = np.arange(0, int(math.sqrt(0.3 * xc)) + 3) ** 2
for k in kk:
    k = int(k); half = (k - 1) // 2
    cnt = np.bincount(primes % k, minlength=k).astype(np.float64)
    W = np.conj(np.fft.fft(cnt)); X = (W.real if cls == 1 else W.imag)[1:half + 1]
    chi = jacobi_col(k, np.arange(1, half + 1, dtype=np.int64), spf).astype(np.float64)
    col = jacobi_col(k, primes, spf).astype(np.int64); S = int(col.sum())
    C = sum(1 for p in primes if (2 * k - p) in pset)
    Vk = (S * S - P) / P
    diag = ((C if cls == 1 else -C) - (2 * P * P / k if cls == 1 else 0.0)) / P
    off = Vk - diag
    M, Tt, Vv, Ai = major_sets(k)
    Xm = X[M - 1]; chim = chi[M - 1]
    A = float((chim * Xm).sum()); dA = float((Xm ** 2 * chim ** 2).sum()); B = float((chi * X).sum()) - A
    offMM = (4.0 / (k * P)) * (A * A - dA); offMm = (4.0 / (k * P)) * 2 * A * B; offmm = off - offMM - offMm
    n1 = Tt * Vv; NN = np.outer(n1, n1); E = rho_sq(np.abs(NN).ravel()).reshape(NN.shape)
    if cls == 3: E = E * np.sign(NN)
    np.fill_diagonal(E, 0.0)
    XX = np.outer(Xm, Xm); Qd = E * XX
    Qe = np.outer(chim * Xm, chim * Xm); np.fill_diagonal(Qe, 0.0)
    same = Ai[:, None] == Ai[None, :]
    f = 4.0 / (k * P)
    off_der = f * Qd.sum(); der_same = f * Qd[same].sum(); ex_same = f * Qe[same].sum()
    uv = np.unique(Vv)
    for vi in uv:
        for vj in uv:
            if vj < vi: continue
            sel = np.ix_(Vv == vi, Vv == vj); w = 1 if vi == vj else 2
            vv_ex.setdefault((int(vi), int(vj)), []).append(f * Qe[sel].sum() * w)
            vv_der.setdefault((int(vi), int(vj)), []).append(f * Qd[sel].sum() * w)
    d = np.abs(primes - k); N1 = int(np.isin(d, sq).sum()); own1 = (N1 * N1 - N1) / P
    rows.append([Vk, diag, off, offMM, off_der, offMm, offmm, ex_same, offMM - ex_same, der_same, off_der - der_same, own1])
rows = np.array(rows); mean = rows.mean(0); se = rows.std(0) / math.sqrt(nk)
print(f"cell [{x1},{x2}) class {cls}: nk={nk} V={V} T={T} | #major m ~ {len(M)} | t={time.time()-t0:.0f}s")
for h, m_, s_ in zip(hdr, mean, se): print(f"   {h:14s} {m_:+.4f} ± {s_:.4f}")
o = rows[:, 11]
def reg(y, name):
    c = np.cov(o, y); b = c[0, 1] / c[0, 0]; r = c[0, 1] / math.sqrt(c[0, 0] * c[1, 1]); print(f"   regress {name:12s} on own1: slope {b:+.3f}, corr {r:+.3f}")
for j, name in [(2, "off"), (3, "offMM_exact"), (5, "offMm"), (6, "offmm"), (4, "offMM_der")]: reg(rows[:, j], name)
print("   exact by (v,v'):  ", ", ".join(f"({a},{b}) {np.mean(c):+.4f}±{np.std(c)/math.sqrt(len(c)):.4f}" for (a, b), c in sorted(vv_ex.items()) if abs(np.mean(c)) >= 0.004))
print("   derived by (v,v'):", ", ".join(f"({a},{b}) {np.mean(c):+.4f}" for (a, b), c in sorted(vv_der.items()) if abs(np.mean(c)) >= 0.004))
np.save(f"rows_{x1}_{cls}_V{V}T{T}.npy", rows)
