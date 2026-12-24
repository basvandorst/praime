# Full derived rule for E_k[chi_k(m) chi_k(m')] on major-arc pairs, including k with gcd(k, v v') > 1.
#  m v = u k + t.  Write g = gcd(k, v v') (odd), k = g k'.  For q | g: if q | v, chi_q(m) = chi_q(u k' + t/q) chi_q(v/q), else chi_q(m) = chi_q(t) chi_q(v);
#  k' mod q is free: local_q = (1/(q-1)) sum_{r=1}^{q-1} L_m(r) L_m'(r).  For the rest: n' = (t_red v_red)(t'_red v'_red) with the primes of g removed;
#  odd primes of v_red v'_red are pinned by the arc conditions (chi_k'(q') fixed); the free part must be a square: rho'(free) 1[square] chi_k'(-1)^[n'<0].
# argv: x1 x2 cls nk seed V T
import numpy as np, math, sys, time
from sympy import primerange
from common import *
x1, x2, cls, nk, seed, V, T = [int(a) for a in sys.argv[1:8]]
DERONLY = len(sys.argv) > 8 and sys.argv[8] == 'derivedonly'
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
pset = set(primes.tolist())
spf = spf_sieve(int(1.1 * xc) + 2)
rng = np.random.default_rng(seed)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf)
arcs = [(u, v) for v in range(1, V + 1) for u in range(0, v // 2 + 1) if math.gcd(u, v) == 1 and 2 * u <= v]
small_odd = [q for q in primerange(3, V + 1)]
def oddprimes_of(n): return [q for q in small_odd if n % q == 0]
SMAX = T * V + 2
rho_tab = np.ones(SMAX + 1)
for q in primerange(3, SMAX + 1): rho_tab[q::q] *= q / (q + 1)
def leg(q):  # legendre table mod q
    t = legendre_table(q); return t
def jac(k, n):
    n = n % k
    return int(jacobi_col(k, np.array([n], dtype=np.int64), spf)[0]) if n else 0
def major_sets(k):
    M, Tt, Vv, Uu, Ai = [], [], [], [], []
    half = (k - 1) // 2
    for ai, (u, v) in enumerate(arcs):
        lo = u * k - T; hi = u * k + T
        mlo = -((-lo) // v); mhi = hi // v
        mm = np.arange(max(mlo, 1), min(mhi, half) + 1, dtype=np.int64)
        if len(mm) == 0: continue
        M.append(mm); Tt.append(mm * v - u * k); Vv.append(np.full(len(mm), v)); Uu.append(np.full(len(mm), u)); Ai.append(np.full(len(mm), ai))
    M = np.concatenate(M); Tt = np.concatenate(Tt); Vv = np.concatenate(Vv); Uu = np.concatenate(Uu); Ai = np.concatenate(Ai)
    assert len(np.unique(M)) == len(M)
    return M, Tt, Vv, Uu, Ai
def E_pred(k, u, v, t, up, vp, tp):
    """derived E for arrays t (arc u/v) x tp (arc up/vp); returns matrix len(t) x len(tp)"""
    g_primes = [q for q in small_odd if k % q == 0 and (v * vp) % q == 0]
    g = 1
    for q in g_primes: g *= q
    kp = k // g
    loc = np.ones((len(t), len(tp)))
    t_red = t.copy(); v_red = v; tp_red = tp.copy(); vp_red = vp
    for q in g_primes:
        L = leg(q)
        if v % q == 0:
            Lm = lambda r: L[(u * r + t // q) % q] * L[(v // q) % q]
            v_red //= q; t_red = t_red // q
        else:
            Lm = lambda r: L[t % q] * L[v % q] * np.ones_like(t)
        if vp % q == 0:
            Lmp = lambda r: L[(up * r + tp // q) % q] * L[(vp // q) % q]
            vp_red //= q; tp_red = tp_red // q
        else:
            Lmp = lambda r: L[tp % q] * L[vp % q] * np.ones_like(tp)
        acc = np.zeros((len(t), len(tp)))
        for r in range(1, q):
            acc += np.outer(Lm(r).astype(float), Lmp(r).astype(float))
        loc *= acc / (q - 1)
    # k'-rule
    n = np.outer(t_red * v_red, tp_red * vp_red).astype(np.int64)
    sgn = np.sign(n); an = np.abs(n)
    pinned = oddprimes_of(v_red * vp_red)
    fac = np.ones(n.shape)
    free = an.copy()
    for q in pinned:
        cq = jac(kp, q)  # pinned value chi_k'(q)
        e = np.zeros(n.shape, dtype=np.int64)
        while True:
            d = (free % q == 0) & (free > 0)
            if not d.any(): break
            free[d] //= q; e[d] += 1
        fac *= np.where(e % 2 == 1, cq, 1.0)
    s = np.rint(np.sqrt(free.astype(np.float64))).astype(np.int64); issq = (s * s == free) & (free > 0)
    rho = np.zeros(n.shape); rho[issq] = rho_tab[s[issq]]
    excl = set(pinned) | set(g_primes)
    for q in excl:
        d = issq & (s % q == 0); rho[d] /= q / (q + 1)
    E = loc * fac * rho
    if kp % 4 == 3: E = E * np.where(sgn < 0, -1.0, 1.0)
    return E
pool = ks[ks % 4 == cls]; nk = min(nk, len(pool))
kk = np.sort(rng.choice(pool, nk, replace=False))
rows = []; vv_ex = {}; vv_der = {}; t0 = time.time()
for k in kk:
    k = int(k); half = (k - 1) // 2
    cnt = np.bincount(primes % k, minlength=k).astype(np.float64)
    W = np.conj(np.fft.fft(cnt)); X = (W.real if cls == 1 else W.imag)[1:half + 1]
    if DERONLY:
        chi = np.zeros(half); S = 0; C = 0
    else:
        chi = jacobi_col(k, np.arange(1, half + 1, dtype=np.int64), spf).astype(np.float64)
        S = int(jacobi_col(k, primes, spf).astype(np.int64).sum())
        C = sum(1 for p in primes if (2 * k - p) in pset)
    Vk = (S * S - P) / P
    diag = ((C if cls == 1 else -C) - (2 * P * P / k if cls == 1 else 0.0)) / P
    off = Vk - diag
    M, Tt, Vv, Uu, Ai = major_sets(k)
    Xm = X[M - 1]; chim = chi[M - 1]; f = 4.0 / (k * P)
    A = float((chim * Xm).sum()); dA = float((Xm ** 2 * chim ** 2).sum()); offMM = f * (A * A - dA)
    Qe = np.outer(chim * Xm, chim * Xm); np.fill_diagonal(Qe, 0.0)
    Qd = np.zeros_like(Qe)
    for ai, (u, v) in enumerate(arcs):
        I = np.nonzero(Ai == ai)[0]
        if len(I) == 0: continue
        for aj, (up, vp) in enumerate(arcs):
            J = np.nonzero(Ai == aj)[0]
            if len(J) == 0: continue
            E = E_pred(k, u, v, Tt[I], up, vp, Tt[J])
            Qd[np.ix_(I, J)] = E * np.outer(Xm[I], Xm[J])
    np.fill_diagonal(Qd, 0.0)
    off_der = f * Qd.sum()
    for vi in np.unique(Vv):
        for vj in np.unique(Vv):
            if vj < vi: continue
            sel = np.ix_(Vv == vi, Vv == vj); w = 1 if vi == vj else 2
            vv_ex.setdefault((int(vi), int(vj)), []).append(f * Qe[sel].sum() * w)
            vv_der.setdefault((int(vi), int(vj)), []).append(f * Qd[sel].sum() * w)
    rows.append([Vk, diag, off, offMM, off_der])
rows = np.array(rows); mean = rows.mean(0); se = rows.std(0) / math.sqrt(nk)
hdr = ["V_k", "diag", "off", "offMM_exact", "offMM_derived"]
print(f"cell [{x1},{x2}) class {cls}: nk={nk} V={V} T={T} | t={time.time()-t0:.0f}s")
for h, m_, s_ in zip(hdr, mean, se): print(f"   {h:14s} {m_:+.4f} ± {s_:.4f}")
keys = [kv for kv in sorted(vv_ex) if abs(np.mean(vv_ex[kv])) >= 0.003 or abs(np.mean(vv_der[kv])) >= 0.003]
print("   (v,v'): exact / derived")
print("   " + "; ".join(f"({a},{b}) {np.mean(vv_ex[(a,b)]):+.4f}/{np.mean(vv_der[(a,b)]):+.4f}" for (a, b) in keys))
np.save(f"rows4_{x1}_{cls}_V{V}T{T}_s{seed}.npy", rows)
