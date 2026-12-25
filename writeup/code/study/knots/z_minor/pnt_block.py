# Data-free Farey block DER^PNT(V, T) with the 10h pair rule and PNT-in-progressions amplitudes (functions copied from z_pntarc/pntarc.py,
# which copied the rule from z_primedual/arcs4.py), with per-largest-denominator increments.  No prime symbol of the cell is read:
# only P (count of primes 1 mod 4 in the cell) and the window shape enter.   argv: x1 x2 nk seed V T tag
import numpy as np, math, sys, time, json
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots/z_primedual')
from sympy import primerange
from common import spf_sieve, odd_squarefree, jacobi_col, legendre_table
x1, x2, nk, seed, V, T, tag = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
cls = 1
rng = np.random.default_rng(seed)
arcs = [(u, v) for v in range(1, V + 1) for u in range(0, v // 2 + 1) if math.gcd(u, v) == 1 and 2 * u <= v]
small_odd = [q for q in primerange(3, V + 1)]
def oddprimes_of(n): return [q for q in small_odd if n % q == 0]
SMAX = T * V + 2
rho_tab = np.ones(SMAX + 1)
for q in primerange(3, SMAX + 1): rho_tab[q::q] *= q / (q + 1)
def leg(q): return legendre_table(q)
def c4(u, v):
    if v == 1: return 1.0 + 0j
    a = np.arange(1, v + 1); ok = np.gcd(a, v) == 1
    if v % 4 == 0: ok &= (a % 4 == 1)
    a = a[ok]
    return np.exp(2j * np.pi * a * u / v).sum() / len(a)
def wwin_factory(lo, hi, npiece=128):
    lo = max(lo, 3.0)
    edges = np.linspace(lo, hi, npiece + 1); mid = 0.5 * (edges[1:] + edges[:-1]); w = 1.0 / np.log(mid)
    norm = (w * np.diff(edges)).sum()
    def wwin(theta):
        theta = np.asarray(theta, dtype=np.float64)[:, None]
        with np.errstate(divide='ignore', invalid='ignore'):
            val = (np.exp(2j * np.pi * edges[1:] * theta) - np.exp(2j * np.pi * edges[:-1] * theta)) / (2j * np.pi * theta)
        z = (theta[:, 0] == 0)
        val[z] = np.diff(edges)[None, :]
        return (val * w).sum(1) / norm
    return wwin, norm
def major_sets(k):
    # each m assigned to the arc of smallest v claiming it (arcs may overlap when T > k/(2V^2))
    half = (k - 1) // 2
    owner = {}
    M, Tt, Vv, Uu, Ai = [], [], [], [], []
    for ai, (u, v) in enumerate(arcs):
        lo = u * k - T; hi = u * k + T
        mlo = -((-lo) // v); mhi = hi // v
        mm = np.arange(max(mlo, 1), min(mhi, half) + 1, dtype=np.int64)
        if len(mm) == 0: continue
        keep = np.array([m not in owner for m in mm.tolist()], dtype=bool)
        mm = mm[keep]
        for m in mm.tolist(): owner[m] = ai
        if len(mm) == 0: continue
        M.append(mm); Tt.append(mm * v - u * k); Vv.append(np.full(len(mm), v)); Uu.append(np.full(len(mm), u)); Ai.append(np.full(len(mm), ai))
    M = np.concatenate(M); Tt = np.concatenate(Tt); Vv = np.concatenate(Vv); Uu = np.concatenate(Uu); Ai = np.concatenate(Ai)
    return M, Tt, Vv, Uu, Ai
def jac(k, n, spf):
    n = n % k
    return int(jacobi_col(k, np.array([n], dtype=np.int64), spf)[0]) if n else 0
def E_pred(k, u, v, t, up, vp, tp, spf):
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
    n = np.outer(t_red * v_red, tp_red * vp_red).astype(np.int64)
    sgn = np.sign(n); an = np.abs(n)
    pinned = oddprimes_of(v_red * vp_red)
    fac = np.ones(n.shape); free = an.copy()
    for q in pinned:
        cq = jac(kp, q, spf)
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
def der_block(k, X, Tt, Vv, Uu, Ai, P, spf):
    f = 4.0 / (k * P); Qd = np.zeros((len(X), len(X)))
    for ai, (u, v) in enumerate(arcs):
        I = np.nonzero(Ai == ai)[0]
        if len(I) == 0: continue
        for aj, (up, vp) in enumerate(arcs):
            J = np.nonzero(Ai == aj)[0]
            if len(J) == 0: continue
            Qd[np.ix_(I, J)] = E_pred(k, u, v, Tt[I], up, vp, Tt[J], spf) * np.outer(X[I], X[J])
    np.fill_diagonal(Qd, 0.0)
    groups = {}
    for vi in np.unique(Vv):
        for vj in np.unique(Vv):
            if vj < vi: continue
            sel = np.ix_(Vv == vi, Vv == vj); w = 1 if vi == vj else 2
            groups[(int(vi), int(vj))] = f * Qd[sel].sum() * w
    return f * Qd.sum(), groups
def xpnt(k, Tt, Vv, Uu, P, wwin):
    th = Tt / (Vv * k)
    c = np.array([c4(int(u), int(v)) for u, v in zip(Uu, Vv)])
    Wp = P * c * wwin(th)
    return Wp.real
t0 = time.time()
xc = (x1 * x2) ** 0.5
spf = spf_sieve(int(1.1 * xc) + 2)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf); pool = ks[ks % 4 == cls]
nk = min(nk, len(pool)); kk = np.sort(rng.choice(pool, nk, replace=False))
P = sum(1 for p in primerange(x1, x2) if p % 4 == 1)
wwin, _ = wwin_factory(x1, x2)
rows = []; gsum = {}
for i, k in enumerate(kk):
    k = int(k); M, Tt, Vv, Uu, Ai = major_sets(k)
    Xp = xpnt(k, Tt, Vv, Uu, P, wwin)
    dp, gp = der_block(k, Xp, Tt, Vv, Uu, Ai, P, spf)
    for g, val in gp.items(): gsum.setdefault(g, []).append(val)
    rows.append(dp)
    if i == 0: print(f"first k done in {time.time()-t0:.1f}s, {len(M)} major points", flush=True)
rows = np.array(rows); se = rows.std() / math.sqrt(nk)
print(f"[{x1},{x2}) class 1 nk={nk} V={V} T={T} P={P} t={time.time()-t0:.0f}s")
print(f"  DER^PNT({V},{T}) = {rows.mean():+.4f} ± {se:.4f}")
byw = {}
for (a_, b_), v in gsum.items(): byw[b_] = byw.get(b_, 0.0) + float(np.mean(v))
cum = 0.0; cums = {}
for w in sorted(byw): cum += byw[w]; cums[w] = cum
print("  increment by largest denominator w (and cumulative):")
print("   " + "; ".join(f"w={w}: {byw[w]:+.4f} ({cums[w]:+.4f})" for w in sorted(byw)))
keys = [g for g in sorted(gsum) if abs(np.mean(gsum[g])) >= 0.004]
print("  groups (v,v') DER^PNT: " + "; ".join(f"({a},{b}) {np.mean(gsum[(a,b)]):+.4f}" for a, b in keys))
json.dump({"cell": [x1, x2], "P": P, "nk": nk, "V": V, "T": T, "DER": [float(rows.mean()), float(se)], "byw": {str(w): byw[w] for w in byw}, "cum": {str(w): cums[w] for w in cums},
           "groups": {f"{a}_{b}": float(np.mean(v)) for (a, b), v in gsum.items()}, "rows": rows.tolist()}, open(f"pnt_{tag}.json", "w"), indent=1)
