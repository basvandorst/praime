# PNT-in-progressions amplitudes on the Farey major arcs, replacing the measured prime exponential sums X(m) in the 10h block.
# W^PNT(m) for m = (u k + t)/v:  P * c4(u,v) * Wwin(t/(v k)),  c4 = (1/#allowed a) sum_{a allowed} e(a u / v)
#   allowed a mod v: coprime to v and compatible with p = 1 mod 4 (v odd: all; 4|v: a = 1 mod 4; 2||v: all coprime (odd)).
#   Wwin(theta) = int_{x1}^{x2} e(x theta) dx/log x / int dx/log x  (piecewise-constant density on 128 pieces, exact per piece).
# Pair weights: the derived rule of arcs4.py (copied verbatim).  argv: mode x1 x2 cls nk seed [V T]
#   mode 'compare': measured X vs X^PNT arc by arc + DER with both (cell with FFT);  mode 'pnt': DER^PNT only (no prime symbols, no FFT)
#   mode 'window': symmetric windows about k, a-list, DER^PNT(a), x_c = x1 (x2 ignored)
import numpy as np, math, sys, time, os
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots/z_primedual')
from sympy import primerange, totient, mobius
from common import *
mode = sys.argv[1]; x1, x2, cls, nk, seed = [int(a) for a in sys.argv[2:7]]
V = int(sys.argv[7]) if len(sys.argv) > 7 else 12; T = int(sys.argv[8]) if len(sys.argv) > 8 else 200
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
    return (Wp.real if cls == 1 else Wp.imag)

t0 = time.time()
if mode in ('compare', 'pnt'):
    xc = (x1 * x2) ** 0.5
    spf = spf_sieve(int(1.1 * xc) + 2)
    ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf); pool = ks[ks % 4 == cls]
    nk = min(nk, len(pool)); kk = np.sort(rng.choice(pool, nk, replace=False))
    primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
    wwin, _ = wwin_factory(x1, x2)
    rows = []; corr = []; gsum = {}; resid = []; xs_m = []; xs_p = []
    for k in kk:
        k = int(k); M, Tt, Vv, Uu, Ai = major_sets(k)
        Xp = xpnt(k, Tt, Vv, Uu, P, wwin)
        row = []
        if mode == 'compare':
            cnt = np.bincount(primes % k, minlength=k).astype(np.float64)
            W = np.conj(np.fft.fft(cnt)); X = (W.real if cls == 1 else W.imag)[1:(k - 1) // 2 + 1]
            Xm = X[M - 1]
            xs_m.append(Xm); xs_p.append(Xp); resid.append(Xm - Xp)
            dm, _ = der_block(k, Xm, Tt, Vv, Uu, Ai, P, spf); row.append(dm)
        dp, gp = der_block(k, Xp, Tt, Vv, Uu, Ai, P, spf); row.append(dp)
        for g, val in gp.items(): gsum.setdefault(g, []).append(val)
        rows.append(row)
    rows = np.array(rows); mean = rows.mean(0); se = rows.std(0) / math.sqrt(nk)
    print(f"[{x1},{x2}) class {cls} nk={nk} V={V} T={T} P={P} t={time.time()-t0:.0f}s")
    if mode == 'compare':
        xm = np.concatenate(xs_m); xp = np.concatenate(xs_p); r = np.concatenate(resid)
        A = np.vstack([xp, np.ones_like(xp)]).T; slope, icpt = np.linalg.lstsq(A, xm, rcond=None)[0]
        print(f"  X measured vs X^PNT on {len(xm)} major points: corr = {np.corrcoef(xm, xp)[0,1]:.4f}, slope = {slope:.4f}, intercept = {icpt:.2f}")
        print(f"  rms(X_meas) = {xm.std():.1f}, rms(X^PNT) = {xp.std():.1f}, rms(resid) = {r.std():.1f}, sqrt(P) = {math.sqrt(P):.1f}, rms(resid)/sqrt(P) = {r.std()/math.sqrt(P):.3f}")
        # per-denominator residual
        Vall = np.concatenate([major_sets(int(k))[2] for k in kk])
        for v in sorted(set(Vall.tolist())):
            s = Vall == v
            print(f"    v={v:2d}: n={s.sum():6d} corr={np.corrcoef(xm[s], xp[s])[0,1]:+.3f} rms meas {xm[s].std():7.1f} pnt {xp[s].std():7.1f} resid {r[s].std():7.1f}")
        print(f"  DER(measured X) = {mean[0]:+.4f} ± {se[0]:.4f}   DER^PNT = {mean[1]:+.4f} ± {se[1]:.4f}")
    else:
        print(f"  DER^PNT = {mean[0]:+.4f} ± {se[0]:.4f}")
    keys = [g for g in sorted(gsum) if abs(np.mean(gsum[g])) >= 0.003]
    print("  groups (v,v') DER^PNT: " + "; ".join(f"({a},{b}) {np.mean(gsum[(a,b)]):+.4f}" for a, b in keys))
elif mode == 'window':
    xc = float(x1); alist = [0.1, 0.2, 0.3, 0.5, 1.0, 1.5, 2.0]
    spf = spf_sieve(int(1.1 * xc) + 2)
    ks = odd_squarefree(int(0.95 * xc), int(1.05 * xc), spf); pool = ks[ks % 4 == cls]
    nk = min(nk, len(pool)); kk = np.sort(rng.choice(pool, nk, replace=False))
    for a in alist:
        rows = []
        for k in kk:
            k = int(k); lo = k * (1 - a / 2); hi = k * (1 + a / 2)
            wwin, norm = wwin_factory(lo, hi)
            P = 0.5 * norm  # primes 1 mod 4 ~ half of li over the window
            M, Tt, Vv, Uu, Ai = major_sets(k)
            Xp = xpnt(k, Tt, Vv, Uu, P, wwin)
            dp, _ = der_block(k, Xp, Tt, Vv, Uu, Ai, P, spf); rows.append(dp)
        rows = np.array(rows)
        print(f"x_c={xc:.0f} class {cls} a={a}: nk={nk} P~{P:.0f} DER^PNT(a) = {rows.mean():+.4f} ± {rows.std()/math.sqrt(nk):.4f}  t={time.time()-t0:.0f}s", flush=True)
