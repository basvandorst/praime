"""Exact lower hull of the lattice points above ab = p over the band (p^0.41, sqrt p]; vertex statistics.
Usage: verts.py x0 [h] -> prints JSON summary, writes verts_<x0>.npz (a, b, r, dx, dy, g) and blocks.
"""
import sys, json
from math import isqrt, gcd, log
import numpy as np, gmpy2

def lower_hull(pts):
    H = []
    for q in pts:
        while len(H) >= 2:
            (x0, y0), (x1, y1) = H[-2], H[-1]
            if (x1 - x0) * (q[1] - y0) - (y1 - y0) * (q[0] - x0) <= 0: H.pop()
            else: break
        H.append(q)
    return H

def cf(num, den, kmax=40):
    q = []
    while den and len(q) < kmax:
        a, num, den = num // den, den, num % den
        q.append(a)
    return q

def convergents(q):
    h0, h1, k0, k1 = 1, q[0], 0, 1
    out = [(h1, k1)]
    for a in q[1:]:
        h0, h1 = h1, a * h1 + h0
        k0, k1 = k1, a * k1 + k0
        out.append((h1, k1))
    return out

def semiconvergent_set(num, den, qmax):
    """all best approximations (convergents and intermediate fractions) p/q with q <= qmax of num/den"""
    q = cf(num, den)
    S = set()
    h0, h1, k0, k1 = 1, q[0], 0, 1
    S.add((h1, k1))
    for a in q[1:]:
        for m in range(1, a + 1):
            h, k = m * h1 + h0, m * k1 + k0
            if k > qmax: return S
            S.add((h, k))
        h0, h1 = h1, a * h1 + h0
        k0, k1 = k1, a * k1 + k0
    return S

def run(x0, h=20):
    p = int(gmpy2.next_prime(x0)); A = isqrt(p + h); z = int(round(p ** 0.41))
    aa = np.arange(z + 1, A + 1, dtype=np.int64)
    bb = p // aa + 1
    H = lower_hull(list(zip(aa.tolist(), bb.tolist())))
    a = np.array([v[0] for v in H], dtype=np.int64); b = np.array([v[1] for v in H], dtype=np.int64)
    r = a * b - p                      # residual >= 1, equals a - (p mod a)
    dx = np.diff(a); dy = b[:-1] - b[1:]
    g = np.array([gcd(int(u), int(v)) for u, v in zip(dx, dy)], dtype=np.int64)
    p13 = p ** (1 / 3)
    rn = r / p13
    # shell rows (brute) and the identity shell = vertices with r <= h
    shell = aa[(p % aa) + h >= aa]
    vs = a[r <= h]
    # uniformity: fit c as max and as 2*mean; KS against U[0, c]
    def ks(sample, c):
        s = np.sort(sample) / c; n = len(s)
        return float(max(np.max(s - np.arange(n) / n), np.max(np.arange(1, n + 1) / n - s)))
    c_max = float(rn.max()); c_mean = float(2 * rn.mean())
    hist, edges = np.histogram(rn, bins=20, range=(0, 2.2))
    # residual vs a (five bins in ln a)
    la = np.log(a / z) / log(A / z); bins = np.minimum((la * 5).astype(int), 4)
    rbin = [float(rn[bins == i].mean()) for i in range(5)]
    cnt = [int((bins == i).sum()) for i in range(5)]
    # autocorrelation of r_v sequence and of indicator r_v <= h
    def acf(xs, lags):
        xs = xs - xs.mean(); v = (xs * xs).mean()
        return [float((xs[:-l] * xs[l:]).mean() / v) if v > 0 else 0.0 for l in lags]
    lags = [1, 2, 3, 5, 10, 20, 50]
    acf_r = acf(rn.astype(float), lags); acf_ind = acf((r <= h).astype(float), lags)
    # block indicator: blocks of L = x^(1/6) in a
    L = max(1, int(round(p ** (1 / 6))))
    nb = (A - z) // L
    blk = np.zeros(nb, dtype=float); sb = (shell - z - 1) // L
    blk[sb[sb < nb]] = 1
    acf_blk = acf(blk, lags)
    # per-block shell-row probability vs L h / a (expected mean)
    exp_blk = float(np.mean([min(1.0, L * h / (z + (k + 0.5) * L)) for k in range(nb)]))
    # continued-fraction picture: is each edge direction (dy/dx reduced) a best approximation of p/a^2 at the left vertex?
    ok = 0; tot = 0
    idx = np.random.default_rng(1).choice(len(dx), size=min(3000, len(dx)), replace=False)
    for i in idx:
        u, v = int(dx[i] // g[i]), int(dy[i] // g[i])
        av = int(a[i]); S = semiconvergent_set(p, av * av, u)
        ok += (v, u) in S; tot += 1
    # partial-quotient test: r_v small <-> edge long (g large)?
    corr_rg = float(np.corrcoef(rn[:-1], np.log(g + 1.0))[0, 1])
    V = len(a)
    cprime = V / (p13 * log(A / z))
    np.savez_compressed(f"verts_{x0}.npz", a=a, b=b, r=r, dx=dx, dy=dy, g=g)
    return dict(x0=x0, p=p, h=h, z=z, A=A, vertices=V, cprime=round(cprime, 4), shell_rows=len(shell),
                verts_r_le_h=len(vs), identity_ok=bool(np.array_equal(np.sort(vs), np.sort(shell))),
                frac_r_le_h=round(len(vs) / V, 5), pred_frac_uniform=round(h / (c_max * p13), 5),
                c_max=round(c_max, 4), c_2mean=round(c_mean, 4), ks_cmax=round(ks(rn, c_max), 4), ks_c2mean=round(ks(rn, c_mean), 4),
                hist=hist.tolist(), hist_edges=[round(float(e), 2) for e in edges],
                mean_rn_by_lna_bin=[round(v, 3) for v in rbin], count_by_bin=cnt,
                acf_lags=lags, acf_r=[round(v, 4) for v in acf_r], acf_ind=[round(v, 4) for v in acf_ind],
                L=L, nblocks=nb, blk_mean=round(float(blk.mean()), 4), blk_expected=round(exp_blk, 4), acf_blk=[round(v, 4) for v in acf_blk],
                semiconv_frac=round(ok / tot, 4), corr_rn_logg=round(corr_rg, 4),
                mean_pts_per_edge=round(float(g.mean() + 1), 3))

if __name__ == "__main__":
    x0 = int(float(sys.argv[1])); h = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    print(json.dumps(run(x0, h)))
