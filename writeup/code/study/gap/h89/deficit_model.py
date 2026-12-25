"""Derived integer-radius deficit of the disc's vertex mean (gapH52).

Model (exact for the disc, h46/exact_check.py): direction v = (p', -q) primitive, t = |v|, n = t^2,
N = q p'^{-1} mod n, s = N/n; at radius r: phi = {r t}, theta = {floor(r t) N / n}, lambda = t^3/r;
edge iff the first lattice line (depth j + phi, half-width sqrt(2 (j+phi)/lambda)) holding a point
holds >= 2 (points at theta - j s + Z).  Point on the circle (phi = theta = 0): no edge.

Integer radii freeze (h46 sec. 4): for a resonance (k1, k2), A = k1 n + k2 N, j^2 = (A^2 + k2^2)/n
integer, the pair (phi, theta) lies for EVERY integer r on the line
    k1 phi + k2 theta + k2 s phi + c = 0 mod 1,  c = sign(A) r k2^2 / (2 j n).
Pythagorean directions (t integer): phi = 0, theta on the grid (1/t) Z (theta = 0 -> circle point).

This script computes, for a given R, per direction class:
  P_unif  = (phi, theta) uniform average of E          (real radii)
  P_line  = average along the frozen line (phi uniform, branch uniform)   (integer radii, derived)
  P_act   = average of E over the actual phases at integer r in [R, R+H)  (integer radii, model-exact)
and the derived deficit  Delta_line(R) = R^(-2/3) [ 4 + sum_pyth (P_pyth - P_unif) + sum_res (P_line - P_unif) ].
The +4: at integer r the four axis edges (t = 1) are lost (-4) and eight edges (1, +-floor(sqrt(2r))) appear (+8).
"""
import sys, json, math, time
import numpy as np
from math import gcd, isqrt

K1, K2 = 16, 16        # resonance search range
LAM_MAX = 60.0
NPHI_LINE = 512
NGRID = 48             # (phi, theta) grid for P_unif
NC_WIN = 12            # offsets sampled across the window for P_line

def count_points(x, h):
    return np.maximum(np.ceil(h - x) + np.ceil(h + x) - 1, 0)

def model_E(lam, s, phi, th0):
    """vectorised; lam, s, phi, th0 arrays of equal shape."""
    lam = np.asarray(lam, float); s = np.asarray(s, float)
    phi = np.asarray(phi, float); th0 = np.asarray(th0, float)
    E = np.zeros(lam.shape, dtype=np.int8); done = np.zeros(lam.shape, dtype=bool)
    for j in range(int(lam.max() // 8) + 5):
        h = np.sqrt(2.0 * (j + phi) / lam)
        x = np.mod(th0 - j * s, 1.0)
        c = count_points(x, h)
        newly = (~done) & (c >= 1)
        E[newly & (c >= 2)] = 1
        done |= newly
        if done.all():
            break
    E[(phi == 0) & (th0 == 0)] = 0
    return E

def directions(tmax, tnear=0.0, near=3):
    """primitive (q, p') with 2 <= |v| <= tmax, plus the near-axis ones (min(|q|,|p'|) <= near) up to tnear."""
    rows = []
    T2 = int(max(tmax, tnear)) + 1
    for q in range(-T2, T2 + 1):
        for p in range(-T2, T2 + 1):
            n = q * q + p * p
            if n < 4 or gcd(abs(q), abs(p)) != 1:
                continue
            if n > tmax * tmax and not (min(abs(q), abs(p)) <= near and n <= tnear * tnear):
                continue
            N = (q * pow(p % n, -1, n)) % n
            rows.append((q, p, n, N))
    return np.array(rows, dtype=np.int64)

def resonances(n, N):
    """all (k1, k2 > 0) with (A^2 + k2^2)/n a perfect square; returns list of (k1, k2, j, signA)."""
    out = []
    for k2 in range(1, K2 + 1):
        for k1 in range(-K1, K1 + 1):
            A = k1 * n + k2 * N
            M = A * A + k2 * k2
            if M % n:
                continue
            j2 = M // n; j = isqrt(j2)
            if j * j == j2 and j > 0:
                out.append((k1, k2, j, 1 if A >= 0 else -1))
    return out

def grid_E(lam, s, ng):
    g = (np.arange(ng) + 0.5) / ng
    ph, th = np.meshgrid(g, g, indexing='ij')
    return model_E(np.full(ph.shape, lam), np.full(ph.shape, s), ph, th).mean()

def P_unif_win(lams, s, w, ng=NGRID):
    return float(np.mean([wk * grid_E(l, s, ng) for l, wk in zip(lams, w)]))

def offset(sg, r, j, k2, n):
    """exact line offset c(r): r A/t = sg r sqrt(j^2 - k2^2/n) = sg (r j - c), c = r (j - sqrt(j^2 - k2^2/n))."""
    eps = k2 * k2 / n
    return sg * r * eps / (j + math.sqrt(j * j - eps))

def P_line_win(lams, cs, s, k1, k2, w):
    """weighted average over the window samples (lambda_k, c_k) of the line average (phi uniform, branch uniform)."""
    ph = (np.arange(NPHI_LINE) + 0.5) / NPHI_LINE
    tot = 0.0
    for lam, c, wk in zip(lams, cs, w):
        for m in range(k2):
            th = np.mod((-(k1 + k2 * s) * ph - c + m) / k2, 1.0)
            tot += wk * model_E(np.full(ph.shape, lam), np.full(ph.shape, s), ph, th).mean()
    return tot / (k2 * len(lams))

def P_line_orbit(rs, w, n, N_unused, s, k1, k2, j, sg):
    """derived integer-radius average for a resonant direction: for each integer r in the window
    phi_r = {r t} (exact), theta_r from the frozen line k1 phi + k2 (theta + s phi) + c(r) = 0 mod 1
    (branch uniform for k2 > 1); weights w = r^(-2/3)."""
    t = math.sqrt(n)
    G = rs * t; phi = G - np.floor(G)
    lam = t ** 3 / rs
    eps = k2 * k2 / n
    c = sg * rs * eps / (j + math.sqrt(j * j - eps))
    m = np.arange(k2)[:, None]
    th = np.mod((-(k1 + k2 * s) * phi[None, :] - c[None, :] + m) / k2, 1.0)
    E = model_E(np.broadcast_to(lam, th.shape), np.full(th.shape, s), np.broadcast_to(phi, th.shape), th)
    return float((E.mean(axis=0) * w).mean())

def P_pinned_win(lams, s, res_list, n, rwin, w):
    """two independent resonances pin (phi, w = theta + s phi) to the d = |det| solutions of
    M (phi, w)^T = -(c, c') mod Z^2; uniform average over the solutions (derived), per window sample."""
    (k1, k2, j, sg), (l1, l2, j2, sg2) = res_list
    d = k1 * l2 - k2 * l1
    tot = 0.0
    for lam, r, wk in zip(lams, rwin, w):
        c = offset(sg, r, j, k2, n); c2 = offset(sg2, r, j2, l2, n)
        pts = set()
        for a in range(abs(d)):
            for b in range(abs(d)):
                # solve k1 phi + k2 w = -c + a ; l1 phi + l2 w = -c2 + b
                ph = (l2 * (-c + a) - k2 * (-c2 + b)) / d
                ww = (-l1 * (-c + a) + k1 * (-c2 + b)) / d
                pts.add((round(ph % 1.0, 9), round(ww % 1.0, 9)))
        pts = np.array(sorted(pts))
        ph = pts[:, 0]; th = np.mod(pts[:, 1] - s * ph, 1.0)
        tot += wk * model_E(np.full(len(ph), lam), np.full(len(ph), s), ph, th).mean()
    return tot / len(lams)

def P_pyth_win(lams, s, t, w):
    """phi = 0, theta on the grid m/t, m = 0..t-1 (m = 0: circle point, E = 0)."""
    th = np.arange(t) / t
    return float(np.mean([wk * model_E(np.full(t, l), np.full(t, s), np.zeros(t), th).mean() for l, wk in zip(lams, w)]))

def E_actual(rs, n, N, s):
    """model indicator with the actual phases at the radii rs (array), one direction."""
    t = math.sqrt(n)
    G = rs * t; m0 = np.floor(G).astype(np.int64); phi = G - m0
    th = ((m0 % n) * N % n) / n
    lam = t ** 3 / rs
    return model_E(lam, np.full(len(rs), s), phi, th)

def run(R, H, seed=7, verbose=True, exact=True):
    t0 = time.time()
    tmax = (LAM_MAX * R) ** (1 / 3)
    tnear = math.sqrt(2 * (R + H)) + 3
    D = directions(tmax, tnear)
    q, p, n, N = D.T
    t = np.sqrt(n.astype(float)); s = N / n
    pyth = np.abs(t - np.round(t)) < 1e-9
    rs_int = np.arange(R, R + H, dtype=np.int64)
    rng = np.random.default_rng(seed)
    S = rng.integers(16 * R * R, 16 * (R + H) ** 2, size=H)
    rs_rnd = np.sqrt(S.astype(float)) / 4
    rwin = np.linspace(R, R + H - 1, NC_WIN); wwin = rwin ** (-2 / 3)
    w_int = rs_int ** (-2 / 3); w_rnd = rs_rnd ** (-2 / 3)
    res = {}
    for i in range(len(n)):
        if pyth[i]:
            continue
        rr = resonances(int(n[i]), int(N[i]))
        if rr:
            res[i] = rr
    out = dict(R=R, H=H, tmax=tmax, tnear=tnear, ndir=int(len(n)), npyth=int(pyth.sum()), nres=len(res), seed=seed)
    # all-direction class totals with actual phases: int vs rnd (exact model = hull)
    cls_int = dict(pyth=0.0, res=0.0, gen=0.0); cls_rnd = dict(pyth=0.0, res=0.0, gen=0.0)
    for i in (range(len(n)) if exact else []):
        k = 'pyth' if pyth[i] else ('res' if i in res else 'gen')
        cls_int[k] += (E_actual(rs_int, int(n[i]), int(N[i]), s[i]) * w_int).mean()
        cls_rnd[k] += (E_actual(rs_rnd, int(n[i]), int(N[i]), s[i]) * w_rnd).mean()
    out['class_int'] = cls_int; out['class_rnd'] = cls_rnd
    # derived averages for the frozen classes
    sp_line = sp_unif = 0.0
    for i in np.where(pyth)[0]:
        ti = int(round(t[i])); lams = t[i] ** 3 / rwin
        sp_unif += (E_actual(rs_rnd, int(n[i]), int(N[i]), s[i]) * w_rnd).mean(); sp_line += P_pyth_win(lams, s[i], ti, wwin)
    out['pyth'] = dict(unif=sp_unif, line=sp_line)
    byk = {}
    sr_line = sr_unif = 0.0; npinned = 0; resid_max = 0.0; pinned_act = pinned_der = 0.0
    for i, rr in res.items():
        lams = t[i] ** 3 / rwin
        pu = (E_actual(rs_rnd, int(n[i]), int(N[i]), s[i]) * w_rnd).mean()
        kvecs = [(k1, k2) for k1, k2, j, sg in rr]
        indep = any(k1 * l2 - k2 * l1 != 0 for (k1, k2) in kvecs for (l1, l2) in kvecs)
        k1, k2, j, sg = sorted(rr, key=lambda z: (abs(z[0]) + z[1], z[2]))[0]
        cs = [offset(sg, rr_, j, k2, n[i]) for rr_ in rwin]
        G = R * t[i]; m0 = int(math.floor(G)); ph = G - m0; th = ((m0 % int(n[i])) * int(N[i]) % int(n[i])) / n[i]
        x = k1 * ph + k2 * th + k2 * s[i] * ph + offset(sg, R, j, k2, n[i])
        resid_max = max(resid_max, abs(x - round(x)))
        if indep:
            npinned += 1
            rr_sorted = sorted(rr, key=lambda z: (abs(z[0]) + z[1], z[2]))
            first = rr_sorted[0]
            second = next(z for z in rr_sorted[1:] if first[0] * z[1] - first[1] * z[0] != 0)
            pl = P_line_orbit(rs_int, w_int, int(n[i]), None, s[i], k1, k2, j, sg)   # relation 1 + exact phi orbit
            if exact:
                pinned_act += (E_actual(rs_int, int(n[i]), int(N[i]), s[i]) * w_int).mean(); pinned_der += pl
        else:
            pl = P_line_orbit(rs_int, w_int, int(n[i]), None, s[i], k1, k2, j, sg)
        sr_unif += pu; sr_line += pl
        key = "%d,%d" % (k1, k2)
        d = byk.setdefault(key, dict(count=0, unif=0.0, line=0.0, jsum=0.0, period=0.0))
        d['count'] += 1; d['unif'] += pu; d['line'] += pl; d['jsum'] += j
        d['period'] += 2.0 * j * n[i] / (k2 * k2)
    out['res'] = dict(unif=sr_unif, line=sr_line, npinned=npinned, resid_max=resid_max, pinned_act=pinned_act, pinned_der=pinned_der)
    out['byk'] = byk
    axis = -4 * float(np.mean(w_int))      # t = 1 axis edges: 4 at real radii, 0 at integer radii (circle points)
    out['delta_line'] = axis + (sp_line - sp_unif) + (sr_line - sr_unif)
    out['delta_pyth_line'] = sp_line - sp_unif
    out['delta_res_line'] = sr_line - sr_unif
    out['delta_model_exact'] = axis + sum(cls_int[k] - cls_rnd[k] for k in cls_int) if exact else None
    out['delta_model_exact_by_class'] = {k: cls_int[k] - cls_rnd[k] for k in cls_int} if exact else None
    out['axis'] = axis
    out['seconds'] = time.time() - t0
    if verbose:
        print(json.dumps({k: v for k, v in out.items() if k != 'byk'}, indent=1))
        for key, d in sorted(byk.items(), key=lambda kv: -abs(kv[1]['line'] - kv[1]['unif'])):
            print(" k=%s: count %d, mean j %.1f, mean period %.0f, line-unif %.3f" % (
                key, d['count'], d['jsum'] / d['count'], d['period'] / d['count'], d['line'] - d['unif']))
    return out

if __name__ == '__main__':
    args = sys.argv[1:]
    exact = args[0] == 'exact'
    if exact: args = args[1:]
    pairs = [(int(args[i]), int(args[i + 1])) for i in range(0, len(args), 2)] or [(20000, 6000)]
    for R, H in pairs:
        out = run(R, H, exact=exact)
        with open('deficit_model_%d_%d%s.json' % (R, H, '_exact' if exact else ''), 'w') as fh:
            json.dump(out, fh, indent=1)
