"""Randomised QMC for P_facet(mu): Haar-random unimodular 2-d lattice L (fundamental domain,
measure (3/pi) dx dy/y^2), uniform translation tau, uniform glue g, uniform depth phase phi.
Plane j carries the coset tau + j g + L; the disc D_j has area 2 pi (j+phi) mu.  Facet iff the
first non-empty disc holds >= 3 non-collinear points (collinearity exact, in integer lattice
coordinates).  Vectorised over samples, banded in y; y > YMAX handled by a per-sample loop.

usage: qmc.py mu_list_json N_log2 seed out.json
"""
import numpy as np, sys, json, time
from scipy.stats import qmc

YMAX = 64.0

def haar_from_uniform(u0, u1):
    x = np.sin(np.pi / 3 * u0 - np.pi / 6)           # marginal density (3/pi)/sqrt(1-x^2)
    y = np.sqrt(1 - x * x) / np.maximum(u1, 1e-300)  # conditional density ~ 1/y^2 above sqrt(1-x^2)
    return x, y

def facet_vec(x, y, f0, f1, R, ylo, yhi):
    """For samples with y in [ylo, yhi): return (count, noncollinear) for coset fractional
    coords (f0, f1) and disc radius R (per sample)."""
    n = len(x)
    sy = np.sqrt(y)
    K2 = int(np.ceil(R.max() / np.sqrt(ylo))) + 1
    K1 = int(np.ceil(R.max() * np.sqrt(yhi))) + 1
    nn = np.arange(-K2, K2 + 1)
    mm = np.arange(-K1, K1 + 1)
    # n index around -f1
    nbase = np.round(-f1).astype(np.int64)
    N_ = nbase[:, None] + nn[None, :]                       # (n, Nn)
    v = f1[:, None] + N_                                    # lattice coord along b2
    py = v * sy[:, None]
    mbase = np.round(-f0[:, None] - v * x[:, None]).astype(np.int64)  # (n, Nn)
    M_ = mbase[:, :, None] + mm[None, None, :]              # (n, Nn, Nm)
    u = f0[:, None, None] + M_ + v[:, :, None] * x[:, None, None]
    px = u / sy[:, None, None]
    mask = px * px + py[:, :, None] ** 2 < (R ** 2)[:, None, None]
    cnt = mask.sum(axis=(1, 2))
    # collinearity: integer offsets (M_, N_) of in-disc points; take first two, cross with all
    flat = mask.reshape(n, -1)
    Mi = M_.reshape(n, -1); Ni = np.broadcast_to(N_[:, :, None], M_.shape).reshape(n, -1)
    big = flat.shape[1]
    idx = np.arange(big)[None, :]
    first = np.where(flat, idx, big).min(axis=1)
    first_c = np.minimum(first, big - 1)
    m_a = np.take_along_axis(Mi, first_c[:, None], 1); n_a = np.take_along_axis(Ni, first_c[:, None], 1)
    flat2 = flat.copy(); flat2[np.arange(n), first_c] = False
    second = np.where(flat2, idx, big).min(axis=1); second_c = np.minimum(second, big - 1)
    m_b = np.take_along_axis(Mi, second_c[:, None], 1); n_b = np.take_along_axis(Ni, second_c[:, None], 1)
    cross = (Mi - m_a) * (n_b - n_a) - (Ni - n_a) * (m_b - m_a)
    noncol = ((cross != 0) & flat).any(axis=1) & (cnt >= 3)
    return cnt, noncol

def run(mu, N, seed, chunk_elems=1.2e7):
    sob = qmc.Sobol(d=7, scramble=True, seed=seed)
    U = sob.random(N)
    x, y = haar_from_uniform(U[:, 0], U[:, 1])
    t0, t1, g0, g1, phi = U[:, 2], U[:, 3], U[:, 4], U[:, 5], U[:, 6]
    facet = np.zeros(N, bool); cnt_first = np.zeros(N, np.int64); jfirst = np.full(N, -1, np.int64)
    slow = y >= YMAX
    fast = ~slow
    bands = [(1.0 * 0.86, 2.0), (2.0, 4.0), (4.0, 8.0), (8.0, 16.0), (16.0, 32.0), (32.0, YMAX)]
    for (ylo, yhi) in bands:
        sel = np.where(fast & (y >= ylo) & (y < yhi))[0]
        if len(sel) == 0:
            continue
        active = sel.copy()
        j = 0
        while len(active) > 0:
            R = np.sqrt(2 * (j + phi[active]) * mu)
            f0 = np.mod(t0[active] + j * g0[active], 1.0)
            f1 = np.mod(t1[active] + j * g1[active], 1.0)
            # chunking by memory
            K2 = int(np.ceil(R.max() / np.sqrt(ylo))) + 1
            K1 = int(np.ceil(R.max() * np.sqrt(yhi))) + 1
            per = (2 * K1 + 1) * (2 * K2 + 1)
            cs = max(1, int(chunk_elems // per))
            hit_all = np.zeros(len(active), bool); nc_all = np.zeros(len(active), bool); c_all = np.zeros(len(active), np.int64)
            for s in range(0, len(active), cs):
                sl = slice(s, s + cs)
                cnt, noncol = facet_vec(x[active[sl]], y[active[sl]], f0[sl], f1[sl], R[sl], ylo, yhi)
                hit_all[sl] = cnt > 0; nc_all[sl] = noncol; c_all[sl] = cnt
            hit = hit_all
            facet[active[hit]] = nc_all[hit]
            cnt_first[active[hit]] = c_all[hit]
            jfirst[active[hit]] = j
            active = active[~hit]
            j += 1
    # slow path
    for i in np.where(slow)[0]:
        sy = np.sqrt(y[i]); j = 0
        while True:
            R = np.sqrt(2 * (j + phi[i]) * mu)
            f0 = (t0[i] + j * g0[i]) % 1.0; f1 = (t1[i] + j * g1[i]) % 1.0
            K2 = int(np.ceil(R / sy)) + 1
            nn = np.arange(-K2, K2 + 1) + int(np.round(-f1))
            v = f1 + nn; py = v * sy
            ok = np.abs(py) < R
            pts = []
            for vv, nv in zip(v[ok], nn[ok]):
                half = np.sqrt(max(R * R - (vv * sy) ** 2, 0.0)) * sy
                mb = -f0 - vv * x[i]
                ms = np.arange(int(np.floor(mb - half)) - 1, int(np.ceil(mb + half)) + 2)
                uu = f0 + ms + vv * x[i]
                inside = (uu / sy) ** 2 + (vv * sy) ** 2 < R * R
                for m_ in ms[inside]:
                    pts.append((int(m_), int(nv)))
            if pts:
                c = len(pts); nc = False
                if c >= 3:
                    a = pts[0]; b = pts[1]
                    for p in pts[2:]:
                        if (p[0] - a[0]) * (b[1] - a[1]) - (p[1] - a[1]) * (b[0] - a[0]) != 0:
                            nc = True; break
                facet[i] = nc; cnt_first[i] = c; jfirst[i] = j
                break
            j += 1
    return facet, cnt_first, jfirst, slow.sum()

if __name__ == "__main__":
    mus = json.loads(sys.argv[1]); L = int(sys.argv[2]); seed = int(sys.argv[3]); out = sys.argv[4]
    res = []
    for mu in mus:
        t = time.time()
        facet, cnt, jf, nslow = run(mu, 2 ** L, seed)
        P = facet.mean()
        res.append(dict(mu=mu, N=2 ** L, seed=seed, P=float(P), P1=float((cnt == 1).mean()),
                        P2=float(((cnt >= 2) & ~facet).mean()), Ej=float(jf.mean()), nslow=int(nslow), t=time.time() - t))
        print(f"mu={mu:.5g} P={P:.6f} P1={res[-1]['P1']:.4f} P2={res[-1]['P2']:.4f} Ej={res[-1]['Ej']:.2f} slow={nslow} t={time.time()-t:.1f}s", flush=True)
        json.dump(res, open(out, "w"), indent=1)
