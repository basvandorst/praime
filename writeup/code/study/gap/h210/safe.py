"""h210: exact a_x with a guaranteed minimiser range.
best_x = min_{k>=1} (k^2 gamma_x + ||k beta'_x||).  Any k with k^2 gamma >= current best cannot win,
so k <= sqrt(best/gamma) suffices; we run k to w0, then extend only the columns where best > w0^2 gamma.
Returns (ind, a, gamma, alpha, n_repaired, w_used_max)."""
import numpy as np

def best_exact(Y, xf, w0=16, wcap=100000):
    g = Y / xf**3.0
    bp = np.mod(Y / xf**2.0, 1.0)
    al = np.mod(Y / xf, 1.0)
    best = np.full(xf.shape, np.inf)
    for k in range(1, w0 + 1):
        t = np.mod(k * bp, 1.0)
        best = np.minimum(best, k * k * g + np.minimum(t, 1.0 - t))
    need = best > (w0 * w0) * g
    nrep = int(need.sum()); wmax = w0
    if nrep:
        idx = np.nonzero(need)[0]
        gb = g[idx]; bb = best[idx]; bpb = bp[idx]
        k = w0 + 1
        while idx.size and k <= wcap:
            t = np.mod(k * bpb, 1.0)
            bb = np.minimum(bb, k * k * gb + np.minimum(t, 1.0 - t))
            alive = bb > (k * k) * gb
            if not alive.all():
                best[idx[~alive]] = bb[~alive]
                idx = idx[alive]; gb = gb[alive]; bb = bb[alive]; bpb = bpb[alive]
            wmax = k; k += 1
        if idx.size:
            best[idx] = bb
    a = 1.0 - best
    return (al >= a).astype(np.int8), a, g, al, nrep, wmax
