"""h214: the jet datum of a band block in exact integer fractional parts.

For integer Y and integer column x:
  alpha_x = {Y/x}      = (Y mod x)/x                       (exact)
  beta'_x = {Y/x^2}    = (Y mod x^2)/x^2                   (exact)
  gamma_x = Y/x^3
  b_x     = min_{k>=1} ( k^2 gamma_x + ||k beta'_x|| )      (exact ||.|| in integers)
  ind_x   = 1[alpha_x >= 1 - b_x]                           (the vertex indicator)
Identity (proved, one line): x | x^2 so Y mod x^2 == Y (mod x), hence
  {x beta'_x} = {(Y mod x^2)/x} = ((Y mod x^2) mod x)/x = (Y mod x)/x = alpha_x.
"""
import numpy as np

def jet(Y, x):
    x = np.asarray(x, dtype=np.int64)
    x2 = x * x
    rx = Y % x
    r2 = Y % x2
    alpha = rx / x
    betap = r2 / x2
    gamma = Y / (x.astype(np.float64) ** 3)
    return alpha, betap, gamma, rx, r2, x, x2

def best_exact(Y, x, w0=24, wcap=200000):
    """b_x = min_k (k^2 gamma + ||k beta'||), exact fractional parts, guaranteed stop."""
    alpha, betap, gamma, rx, r2, x, x2 = jet(Y, x)
    best = np.full(x.shape, np.inf)
    for k in range(1, w0 + 1):
        t = (k * r2) % x2 / x2
        best = np.minimum(best, k * k * gamma + np.minimum(t, 1.0 - t))
    need = best > (w0 * w0) * gamma
    nrep = int(need.sum()); wmax = w0
    if nrep:
        idx = np.nonzero(need)[0]
        gb = gamma[idx]; bb = best[idx]; r2b = r2[idx]; x2b = x2[idx]
        k = w0 + 1
        while idx.size and k <= wcap:
            t = (k * r2b) % x2b / x2b
            bb = np.minimum(bb, k * k * gb + np.minimum(t, 1.0 - t))
            alive = bb > (k * k) * gb
            if not alive.all():
                best[idx[~alive]] = bb[~alive]
                idx = idx[alive]; gb = gb[alive]; bb = bb[alive]
                r2b = r2b[alive]; x2b = x2b[alive]
            wmax = k; k += 1
        if idx.size:
            best[idx] = bb
    b = best
    ind = (alpha >= 1.0 - b).astype(np.int8)
    return dict(ind=ind, b=b, alpha=alpha, betap=betap, gamma=gamma,
                nrep=nrep, wmax=wmax, x=x)

def octave(Y):
    """the top octave of the band: x in (sqrt(Y)/2, sqrt(Y)]"""
    top = int(np.floor(np.sqrt(Y)))
    foot = top // 2
    return np.arange(foot + 1, top + 1, dtype=np.int64)
