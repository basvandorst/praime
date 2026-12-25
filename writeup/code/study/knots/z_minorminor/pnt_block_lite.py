import numpy as np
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
