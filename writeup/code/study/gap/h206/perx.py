"""h206: per-x accounting of the indicator flips against the alpha-wraps, to identify
every flip that the band-divisor count does not explain (the 'a-motion' term of P3)."""
import json
import math

import numpy as np

from real_window import indicators, K0C

Y0, X, G = 10**8, 5000, 8000
H = 0.346 * Y0 ** (1 / 3.0)
x = np.arange(X + 1, 2 * X + 1, dtype=np.float64)
gmin = Y0 / (2.0 * X) ** 3
wmax = int(math.ceil(3 * K0C * gmin ** (-1 / 3.0)))
flips = np.zeros(x.shape, dtype=np.int32)
wraps = np.zeros(x.shape, dtype=np.int32)
# sign changes of alpha - a that are NOT at a wrap of alpha (a overtakes alpha, or alpha
# overtakes a in the ordinary way): we separate them by the sign of d(alpha-a)/dY
up_nowrap = np.zeros(x.shape, dtype=np.int32)
prev = None
for i in range(G + 1):
    Y = Y0 + i * (H / G)
    ind, a, g, al = indicators(Y, x, wmax)
    if prev is not None:
        pind, pal, pa = prev
        w = al < pal
        f = ind != pind
        wraps += w
        flips += f
        up_nowrap += (f & ~w & (ind > pind))
    prev = (ind, al, a)
d = {}
for xi in range(X + 1, 2 * X + 1):
    n = math.floor((Y0 + H) / xi) - math.floor(Y0 / xi)
    if n:
        d[xi] = n
dv = np.array([d.get(int(xx), 0) for xx in x], dtype=np.int32)
exc = flips - 2 * wraps
out = dict(
    Y0=Y0, X=X, grid=G, H=H, wmax=wmax,
    wraps_total=int(wraps.sum()), divisor_total=int(dv.sum()),
    per_x_wraps_equal_divisors=bool(np.array_equal(wraps, dv)),
    flips_total=int(flips.sum()), up_nowrap_total=int(up_nowrap.sum()),
    excess_total=int(exc.sum()),
    n_x_with_excess=int((exc != 0).sum()),
    excess_hist={str(int(v)): int((exc == v).sum()) for v in np.unique(exc)},
    n_x_flips_without_wrap=int(((flips > 0) & (wraps == 0)).sum()),
    x_flips_without_wrap=[int(x[j]) for j in np.where((flips > 0) & (wraps == 0))[0][:20]],
    flips_of_those=[int(flips[j]) for j in np.where((flips > 0) & (wraps == 0))[0][:20]],
    # analytic bound on the threshold motion over the window
    max_da=float(0.346 * Y0 ** (1 / 3.0) * (K0C * (2 * X) / Y0 ** (1 / 3.0)) / (X + 1) ** 2
                 + 0.346 * Y0 ** (1 / 3.0) * (K0C * (2 * X) / Y0 ** (1 / 3.0)) ** 2 / (X + 1) ** 3),
    expected_a_overtakes=float(X * K0C * 0.346),
)
out["expected_a_overtakes"] = float(X * (0.346 * K0C / (X + 1)))
json.dump(out, open("perx.json", "w"), indent=1)
print(json.dumps(out, indent=1))
