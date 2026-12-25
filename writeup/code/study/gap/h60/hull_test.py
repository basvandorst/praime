import numpy as np, json, sys
from sympy import nextprime

def V(Y):
    A = int(np.floor(np.sqrt(Y))); z = Y ** 0.41
    a = np.arange(int(np.floor(z)) + 1, A + 1, dtype=np.int64)
    y = (np.floor(Y / a)).astype(np.int64) + 1  # floor(Y/a)+1, Y real or int
    # exact for integer Y: use integer division
    if float(Y).is_integer():
        y = (int(Y) // a) + 1
    # lower hull, monotone chain (x increasing)
    pts = list(zip(a.tolist(), y.tolist()))
    hull = []
    for p in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            # keep if turn is counter-clockwise (lower hull); remove collinear
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(p)
    return len(hull)

Y0 = 2_000_000_000
rng = np.random.default_rng(60)
reals = Y0 + rng.uniform(0, 1.2e5, 200)
primes = []
p = Y0
while len(primes) < 200:
    p = int(nextprime(p)); primes.append(p)
ints = list(range(Y0, Y0 + 50))
Vr = np.array([V(x) for x in reals]); Vp = np.array([V(x) for x in primes]); Vi = np.array([V(x) for x in ints])
mu = 0.6925 * Y0 ** (1/3) * np.log(np.sqrt(Y0) / Y0 ** 0.41)
out = dict(mu=mu, real_mean=Vr.mean(), real_sd=Vr.std(ddof=1), prime_mean=Vp.mean(), prime_sd=Vp.std(ddof=1),
           ratio=Vp.mean() / Vr.mean(), frac_off5=float(np.mean(np.abs(Vp / Vr.mean() - 1) > 0.05)),
           frac_off10=float(np.mean(np.abs(Vp / Vr.mean() - 1) > 0.10)),
           int_mean=Vi.mean(), int_sd=Vi.std(ddof=1), int_sd_over_real_sd=Vi.std(ddof=1) / Vr.std(ddof=1),
           prime_max_dev=float(np.max(np.abs(Vp / Vr.mean() - 1))), Vp=Vp.tolist(), Vr=Vr.tolist(), Vi=Vi.tolist())
json.dump(out, open('out.json', 'w'))
for k, v in out.items():
    if k not in ('Vp', 'Vr', 'Vi'): print(k, v)
