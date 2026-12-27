"""h235: the derived law for the curvature-visible share, against the three measurements.

Derivation (stated in NOTE.md):
  stretch with minimiser denominator k has beta'-width 2 gamma^(1/3)/k and dbeta'/dx = 2 gamma, so
  ell(k) = gamma^(-2/3)/k;  D(k) = gamma ell^2 = gamma^(-1/3)/k^2;  D >= 1  iff  k <= gamma^(-1/6).
  Number of (k,j) stretches per sweep ~ phi(k), the mean of b over a stretch is ~ gamma^(1/3)/2 for every
  k <= gamma^(-1/6) (the k^2 gamma term is negligible there), so mass(k) ~ ell(k) gamma^(1/3) = gamma^(-1/3)/k.
  share(gamma) = sum_{k <= gamma^(-1/6)} phi(k)/k  /  sum_{k <= K_0} phi(k)/k  ->  gamma^(-1/6)/K_0
               = gamma^(1/6)/1.1447 = 0.8736 gamma^(1/6).
Averaged over the top octave with the mass weight gamma^(1/3) dx.
"""
import json
import numpy as np
from sympy import totient

KMAX = 4000
PHI = np.array([0] + [int(totient(k)) for k in range(1, KMAX + 1)], dtype=float)
CUM = np.cumsum(PHI / np.maximum(np.arange(KMAX + 1), 1))  # sum_{k<=n} phi(k)/k


def S(n):
    n = int(max(0, min(KMAX, np.floor(n))))
    return CUM[n]


def share_derived(Y, exact_sums=True):
    X = np.sqrt(Y) / 2
    x = np.linspace(X, 2 * X, 20001)
    g = Y / x ** 3
    w = g ** (1.0 / 3.0)                      # mass weight per column
    if exact_sums:
        num = np.array([S(gi ** (-1.0 / 6.0)) for gi in g])
        den = np.array([S(1.1447 * gi ** (-1.0 / 3.0)) for gi in g])
        s = num / den
    else:
        s = 0.8736 * g ** (1.0 / 6.0)
    return float(np.trapezoid(s * w, x) / np.trapezoid(w, x))


meas = {8: (0.2673, 0.0010), 10: (0.1755, 0.0006), 12: (0.1163, 0.0003)}
out = {}
print("%4s %10s %10s %10s %8s" % ("e", "measured", "derived", "asympt", "ratio"))
for e in (8, 10, 12):
    Y = 10.0 ** e
    d = share_derived(Y, True)
    a = share_derived(Y, False)
    m, se = meas[e]
    out[e] = {"measured": m, "se": se, "derived_exact_sums": d, "derived_asymptotic": a,
              "ratio": m / d}
    print("%4d %10.4f %10.4f %10.4f %8.3f" % (e, m, d, a, m / d))

ms = np.array([meas[e][0] for e in (8, 10, 12)])
es = np.array([8.0, 10.0, 12.0])
slope = np.polyfit(es * np.log(10), np.log(ms), 1)[0]
out["measured_exponent"] = float(slope)
out["derived_exponent"] = -1.0 / 12.0
print("measured decay exponent in Y: %.4f   derived -1/12 = %.4f" % (slope, -1 / 12))
json.dump(out, open("law.json", "w"), indent=1)
