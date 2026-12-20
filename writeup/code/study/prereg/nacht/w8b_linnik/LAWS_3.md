# W8b Linnik in F2[t]: LAWS_3 (registered 2026-12-17, before the data it governs exists)

Context: LAWS_1 L6 and LAWS_2 M6 (the "Frobenius link": classes a and a^2 share their least degree 0.4 percent
more often than the ST model expects) PASSED, but an exploratory control (explore/maps_*, mapsb_*, mapsc_*,
D = 12..14, run after LAWS_2's test) shows the same +0.45..0.6 percent for a^3, a^4, a^5, g*a (generic fixed g)
and t^100*a: it is a model baseline (ST's per-class least-degree laws are slightly too wide), not Galois.
The control also showed a real pair structure along t-orbits: a and t^r a share their least degree LESS often,
relative deficit vs the generic baseline 0.022/0.019/0.017 (r = 1), 0.016/0.013/0.012 (r = 2), 0.010/0.007/0.006
(r = 3) at D = 12/13/14. Post hoc mechanism to be tested: the reciprocal law N_k(m, a) = N_k(m*, t^k iota(a))
maps one class mod m* followed across degrees onto the t-orbit c t^k mod m, so the negative cross-degree
covariance (LAWS_2 M1) of one class becomes an anticorrelation between neighbours on a t-orbit.

Test data (does not exist yet): linnik3c.c (sha256 d790a0465bd094a1e9c3768c0b8521f72cda6379211e64eb699696d8aeb745c7),
maps.py (67d247a8807d9954665aae7400aea51c3b74bbd95e01bd3b8f1cbdc3410ac04b):
- test3/maps_16.txt = `linnik3c 27 16 irr` (all 4080 prime moduli; this statistic was never computed at D = 16)
- test3/maps_18.txt = `linnik3c 28 18 irrsample 300 4242` (300 fresh random prime moduli, new seed).
Ratio r(map) = (number of classes with P(m,a) = P(m,map(a)), summed over moduli) / (ST expectation).
Baseline B = (r(g a) + r(t^100 a)) / 2. Relative deficit d(map) = 1 - r(map)/B.

## T1 (ordering) r(t a) < r(t^2 a) < r(t^3 a) < B, at D = 16 and at D = 18.
## T2 (size, geometric extrapolation from D = 12..14, band x[0.6, 1.5])
D=16: d(t a) in [0.0080, 0.0200], d(t^2 a) in [0.0055, 0.0138];
D=18: d(t a) in [0.0062, 0.0155], d(t^2 a) in [0.0042, 0.0105].
## T3 (exact symmetry) r(t a) = r((t+1) a) to 1e-9 relative at D = 16 (sum over the sigma-closed set of all moduli).
## T4 (no Galois link) |r(a^2) - B| <= 0.002 at D = 16 and D = 18.
