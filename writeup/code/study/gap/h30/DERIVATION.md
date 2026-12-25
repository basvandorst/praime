# gapH30: the hull-vertex residual law and the vertex-count constant, derived (loops 355-358)

Setting (section 49): lattice points (a, b), b = floor(p/a) + 1, above the hyperbola ab = p over the band
(p^0.41, sqrt p]; exact lower hull; vertex residual r = ab - p = a * delta, delta = vertical distance to the curve.

## 1. Local model (derived)
Near a0 the curve is its tangent plus curvature kappa = f''(a0) = 2p/a0^3 (parabola; valid over the hull-edge scale
kappa^(-1/3) ~ a0/(2p)^(1/3) ~ x^(1/6) << a0, section 40). Fix a primitive direction (q, p'), q = horizontal step.
Lattice lines of that slope have intercepts spaced 1/q. Let T0 be the intercept of the tangent line of slope p'/q.
Lines with intercept < T0 hold no lattice point above the curve (convexity). The lines above T0 have gaps
D_m = (m + phi)/q, m = 0, 1, ..., phi uniform on [0, 1) (random tangent slope). On the line with gap D the points
above the curve are those with |u| < sqrt(2D/kappa) (u = horizontal distance from the tangent point); in units of the
point spacing q the interval has width W_m = 2 sqrt(2 (m + phi) / lambda), lambda = kappa q^3.
The supporting line of the point set in direction (q, p') is the first line with >= 1 point; the direction is a hull
EDGE iff that line carries >= 2 points (the hull edges of a point set are exactly the supporting lines with two or more
points of the set: proved, elementary). The lattice points on consecutive lines of one direction are shifted by a fixed
amount s = (p')^(-1)/q mod 1 (exact lattice structure): phases theta_m = theta_0 + m s, with theta_0 and s
equidistributed over directions (heuristic: equidistribution). Independent uniform phases is the cruder variant.

## 2. Edge probability and the vertex count (derived; one closed form proved inside the model)
P_edge(lambda) = E_phi sum_m [prod_{j<m} P(line j empty)] P(line m has >= 2 points).
With independent phases and interval width W: P(>= 1) = min(W, 1), P(>= 2) = clip(W - 1, 0, 1).
For lambda <= 2 (proved in the model): three ranges of phi (W_0 >= 2; 1 <= W_0 < 2; W_0 < 1 with line 1 then having
W_1 >= 2) give P_edge(lambda) = (1 - lambda/2) + (5/24) lambda + (1/24) lambda = 1 - lambda/4.
Numerically (model.py): P_edge = 0.75, 0.5, 0.195, 0.045, 0.0055 at lambda = 1, 2, 4, 8, 16: no sharp cutoff; the
brief's effective cutoff c_Q = 1.18 is the sharp-cutoff equivalent of this smooth decay.
Counting directions: coprime (q, p') with p'/q in a slope interval d(sigma) and q in dq number (6/pi^2) q dq d(sigma).
The tangent slope sweeps d(sigma) = kappa da. With lambda = kappa q^3, q dq = (1/3) kappa^(-2/3) lambda^(-1/3) dlambda:
  V = (2/pi^2) I * integral kappa(a)^(1/3) da,   I = integral_0^inf lambda^(-1/3) P_edge(lambda) dlambda.
The integral of kappa^(1/3) is the affine perimeter (section 38, 47); for the hyperbola kappa^(1/3) = (2p)^(1/3)/a, so
  V = C_v (2p)^(1/3) ln(A/z),  C_v = 2I/pi^2,  c' = V/(p^(1/3) ln(A/z)) = 2^(1/3) C_v.
Results: independent phases I = 2.662 (quadrature), C_v = 0.5395, c' = 0.680; exact rotation phases (model2.py, MC)
I = 2.709, C_v = 0.549, c' = 0.692. The lambda <= 2 part of I is (3/2) 2^(2/3) - (3/20) 2^(5/3) = 1.905 exactly.

## 3. Residual law (derived)
A vertex is an endpoint of an edge. On the supporting line (gap (m + phi)/q) the extreme points sit at v in
(W/2 - 1, W/2] in spacing units and have delta * q = (m + phi) - lambda v^2 / 2. With r = a0 delta and
a0 / q = a0 kappa^(1/3) lambda^(-1/3) = (2p)^(1/3) lambda^(-1/3):
  rho := r / p^(1/3) = 2^(1/3) lambda^(-1/3) (delta q).
The law of rho is the mixture over edges (lambda with weight lambda^(-1/3) P_edge, phi, phases) of the endpoint values.
Cap (derived): for m = 0 the endpoint residual is below sqrt(2 phi lambda) - lambda/2, so
rho <= 2^(1/3) max_lambda [sqrt(2 lambda) - lambda/2] lambda^(-1/3) = 2^(1/3) * 0.9449 (at lambda = 1/2) = 1.19,
with rare m >= 1 contributions slightly above (model max 1.23-1.24): the measured hard cap 1.15-1.23 (sections 49 and
below) is the sagitta cap of the first lattice line.
Exact-expectation check (section 49): the vertex density at rho = 0 must be 1/c' (E #{r <= h} = h ln(A/z)).
Model with rotation phases: density on [0, 0.02] = 1.440 against 1/c' = 1.446 (consistent to 0.4 %);
independent phases: 1.40-1.43 against 1.471 (3-5 % low: the independence heuristic is the error).

## 4. Comparison (computed; registered for two fresh primes before their hulls were computed)
Model (rotation / independent): mean 0.414 / 0.417, median 0.376 / 0.378, q90 0.822 / 0.825, q99 1.066 / 1.068,
max 1.23 / 1.24, fraction of two-point edges 0.583 / 0.575, c' 0.692 / 0.680. Points per edge: finite mean, infinite
variance (W ~ lambda^(-1/2)), so the MC mean (4.9-5.2) is noisy and cutoff-sensitive; frac2 is the robust statistic.

| p | vertices | c' | mean | median | q90 | q99 | max | pts/edge | frac2 | KS vs model |
|---|---|---|---|---|---|---|---|---|---|---|
| 1e8+7 (build) | 506 | 0.657 | 0.459 | 0.433 | 0.890 | 1.071 | 1.148 | 5.01 | 0.542 | 0.083 |
| 1e9+7 (build) | 1248 | 0.669 | 0.412 | 0.379 | 0.813 | 1.050 | 1.156 | 4.87 | 0.575 | 0.023 |
| 1e10+19 (build) | 3133 | 0.702 | 0.416 | 0.385 | 0.808 | 1.066 | 1.198 | 4.61 | 0.585 | 0.022 |
| 1e11+3 (seen) | 7289 | 0.689 | 0.426 | 0.393 | 0.829 | 1.062 | 1.200 | 4.87 | 0.577 | 0.032 |
| 7e10+33 (fresh) | 6358 | 0.686 | 0.427 | 0.380 | 0.845 | 1.063 | 1.225 | 4.80 | 0.573 | 0.032 |
| 3e11+77 (fresh) | 10972 | 0.689 | 0.422 | 0.386 | 0.831 | 1.053 | 1.226 | 4.89 | 0.578 | 0.020 |

Registered clauses P1-P10 (PREDICTION.txt, sha da4b24c8..., 12:05:09 UTC; hulls of 7e10 and 3e11 computed after):
10/10 at both fresh primes. The 1e11 stats had been read before the model was built (not fresh); the model has no
fitted parameter, so nothing was tuned on it. Histogram bins 1-3 within 10 % of the model at all p >= 1e9; bin 0 runs
8-19 % low at 1e11 and 7e10 and 9 % low at 3e11: the arithmetic fluctuation of the single p (section 49) is visible
only in the first bin. The "hump near 0.2-0.3" of section 49 is therefore not a feature of the law: the law is
monotone decreasing from rho = 0 (model: 0.156, 0.149, 0.140, 0.129, ... per 0.11 bin); the hump is the first-bin
deficit of individual primes.

## 5. Cross-check on the circle (computed)
The same constant applies to any convex curve: V = C_v integral kappa^(1/3) ds. Quarter circle of radius sqrt p:
V = (pi/2) C_v p^(1/3) = 0.86 p^(1/3) (rotation model; 0.85 independent); section 47 measured 0.87, 0.91, 0.87, 0.84
at p = 1e6, 4e6, 1e8, 1e10. Full disc of radius R: 2 pi C_v R^(2/3) = 3.45 R^(2/3) (Balog-Barany give the order).

## 6. Labels
Proved: edge = supporting line with >= 2 points; P_edge = 1 - lambda/4 for lambda <= 2 within the model; the
cap value 2^(1/3) * 0.9449 for m = 0. Derived: the local model, the direction-count integral, c' = 2^(1/3) (2/pi^2) I,
the residual mixture. Heuristic: equidistribution of (phi, theta_0, s), the parabola over one edge, no interaction
between neighbouring directions (edges are counted direction by direction; consistency with the exact density-at-zero
identity to 0.4 % supports it). Computed: I, c' = 0.692, the quantiles, the fresh-prime tests. Nothing fitted.
Classical: Klein sails and best approximations, Farey/coprime-pair counting (6/pi^2), the affine-perimeter order
(Balog-Barany 1991, Barany-Larman). Ours: the direction-by-direction model with its lattice-line phases, the closed
form 1 - lambda/4, the constant c' = 0.69 (C_v = 0.55 per unit affine perimeter), the residual law with its cap, the
monotone-density correction of section 49, the circle cross-check.
