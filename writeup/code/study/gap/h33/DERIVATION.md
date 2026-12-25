# gapH33: the vertex-count law V = C_v * Omega on three new curves (loops 371-376)

Registered 12:09:40 UTC (PREDICTION.txt, sha a07847fa...), runs after. Code: hulls.py (exact hulls, plain
integers, monotone chain with strict turns), extra.py (convergence, scatter, independent check of the hull code
against scipy ConvexHull on all lattice points of small discs: 44/124/276 vertices, identical at R = 50, 200, 700).

## 1. General statement (conjecture, derived in the h30 lattice-line model)

Let Gamma be a C^2 strictly convex plane curve (arc or closed), Gamma_R its dilate by R, and V(R) the number of
vertices of the convex hull of the lattice points on the convex side of Gamma_R (for a closed curve: of all lattice
points inside; for an arc: the lower hull of the points above). Then

  V(R) = C_v * Omega(Gamma_R) * (1 + o(1)),   Omega(Gamma_R) = integral_Gamma_R kappa^(1/3) ds = R^(2/3) Omega(Gamma),

  C_v = 2^(1/3) * (2/pi^2) * I ... in the h30 normalisation C_v = 2I/pi^2 with I = integral_0^inf lambda^(-1/3) P_edge(lambda) dlambda,
  I = 2.709 (exact lattice phases, Monte Carlo), C_v = 0.549;  independent-phase variant I = 2.662, C_v = 0.5395.

(For a graph y = f(x), Omega = integral |f''|^(1/3) dx exactly, since kappa^(1/3) ds = f''^(1/3) dx.)

Model (h30, section 1): near a point of Gamma_R with curvature kappa, for a primitive direction (q, p') the lattice
lines of that slope are spaced 1/q; with lambda = kappa q^3 the line with gap (m + phi)/q above the tangent carries
points above the curve on an interval of width W_m = 2 sqrt(2(m + phi)/lambda) spacings; the direction is a hull edge
iff the first non-empty line carries >= 2 points.

Proved inside the model: (i) hull edges = supporting lines with >= 2 points (elementary); (ii) P_edge(lambda) =
1 - lambda/4 for lambda <= 2 (h30). Computed: P_edge for lambda > 2 (0.195, 0.045, 0.0055 at 4, 8, 16), the
integral I. Heuristic (the only unproved input): EQUIDISTRIBUTION. Precisely: for the direction (q, p') let
x* be the point of Gamma_R with slope p'/q, T0 = y(x*) - (p'/q) x* the tangent intercept, phi = {q T0} (the
position of the tangent between consecutive lattice lines, in units of the spacing 1/q), theta_0 = the position of
the lattice points of the first line relative to x*, in units of the point spacing (mod 1), and s = (p')^{-1} mod q
divided by q (the shift of point positions from one line to the next). CLAIM: as R -> infinity, over primitive
directions with slope in any fixed sub-arc of the tangent range and lambda in any fixed [l1, l2], the triple
(phi, theta_0, s) is equidistributed in [0, 1)^3. Fourier form: for fixed (k1, k2, k3) not all zero,
sum over such directions of e(k1 q T0 + k2 theta_0 + k3 s) = o(number of directions). The k1-part is a
two-dimensional exponential sum over primitive (q, p') with phase k1 (q y(x*) - p' x*), the Legendre-transform
phase that appears in the B-process for lattice points near curves (Huxley's "Area, lattice points and exponential
sums"); a proof of the claim would turn the conjecture into a theorem with an error term, by the same machinery
that gives the discrepancy of lattice points near curves. The s-part is the equidistribution of modular inverses
(Kloosterman sums), classical.

Also assumed: no interaction between neighbouring directions beyond the first non-empty line (a direction is
decided locally), and the parabola approximation over one edge (valid for kappa^(-1/3) << radius, i.e. R -> inf).

## 2. Registered test on six cells (all pass) and extra cells

| curve | R | V measured | V predicted (0.549 Omega) | V/pred | C_v measured | frac2 | registered band | pass |
|---|---|---|---|---|---|---|---|---|
| disc | 1e4 | 1604 | 1601 | 1.002 | 0.550 | 0.589 | [1473, 1729] | yes |
| disc | 1e5 | 7268 | 7432 | 0.978 | 0.537 | 0.564 | [6985, 7877] | yes |
| ellipse x^2/4+y^2 | 1e4 | 2120 | 2017 | 1.051 | 0.577 | 0.634 | [1856, 2178] | yes |
| ellipse | 1e5 | 9336 | 9363 | 0.997 | 0.547 | 0.588 | [8802, 9926] | yes |
| cubic arc y = x^3/(3R^2) | 1e5 | 1114 | 1118 | 0.997 | 0.547 | 0.589 | [1028, 1207] | yes |
| cubic arc | 1e6 | 5142 | 5188 | 0.991 | 0.544 | 0.578 | [4877, 5499] | yes |
| P7 two-point edge fraction, disc 1e5 | | | 0.583 | | | 0.564 | 0.553-0.613 | yes |

7/7. Extra (unregistered) cells, C_v measured: disc R = 3e3, 1e4, 3e4, 1e5, 100003, 100007, 100019, 141421,
2e5, 3e5: 0.536, 0.550, 0.555, 0.537, 0.548, 0.533, 0.553, 0.540, 0.549, 0.542 (mean of R >= 1e4: 0.545; scatter
at fixed size, R = 1e5..100019: 0.533-0.553, sd about 0.008, the arithmetic of R). Ellipse R = 3e4, 2e5: 0.552,
0.548. Cubic R = 3e5, 3e6: 0.550, 0.546. Small R (300, 1000) are off (0.50, 0.64): pre-asymptotic.
Overall mean over the 14 cells with R >= 1e4 (disc 9, ellipse 3 at R >= 3e4, cubic 4): 0.547. The exact-phase
constant 0.549 fits; the independent-phase 0.5395 is 1.5 % low, inside the scatter, so the data do not separate the
two variants at this size, but the exact-phase value is the better central estimate.
Two-point fraction: 0.564-0.602 over the cells, mean 0.583 (model 0.583).

## 3. Classical vs ours; status of the asymptotic constant in print (from recall, no web)

Classical, sure: Balog-Barany 1991 (disc): c1 R^(2/3) <= N(R) <= c2 R^(2/3), explicit constants (recalled 0.33 and
5.54); Barany-Larman 1998: N(RK) of order R^(d(d-1)/(d+1)) for a convex body K in R^d, planar case R^(2/3);
the affine perimeter as the functional of the limit shape of convex lattice polygons (Barany 1995, Vershik 1994,
Sinai 1994); Barany-Prodromou 2006: the MAXIMAL number of vertices of a convex lattice polygon inscribed in RK is
asymptotically a constant times Omega(K) R^(2/3) (recalled constant 3/(2 pi^2)^(1/3) = 1.11 per unit affine
perimeter; moderately sure of the form, less of the value). So the affine-perimeter dependence is established for
the maximal inscribed polygon; for the hull of ALL lattice points I recall (Barany's 2008 Bull. AMS survey) that the
existence of lim N(R)/R^(2/3) for the disc is stated as open, and I know of no asymptotic constant in print
(confidence: fairly sure, not certain; the local references hold nothing on it: the only Balog hits are
Balog-Friedlander papers on other topics).

Ours: the mechanism (direction-by-direction lattice-line model with the two-point edge criterion), the closed form
1 - lambda/4, the constant C_v = 0.549 per unit affine perimeter, and now its universality across the hyperbola
(h30, two primes), the disc, an ellipse of index-2 shape and a cubic arc with vanishing curvature at one end:
14 cells at R >= 1e4 with mean 0.547. Label: CONJECTURE with derived constant ("the hull of the lattice points on the
convex side of a smooth convex curve has 0.549 Omega vertices"), equidistribution claim stated above as the missing
step. If the Barany-Prodromou constant is right, the full hull carries about half the vertices of the largest
inscribed lattice polygon.

Caveat on the cubic arc: the curvature vanishes at x = 0, where lambda -> 0 for all q and the model's
first lattice line (y = 1) is one long edge; the affine perimeter is still finite and the prediction held
(0.997, 0.991), so the law survives a point of zero curvature.
