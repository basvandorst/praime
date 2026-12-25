# The vertex-law constant computed exactly: I = 2.71252, C_v = 0.54967, 4I/pi = 3.4537 (loops 422–426)

Model (h30, model2.py convention): lines m = 0, 1, 2, ... above the tangent of a direction with parameter
lambda = kappa q^3; line m carries lattice points at positions theta_m + k (k in Z, unit = point spacing), and the
points above the curve are those in the OPEN interval (-W_m/2, W_m/2), W_m = 2 sqrt(2 (m + phi)/lambda);
theta_m = theta_0 + m s (mod 1); (phi, theta_0, s) uniform on [0,1)^3. Edge iff the first non-empty line has >= 2 points.

## 1. Exact reduction (proved)
With d_m = ||theta_m|| (distance to the nearest integer) the distances of the points to the interval centre are
d, 1 - d, 1 + d, 2 - d, ... in increasing order, so N_m >= 1 iff d_m < W_m/2 and N_m >= 2 iff 1 - d_m < W_m/2.
Hence, as sets of theta_0 on the circle:
- W_m < 1: at most one point; non-empty iff theta_0 in the arc A_m of length W_m centred at -m s;
- 1 <= W_m < 2: always non-empty; >= 2 points iff theta_0 in the arc B_m of length W_m - 1 centred at -m s + 1/2;
- W_m >= 2: always >= 2 points.
Let m1 = m1(lambda, phi) = the first m with W_m >= 1, i.e. m + phi >= lambda/8. Then
  P(edge | lambda, phi, s) = | B_{m1} \ union_{m < m1} A_m |   (Lebesgue measure on the circle),
an exact finite computation (union of at most m1 + 1 arcs). Checked against brute-force simulation of the lines on a
theta_0 grid of 20000 points for 200 random (lambda, phi, s): max difference 4.6e-5 (= grid resolution).
P_edge(lambda) = int_0^1 dphi int_0^1 ds P(edge | lambda, phi, s).

## 2. Closed forms
- lambda <= 2 (proved, confirms h30): m1 = 0 for phi >= lambda/8 (then P = min(W_0 - 1, 1)), m1 = 1 for phi < lambda/8
  with |A_0| = W_0 < 1 and W_1 >= 2 (since 2(1 + phi)/lambda >= 1), so P = 1 - W_0. Integrating: P_edge = 1 - lambda/4.
  Quadrature check at lambda = 0.5, 1, 1.5, 2: 0.874614, 0.749785, 0.624878, 0.499998 against 0.875, 0.75, 0.625, 0.5.
  Exact contribution to I: int_0^2 lambda^(-1/3)(1 - lambda/4) dlambda = (3/2) 2^(2/3) - (3/20) 2^(5/3) = 1.9048813.
- 2 < lambda <= 8: m1 in {0, 1}; for m1 = 1 the event is a two-arc problem (A_0 centred at 0 of length W_0, B_1 centred
  at 1/2 - s of length W_1 - 1): P = |B_1| - overlap, overlap = clip((|A_0| + |B_1|)/2 - D, 0, min) + the wrap term,
  D = ||1/2 - s||. Elementary but piecewise; evaluated numerically.
- Tail, lambda -> infinity (derived): the contributing s are within 2/lambda of 0 (measured: all the mass of P_edge at
  lambda = 128 lies in ||s|| < 4/lambda; 69 % in ||s|| < 1/lambda). For |delta| = ||s|| < 2/lambda the arcs A_m are
  nested inside the last one (centres drift by delta per line, half-lengths grow by 2/lambda per line), so the uncovered
  set is one gap of length 1 - W_{m1-1} = 4(1 - eps)/lambda centred at 1/2 - (m1 - 1) delta, where eps = m1 + phi - lambda/8
  in [0, 1); B_{m1} has length 4 eps/lambda and centre 1/2 - m1 delta: the centres differ by delta only. Overlap =
  (2/lambda) min(1 - |u|, 2 min(eps, 1 - eps)), u = lambda delta/2. Integrating over u in (-1, 1) and eps in [0, 1):
    P_edge(lambda) = (4/lambda^2) * 2 * int_0^1 [(1-u)^2/2 + u(1-u)] du = 8/(3 lambda^2).
  Measured P_edge * lambda^2: 2.711, 2.677, 2.669, 2.667, 2.667, 2.667 at lambda = 16, 32, 64, 128, 256, 512 (8/3 = 2.6667);
  fitted exponent -1.9992. (At lambda = 1024 the s-grid of 4096 points no longer resolves the 1/lambda window: 2.676.)
  Tail of I beyond Lambda: int_Lambda^inf lambda^(-1/3) (8/3) lambda^(-2) dlambda = 2 Lambda^(-4/3); at Lambda = 512:
  0.000488 (the measured octave parts decay by exactly 2^(4/3) = 2.52 per octave: 0.0788, 0.0302, 0.0119, 0.00471,
  0.00187, 0.000742 for [8,16] ... [256,512]).
  Correction to the tail law is O(lambda^(-3)) (non-nested arcs for |delta| slightly above 2/lambda, the m1 = 0 piece is
  absent for lambda > 8): at Lambda = 512 the law matches the computed value to 4 digits, so the tail error is < 1e-6 in I.

## 3. Numerical integration (computed)
pedge_exact.py: exact theta_0-measure (section 1), midpoint grid in s (Ns points), Gauss–Legendre in phi on each piece
between the breakpoints phi = lambda/8 - m (where m1 jumps), Gauss–Legendre in log lambda per octave on [2, 512].
  Ns = 4096, 24 phi nodes, 16 lambda nodes per octave:  I(<= 512) = 2.7120287  (66 s)
  Ns = 16384, 32 phi nodes, 24 lambda nodes per octave: identical to 3e-6 through lambda = 256 (2.7112895 vs 2.7112866);
  the last octave of this run exceeded the job's time limit.
  I = 2.7120287 + 0.000488 = 2.712517 +- 0.000010 (resolution 3e-6, tail-law error < 1e-6, generous bar).
  C_v = 2 I / pi^2 = 0.549671;   c' = 2^(1/3) C_v = 0.69253;   4 I / pi = 3.45368.

## 4. Comparison with Balog–Deshouillers (quoted by Bárány, lecture notes 2008, section 21: "turns out to be 3.453...")
Our model's constant for the disc, 2 pi C_v = 4 I / pi = 3.45368, agrees with the published limit 3.453... in every digit
quoted. The earlier 3.449 (sections 52, 64) came from h30's Monte Carlo (I = 2.709: 4e6 samples with lambda truncated at
400 and no tail correction); the exact computation removes the 0.1 % discrepancy. The exact disc average of section 63,
3.4503 +- 0.005, is also consistent with 3.4537 (within 0.7 se of the statistical bar, 0.1 % below).
Closed form: not found. mpmath.identify on I, I - I0 and 4I/pi with the constants pi, 2^(1/3), 2^(2/3), log 2, zeta(3)
returns only spurious quadratic surds; the lambda <= 2 part is exact, (3/2) 2^(2/3) - (3/20) 2^(5/3), the rest,
I1 = 0.807636, is a two-dimensional integral of a union-of-arcs measure and has no evident closed form.

## 5. Independent Monte Carlo check (mc_check.py; new code, direct line simulation with the d_m criterion)
See REPORT.md for the numbers (I_MC with its standard error, two-point-edge fraction).

## Status
Proved: the reduction of section 1, the lambda <= 2 law, the tail law 8/(3 lambda^2) (within the model). Computed: I to
+- 1e-5 and the constants. The model itself (equidistribution of (phi, theta_0, s)) is the conjectural input (sections 56,
61, 66); for the disc its consequence now matches Balog–Deshouillers' theorem to the digits quoted.

## 5 (filled). Monte Carlo and the second resolution
- Ns = 16384, 32 phi nodes, 24 lambda nodes per octave, full run (482 s): I(<= 512) = 2.7120318, against 2.7120287 at the
  lower resolution: difference 3e-6. Final: I = 2.71203 + 0.000488 = 2.712520 +- 0.000010.
- Monte Carlo (mc_check.py, 8e7 samples, lambda ∝ lambda^(-1/3) on [0, 512]): I(<= 512) = 2.70955 +- 0.00178
  (1.4 standard errors below the quadrature; consistent). Two-point-edge fraction: 0.5836 (section 52: 0.583).
