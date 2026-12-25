# The boundary-count constant computed exactly: I_B = I + 8.6451534 = 11.357673, c'_B = 2.89977, B/V = 4.18713 (H73)

Model (h42 convention): lines m = 0, 1, 2, ... above the tangent of a direction with lambda = kappa q^3; line m carries
lattice points at theta_m + k (unit = point spacing), the points above the curve are those in (-W_m/2, W_m/2),
W_m = 2 sqrt(2 (m + phi)/lambda), theta_m = theta_0 + m s, (phi, theta_0, s) uniform on [0,1)^3. N_first = number of
points on the first non-empty line. Vertex law: I = int_0^inf lambda^(-1/3) P(N_first >= 2) dlambda = 2.712520 +- 1e-5 (h42).
Boundary-count law (section 104): I_B = int_0^inf lambda^(-1/3) E[(N_first - 1)^+] dlambda; MC gave 11.356 +- 0.004.

## 1. Reduction (proved)
(a) A unit lattice with uniform shift, cut by an open interval of length W, holds N in {floor W, floor W + 1} points,
    P(N = floor W + 1) = {W}; hence E[N] = W, P(N >= 1) = min(W, 1), P(N >= 2) = min((W - 1)^+, 1).
(b) Lines m < m1 (W_m < 1) hold at most one point, so (N_m - 1)^+ = 0 there; line m1 (first with W >= 1) is non-empty.
(c) lambda > 8: W_{m1}^2 = W_{m1-1}^2 + 8/lambda < 1 + 8/lambda < 2 (h42, Lemma for the 4/lambda bound), so N_{m1} <= 2
    and (N_first - 1)^+ = 1[edge] exactly: the integrands of I_B and I coincide for lambda > 8.
(d) lambda <= 8: m1 <= 1. If phi >= lambda/8, m1 = 0 and the first line is line 0 with W_0 >= 1: E = W_0 - 1,
    P_edge = min(W_0 - 1, 1). If phi < lambda/8, line 0 is non-empty on the arc A_0 (theta_0-measure W_0 < 1) and the
    event lives on line 1 otherwise; conditionally on theta_0 outside A_0 the phase theta_0 + s of line 1 is uniform
    once s is integrated (Fubini: s is uniform and independent of theta_0), so
        E(lambda, phi) = (1 - W_0)(W_1 - 1),   P_edge(lambda, phi) = (1 - W_0) min(W_1 - 1, 1).
    (This Fubini step is what makes the lambda <= 8 range a one-dimensional integral; for the vertex law it reproduces
    P_edge = 1 - lambda/4 on [0, 2] and the h42 quadrature on [2, 8].)
Hence
    I_B = I + Delta,   Delta = int_0^8 lambda^(-1/3) [E(lambda) - P_edge(lambda)] dlambda,
with E(lambda) = int_0^1 E(lambda, phi) dphi and P_edge(lambda) = int_0^1 P_edge(lambda, phi) dphi elementary.

Check of (d) against a direct line simulation (cmp.py, 4e5 samples per lambda, own code):
  lambda   0.01      0.1      0.5      1        2        4        7        8
  MC E     17.8605   4.9990   1.7515   1.0063   0.5058   0.1947   0.0616   0.0455    (se 0.0105 ... 0.0003)
  closed   17.868    5.0002   1.7508   1.0056   0.5061   0.1953   0.0620   0.0453
  and MC P_edge = MC E at lambda = 4, 7, 8, 16 (property (c)): 0.1947, 0.0616, 0.0455, 0.0108.

## 2. Closed forms in phi (derived)
Substituting phi = lambda t / 8 in the phi < lambda/8 piece gives W_0 = sqrt t and W_1 = sqrt(t + 8/lambda), so
    E(lambda) = (4 sqrt 2 / 3) lambda^(-1/2) - 1 + lambda/24 + (lambda/8) G(8/lambda),
    G(mu) = int_0^1 (1 - sqrt t)(sqrt(t + mu) - 1) dt   (elementary: G(mu) = (2/3)((1+mu)^(3/2) - mu^(3/2)) - 1/3
            - int_0^1 sqrt(t(t+mu)) dt, the last integral = [(2t+mu)/4 sqrt(t^2+mu t) - (mu^2/8) ln(2t+mu+2 sqrt(t^2+mu t))]_0^1).
Small lambda: E(lambda) = (4 sqrt2/3) lambda^(-1/2) - 1 + O(lambda^(1/2)); the h67 MC head term used E(l0) sqrt(l0) as the
coefficient (1.8756 at l0 = 1e-4 instead of 4 sqrt2/3 = 1.8856), a -0.009 error that its Riemann sum (+0.007) largely cancelled.
    P_edge(lambda) = int_{lambda/8}^{min(lambda/2,1)} (2 sqrt(2 phi/lambda) - 1) dphi + (1 - min(lambda/2, 1))^+
                     + (lambda/8) int_0^1 (1 - sqrt t) min(sqrt(t + 8/lambda) - 1, 1) dt,
kinks at lambda = 2 (W_0 reaches 2 at phi = 1), 8/3 and 4 (W_1 reaches 2 inside t in [0,1]: t = 4 - 8/lambda), 8.
The piece int_0^8 lambda^(-1/3) [(4 sqrt2/3) lambda^(-1/2) - 1 + lambda/24] dlambda = 16 - 6 + 4/5 = 10.8 exactly.
The remaining piece, with lambda = 8/mu:  8^(2/3) int_1^inf mu^(-8/3) G(mu) dmu = 0.4289183794325783 (30 digits agree
between the two orders of integration, closed.py).

## 3. Numbers (computed, mpmath dps 30, substitution lambda = u^6 to remove the endpoint singularity; exact3.py)
    A = int_0^8 lambda^(-1/3) E dlambda        = 11.22891837943257834   (= 10.8 + 0.42891837943257834, two routes agree to 30 digits)
    B = int_0^8 lambda^(-1/3) P_edge dlambda   =  2.58376502408928011   (B(0,2) = 1.904881262361839 = (3/2) 2^(2/3) - (3/20) 2^(5/3)
                                                                          to 22 digits; two cut layouts agree to 2e-23; h42 GL grid: 2.58374)
    Delta = A - B                              =  8.64515335534329824
    I_B = I + Delta                            = 11.357673 +- 0.000010   (the bar is I's)
    C_B = 2 I_B / pi^2 = 2.301546;  c'_B = 2^(1/3) C_B = 2.899766;  B/V = I_B / I = 4.187130.
The section-104 MC (11.356 +- 0.004, 8e7 samples) is 0.4 standard errors from the exact value.
A warning from this run: a two-dimensional mpmath quad over (lambda, phi) with the moving breakpoint phi = lambda/8
returned A = 11.22874, wrong by 1.8e-4, with no error flag (delta1d.py); the nested one-dimensional forms with every kink
split (exact2.py, exact3.py) and the mu-form agree. For such integrals split at every kink and remove endpoint singularities.

## 4. Distribution of the edge lattice-length (derived + computed)
Direction-weighted law p_k = P(N_first - 1 = k | edge) = mass_k / I, mass_k = int lambda^(-1/3) P(N_first - 1 = k) dlambda.
For lambda > 8 only k = 1 occurs. For lambda <= 8 the law follows from (a) and (d): N - 1 is floor(W) - 1 or floor(W)
with probability 1 - {W}, {W}. Tail (derived from the phi >= lambda/8 piece: the set {phi: W_0 in [k+1, k+2)} has measure
(2k+3) lambda/8 for lambda <= 8/(k+2)^2 and 1 - (k+1)^2 lambda/8 up to lambda = 8/(k+1)^2; the three lambda-integrals give
(4.8 + 8 - 8)(k+1)^(-7/3) at leading order):
    p_k ~ (4.8 / I) (k + 1)^(-7/3) = 1.7696 (k+1)^(-7/3).
So the mean edge length (in lattice steps) is finite, E[N - 1 | edge] = I_B / I = 4.187, but the second moment diverges
(sum k^2 k^(-7/3)): the longest of V ~ r^(2/3) edges has lattice length ~ V^(3/4) ~ r^(1/2), the chord-length scale
2 sqrt(2 r delta) of a flat direction at height delta ~ 1 below the curve (heuristic consistency, not a theorem here).
Numbers: see REPORT.md (kdist.py, independent MC mc_ib.py).

## Status
Proved within the model: reduction 1(a)-(d), the identity of the integrands for lambda > 8, the closed forms of section 2.
Computed: I_B to +- 1e-5 (inherits I). Derived: the k^(-7/3) tail. The model's equidistribution input is the same
conjectural (for general K) / theorem-matched (disc) input as in h42 and sections 92-104.
