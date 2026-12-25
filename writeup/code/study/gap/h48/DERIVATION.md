# gapH48: variance over r of the vertex count, correlations between directions, pointwise conjecture

Loops 452-456 (fork, hand-off). Registered: PREDICTION.txt, sha 07b83c7b..., 15:05:26 UTC, before any hull run.

## 1. No-correlation prediction (derived)
f_0 = sum_v E_v. If the E_v were independent, Var f_0 = sum_v P(1-P) = C_var Omega r^(2/3) with
C_var = (2/pi^2) int lambda^(-1/3) P_edge (1-P_edge) dlambda, by the direction count of section 70 (Lemma 6).
From h42's exact table (I reproduced: 2.712520): J = int lambda^(-1/3) P(1-P) = 0.948000 (exact part on [0,2]: 0.327401; tail 2 L^(-4/3) = 0.000488),
C_var = 0.19210, C_var/C_v = 0.3495. Relative sd: sd(f_0)/f_0 = sqrt(C_var/Omega)/C_v * r^(-1/3) (PREDICTION.txt's line "sqrt(C_var/C_v) r^(-1/3)" dropped the Omega; the clauses C1, C2 do not use it).

## 2. Registered test (computed): 400 random real r in [R, 1.01R], hull by column extremes + monotone chain (h47 code)
V_hat = Var(r^(-2/3) f_0) rbar^(4/3); V_pred = C_var Omega rbar^(2/3).

| body | R | mean r^(-2/3) f_0 | 0.54967 Omega | V_hat | V_pred | ratio (se) | ratio/|Gamma| | skew | kurt |
|---|---|---|---|---|---|---|---|---|---|
| disc | 2000 | 3.4474 | 3.4537 | 514 | 192 | 2.68 (0.19) | 0.335 | 0.21 | 3.06 |
| disc | 8000 | 3.4467 | 3.4537 | 1454 | 484 | 3.00 (0.21) | 0.375 | 0.14 | 2.62 |
| disc | 32000 | 3.4561 | 3.4537 | 4327 | 1220 | 3.55 (0.25) | 0.443 | 0.17 | 2.97 |
| ellipse | 2000 | 2.9126 | 2.9129 | 113 | 162 | 0.698 (0.049) | 0.349 | -0.20 | 2.86 |
| ellipse | 8000 | 2.9133 | 2.9129 | 279 | 409 | 0.682 (0.048) | 0.341 | 0.03 | 2.87 |
| ellipse | 32000 | 2.9148 | 2.9129 | 730 | 1030 | 0.709 (0.050) | 0.355 | -0.14 | 3.43 |
| shifted* | 2000 | 2.9122 | 2.9129 | 62 | 162 | 0.380 (0.027) | 0.380 | -0.15 | 3.11 |
| shifted* | 8000 | 2.9132 | 2.9129 | 140 | 409 | 0.343 (0.024) | 0.343 | 0.05 | 2.73 |
| shifted* | 32000 | 2.9122 | 2.9129 | 313 | 1030 | 0.304 (0.022) | 0.304 | -0.06 | 2.95 |

*shifted = the same ellipse translated by (0.3, 0.7), added after registration (not a clause); it has no lattice symmetry.
Clauses: C1 (ratio in [0.7, 1.3] at 8000 and 32000, disc and ellipse): FAIL for the disc (3.0, 3.5), borderline for the ellipse (0.68, 0.71).
C2 (exponent of relative sd in [-0.38, -0.28]): disc -0.283, ellipse -0.331 (shifted -0.373): PASS. C3 (skew in [-0.3,0.3], kurt in [2.5,3.5] at 32000): PASS both.
So: the r^(-1/3) relative-sd law and the Gaussian shape hold; the no-correlation CONSTANT is wrong: directions are correlated.

## 3. Correlation structure (computed; dircov.py: exact E_v for all primitive v in a half-plane with lambda <= 16, 200 radii, R = 8000)
Ellipse: Var(sum E) / sum p(1-p) = 0.406. Off-diagonal covariance = -114 = Farey pairs (|det(v,w)| = 1) -127 (mean corr -0.203, n = 9786), det = 2: corr -0.055, det 3-5: +0.002, det > 5: 0.0000; all angular bins beyond 0.01 rad: zero. Conditional: P(E_w = 1 | E_v = 1) = 0.435 vs P(E_w = 1 | E_v = 0) = 0.468 for Farey neighbours.
Disc: additionally (i) same dihedral orbit: identical indicators (+3 x diagonal in the half-plane, exactly); (ii) same-norm far pairs (q^2+p^2 equal): corr +0.23 (shared phase {r sqrt n}); (iii) a diffuse negative far field, corr -0.0012 over 4.8 M pairs, sum -407: arithmetic of the phases r sqrt(n) (the phase differences r(sqrt n' - sqrt n) are deterministic in r). Disc-specific; absent for the ellipse.

## 4. Local model derivation of the factor (derived + computed; parabola_model.py)
Near the tangent point of v, with u the Farey complement (det(v,u) = 1), a lattice point a v + b u is inside iff |a + b s + theta_0| <= W_b/2, W_b = 2 sqrt(2(b+phi)/lambda): the whole local configuration is the integer points under a parabola in (a, b) coordinates with parameters (lambda, s, phi, theta_0), uniform (s uniform by section 72). EVERY direction k v + j u is an upper-hull edge of this one point set or not: the joint law of all nearby E_w is determined. Check: P_{(1,0)} reproduces 1 - lambda/4 on [0.25, 2] to 0.005.
Results: Farey correlation corr(E_v, E_{v+u}) = +0.05 at lambda ~ 0.5, -0.17 at 1.9, -0.22 at 2.6, -0.21 at 4.6, -0.09 at 8, -> 0; both neighbours alike. Mechanism: when the first line of v carries two points P, P+v (E_v = 1) the next hull edge must start at P+v and reach a lattice point one line deeper and two steps along; when the first line carries one point P the next edge starts at P and needs only one step along: the chord widening per line (~ 4/lambda in point units) makes the second configuration likelier, so the neighbour is an edge more often when v is not.
Variance factor F = int lambda^(-1/3) [P(1-P) + Cov(E_v, N_other)] / int lambda^(-1/3) P(1-P), N_other = number of other small-direction upper-hull edges (both endpoints within 6 lines, |da| <= 8, dm <= 6; window 16 lines): F = 0.348 (3000 samples), 0.344, 0.336 (12000 samples, two seeds): F = 0.34 +- 0.01.
Law (derived after the measurement, no free parameter): Var_r f_0(rK) ~ |Gamma_K| F C_var Omega(K) r^(2/3) = |Gamma_K| 0.065 Omega r^(2/3),
|Gamma_K| = orbit size of a generic direction under the lattice symmetries of K (disc 8, centred ellipse 2, generic body 1).
Measured ratio/|Gamma|: ellipse 0.349, 0.341, 0.355 (matches F); shifted 0.380, 0.343, 0.304 (matches at 8000, 2 se low at 32000); disc 0.335, 0.375, 0.443 (rising: the disc's arithmetic far-field covariance is not in the local model).

## 5. Pointwise conjecture and route
Conjecture P: for every C^2 strictly convex K with kappa > 0, f_0(conv(rK cap Z^2)) = C_v Omega(K) r^(2/3) (1 + o(1)) as r -> infinity through the reals, with
  sd over r in [R, 2R] of r^(-2/3) f_0 ~ sqrt(|Gamma_K| F C_var / Omega) / 1 * r^(-1/3)   (relative sd = sqrt(|Gamma| F C_var/Omega)/C_v r^(-1/3)),
and the standardised fluctuation Gaussian (skew 0, kurtosis 3 measured at all radii).
Route: Chebyshev + the variance bound. Var = sum_{v,w} Cov(E_v, E_w) over r; the diagonal and the Farey/det-2 terms are local (the parabola model, bounded by O(r^(2/3))); what must be shown is that the far pairs contribute o(r^(4/3)): for the real-radius average over [R, R+H] this is the second moment of the Weyl sums, sum_{v,w} e(h r (g(v) - g(w))) averaged over r, i.e. a count of pairs of directions with |g(v) - g(w)| < 1/H: for a generic K the support values g(v) are "independent reals" and the pair count is ~ (#directions)^2 / (g-range x H) = r^(4/3) / (r^(1/3) H) = r/H: far below r^(4/3) for any H >= 1, so the far field vanishes for generic K (heuristic: this is the ellipse's observed zero far field). For the disc g(v) = |v| = sqrt(q^2+p^2) takes repeated and arithmetically related values: the pair count is larger (same-norm pairs ~ r^(2/3) log r, and the diffuse term) and the disc constant drifts (0.335 -> 0.443): the disc is the HARD case for the pointwise statement, the generic body the easy one. A proof would need: (a) the local covariances (finite computation in the parabola model, as above); (b) a bound on sum over non-local pairs of the r-average of e(h r (g(v) - g(w))), i.e. a small-gap count for the support values g(v) = r-independent: for a generic smooth K, |g(v) - g(w)| >= c/(|v||w|)^? ... needs a Diophantine property of the support function; for the disc, it is the pair correlation of sqrt(n) over sums of two squares (known results on the gaps of sqrt n mod 1: Elkies-McMullen type, but for the real-radius variance one needs the correlation of sqrt n, sqrt n' over n, n' sums of two squares at scale 1/H: Diophantine; open).
Pointwise for a fixed r without averaging: Var over the single parameter r is all we can use; the conjecture's quantitative form is the variance law above with |Gamma| F = 2.7-3.5 for the disc (drifting), 0.68-0.71 for the centred ellipse, 0.30-0.38 for a generic body, times C_var Omega r^(2/3).

## Files
cvar.py, cvar.json (C_var); var_hull.py, var_{disc,ellipse,shifted}_{2000,8000,32000}.json, runs.log; dircov.py, dircov_{disc,ellipse}_8000.json; parabola_model.py, parabola_model_{3000,12000}.json; PREDICTION.txt, REGISTERED.sha256.
