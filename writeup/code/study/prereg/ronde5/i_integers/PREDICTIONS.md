# Experiment I: predictions

Registered 2026-12-16 at 19:43 UTC, before any prime or prime pair was counted. Nothing below has
seen prime data: the only arithmetic input is the singular series (local factors, factorisations of the
shifts k, k +- h). This file is never edited; corrections are appended below as dated paragraphs.

## 1. Definitions (binding)

* A(h) = #{p <= x prime : p + h prime}, h even (p + h may exceed x; the PREREG definition).
* M(h) = S(h) * integral_2^x dt / (log t log(t + h)), S(h) = 2 C2 prod_{p | h, p > 2} (p-1)/(p-2),
  C2 = 0.6601618158468695739. The integral is computed by 8-point Gauss-Legendre panels of width 0.25 in
  u = log t, long double accumulation (checked against width 0.02 at run time).
* E(h) = A(h) - M(h), lambda_Z = sum_h E(h)^2 / sum_h M(h), I3 reports n (1 - lambda_Z) with n = ln x.

Shift families:

* **S (primary for I2): short.** All even h <= H = 10^4 (5000 shifts), at x = 1e7, 1e8, 1e9 and 1e10
  (1e10 only if the count fits the machine limits). H = x^theta with theta from 4/7 down to 2/5: the
  Montgomery-Soundararajan regime H << x.
* **F: full, the honest analogue of the F2 family.** All even h <= x, same A and M, at x = 1e5, 1e6, 1e7.
  The F2 result used every shift of degree < n, i.e. H comparable to x; over Z the bitset cost is
  x^2/128 word operations, which caps F at x = 1e7 within the limits.
* **B (secondary): box version of F.** A_B(h) = #{p : p + h <= x, both prime},
  M_B(h) = S(h) integral_2^{x-h} dt/(log t log(t+h)), even h <= x/2. B is F with both members of the pair
  inside [1, x], as over F2 (where f and f + h both have degree n); its sum over all h <= x satisfies the
  exact sum rule sum_h A_B(h) = C(pi(x) - 1, 2), the integer counterpart of sum_h A = I(I - 1). The cut
  h <= x/2 was fixed before counting because the predictor below is unreliable when x - h is tiny.

Why both regimes: the honest analogue is F/B (every pair inside the box, as over F2). S is what is
computable at large x. The derivation in section 2 says the leading limit is the same in both, because in
E(h)^2 the second prime p' = p + k ranges over all of [1, x] whatever H is: H only selects which h are
averaged, not the range of k.

## 2. What the four-point conjecture predicts (derived here; heuristic, not a theorem)

Notation: rho(t) = 1/log t, S4(h,k) = singular series of {0, h, k, k+h}, R_h(k) = S4(h,k)/S(h)^2,
S3(h) = singular series of {0, h, 2h} (zero unless 3 | h).

Expanding the square, with p' = p + k:

    E(h)^2 = A(h)                                  (p' = p: the only diagonal over Z)
           + sum_{k != 0, +-h} [4-point count]    (four distinct primes p, p+h, p+k, p+k+h)
           + [k = +-h: three-point counts]        (p, p+h, p+2h)
           - 2 A(h) M(h) + M(h)^2.

With two-point HL for A and M and four-point HL for the rest, using the same smooth densities rho
throughout (so that the M^2 term and the four-point term carry the same weight W_h(k), with
sum_k W_h(k) = I(h)^2 exactly, where I(h) = integral_2^x rho(t) rho(t+h) dt):

    lambda_Z = 1 + sum_h offdiag(h) / sum_h M(h),
    offdiag(h) = S(h)^2 [ 2 sum_{k>0, k != h} (R_h(k) - 1) W_h(k) - W_h(0) - 2 W_h(h) ] + 2 S3(h) W3(h),
    W_h(k) = integral_2^{x-k} rho(t) rho(t+h) rho(t+k) rho(t+k+h) dt,
    W3(h)  = integral_2^{x-h} rho(t) rho(t+h) rho(t+2h) dt.

The main terms cancel because the k-average of R_h is exactly 1 prime by prime (checked: for p | h the
local mean is 1/(1-u)^2 = S^2 local; for p not dividing h, (1-2u)^2/(1-u)^4 = S^2 local, u = 1/p).
What is left is a truncation effect, exactly as over F2 (ronde4 sections 9-12): the partial sums
G_h(K) = sum_{0<k<=K} (R_h(k) - 1) drift to minus infinity because the k-sum excludes the collapse point
k = 0, where the four points fall onto the two points {0, h}.

Leading order (derived here): writing R_h(k) - 1 as a sum over squarefree q of mean-zero periodic pieces,
the mass missing at k = 0 is sum_{q <= K} prod_{p | q} r_p, with r_p = 2u/(1-2u) (p not dividing h),
u/(1-u) (p | h), r_2 = 1. Its Dirichlet series has a double pole, so it grows like (C_h/2) log^2 K with
C_h = prod_p (1 + r_p)(1 - 1/p)^2, and

    S(h) C_h = 1  exactly, for every even h       (telescopes prime by prime).

This is the integer analogue of S0^2 Y(1) = 1 and C3 Chat = 1/16 in ronde4 section 12. Hence the
two-sided G grows like -log^2 K / (2 S(h)), and integrating against W ~ (x - k)/L^4,
offdiag(h)/M(h) -> -1/2 for every h. The collapse points k = +-h (three points {0, h, 2h}) carry a
single-log deficit whose coefficient is S3(h)/S(h)^2 (same telescoping: S^2 C'_h = S3), and it cancels the
explicit three-point term 2 S3 W3 at order 1/L. So

    lambda_Z -> 1 - 1/2 = 1/2,   not 1.

Why F2 gave 1 and Z gives 1/2: in characteristic 2, h = -h, so the pair (f, f+h) and the pair
(f+h, f+2h) = (f+h, f) coincide and there are TWO diagonals (ronde4: the degenerate count 2 I(I-1), the
"8" in kappa = 8 + 4P, i.e. 2 in lambda units) and TWO two-point collapses k = 0 and k = h, each costing
-1/2 (ronde4's P = A - 4Ma = 1/2 - 3/2 = -1: three degenerate families of 1/2 in Q4, one of which cancels
against the second moment). 2 - 1 = 1 over F2; 1 - 1/2 = 1/2 over Z. The same count gives 1/2 over F_q
for odd q (one diagonal, one two-point collapse), which is a cross-prediction for experiment G, not part
of this registration.

Numerical check of the leading coefficient, done before any prime pair was counted (no prime data: only
the singular series): the free fit of G_2(K) for K in [1e3, 1e7] gives c2 = -0.1897 against the predicted
-1/(4 S(2)) = -0.1893 (one-sided). For h = 6, 30, 14, 210 the free fits are noisier (-0.078 vs -0.095,
-0.065 vs -0.071, -0.096 vs -0.158, -0.048 vs -0.059); the single-log term is large (about -1.6 per side)
and G oscillates by several units, so K <= 1e7 does not isolate c2 for those h. Engine validated against a
direct product over primes (check_r.py, check_w.py): R_h(k) agrees to 1e-8, the cell machinery to 2e-7 at
Dc = x/1e4 and 2e-4 at Dc = x/1e3.

Consequence: the approach to 1/2 is slow and from below. The single-log terms make lambda_Z = 1/2 - c/L
with c of order 5 to 8, so at accessible x the prediction is well below 1/2.

## 3. The numerical four-point prediction lambda_HL(x)

Engine hl4.c evaluates the formula of section 2 exactly in k for each sampled h (every k up to x, R_h(k)
from a sieve over the prime factors of k, k + h, |k - h|, the infinite product KALL = prod_{p>=5}
(1-4/p)/(1-2/p)^2 = 0.396880363835437 to 1e-12 from consts.c). W is tabulated per (h, x) by quadrature;
the k-sum is accumulated in cells of width x/1000 (cell error measured at 2e-4 in lambda units). Diag and
cross terms are taken at their HL values (sum A = sum M, sum A M = sum M^2). lambda_HL is the ratio
estimator 1 + sum offdiag / sum M over the sampled h.

| family | x | shifts used | lambda_HL | sampling SE | 1 - 9.92/L (F2 law transferred) |
|---|---|---|---|---|---|
| S | 1e7 | all 5000 | 0.127 | 0.001 | 0.385 |
| S | 1e8 | 500 random | 0.187 | 0.002 | 0.462 |
| S | 1e9 | 200 random | 0.231 | 0.003 | 0.521 |
| S | 1e10 | 200, extrapolated per h in 1/L from 1e7/1e8/1e9 | 0.266 | 0.005 (extrapolation, guessed) | 0.569 |
| F | 1e5 | 2000 random | 0.046 | 0.003 | 0.139 |
| F | 1e6 | 2000 random | 0.146 | 0.002 | 0.282 |
| F | 1e7 | 400 random | 0.211 | 0.003 | 0.385 |
| B | 1e5 | 980 (h <= x/2) | -0.007 | 0.004 | 0.139 |
| B | 1e6 | 1052 | 0.118 | 0.003 | 0.282 |
| B | 1e7 | 203 | 0.190 | 0.005 | 0.385 |

(The 200-shift sample of S reads 0.123 at 1e7 against 0.127 for all 5000 shifts, so the 1e9 and 1e10
entries may be about 0.004 low. The 1e10 entry is the same with the asymptote left free (0.2655) or fixed
at -1/2 (0.2661).) The negative B value at 1e5 means the four-point prediction is outside its range there;
1e5 is not used in P1.

Shape: L (1/2 - lambda_HL) = 6.0, 5.8, 5.6, (5.4) for S at 1e7..1e10 and 5.2, 4.9, 4.7 for F at 1e5..1e7,
i.e. lambda_HL = 1/2 - c/L with c drifting down slowly from about 6. Predicted n(1 - lambda) = L(1 - lambda_HL):
S: 14.1, 15.0, 15.9, 16.9 at 1e7..1e10; F: 11.0, 11.8, 12.7 at 1e5..1e7. It does not settle near 9.92; it
grows like L/2 + 6.

Predicted sign: lambda_Z < 1 at every x (strongly sub-Poisson), increasing with x, limit 1/2.

## 4. Pass rules

**I2 (as registered in PREREG.md, binding):** PASS if lambda_Z increases with x over at least three x
spanning a factor 100 and lies in [0.4, 1.1] at the largest x. Applied to family S (x = 1e7..1e9, plus
1e10 if counted) as the primary verdict, and reported separately for F and B (1e5..1e7).
*Predicted outcome: FAIL.* The increase is predicted, but lambda_HL at the largest x is 0.23 (S, 1e9),
0.27 (S, 1e10) and 0.21 (F, 1e7), all below 0.4. I2 can only pass if the four-point prediction is wrong by
more than 0.13 at these x.

**P1 (four-point HL at finite x, my own rule):** |lambda_Z - lambda_HL| <= 0.05 at every measured x of S
and at x = 1e6, 1e7 of F and B. The tolerance is a guess: over F2 the four-point conjecture itself was off
by about 50/n^2 in lambda units (ronde4 section 10b), which would be 0.1 at n = 22, so P1 can fail without
the derivation being wrong in the limit.

**P2 (which law, my own rule):** at the largest x of S, lambda_Z is closer to lambda_HL than to the
transferred function-field law 1 - 9.92/L.

**I3:** n (1 - lambda_Z) with n = ln x is reported and compared with 9.92 as a curiosity. Predicted: no
agreement; about 14 to 17 and growing.

Noise: lambda_Z at a given x is one realisation, and the E(h) are correlated across h (a common mode
driven by pi(x) - li(x) alone shifts every A(h) by about 2 (pi(x) - li(x)) S(h)/L). The analysis reports
lambda_Z, a block standard error over contiguous h, and lambda_Z with the coherent component
(projection of E on M) removed. Verdicts use lambda_Z itself.
