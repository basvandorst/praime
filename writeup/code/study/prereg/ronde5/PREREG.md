# Round 5 pre-registrations (2026-12-16)

Context: ronde4/RESULTS.md sections 6 to 13. Protocol as before: every experiment writes its numerical
predictions and pass/fail rules into its own PREDICTIONS.md, timestamped, BEFORE the measurement that tests
them is run. Predictions are never edited afterwards; corrections go in a new dated paragraph below the old
one. Verdicts are reported as they fall.

## G. c(q): the variance law over F_q for general q (directory g_cq)

Claim under test: the derivation of ronde4 sections 9 to 13 is not specific to q = 2.
G1. Derive, for general q (at least q = 3), the analogues of: the singular series and admissibility, the
    four-point local factors, the factorization Psi = kappa0 X, the master identity from zeta of F_q[t],
    kappa_infinity(q) and the 1/n coefficient c(q) in closed form. Write them to PREDICTIONS.md first.
G2. PASS if the q = 2 specialisation reproduces kappa_infinity = 4 and c = 20 + 16 Sigma exactly.
G3. Measure kappa_F3(n) exactly over the full admissible shift family (ternary transform or exhaustive), for
    as many n as memory allows. PASS if the measured values are consistent with the predicted two-term
    asymptote to within the size of the predicted-but-underived 1/n^2 term, i.e. |n (kappa_meas - kappa_inf)
    + c(3)| <= 150/n, at the largest three n measured.
G4. Report c(q) as q -> infinity and compare with the random matrix (Keating-Rudnick) limit. No pass rule;
    reported as found.

## H. Keating-Rudnick variance at q = 2 (directory h_kr)

Claim under test: kappa_sr of ronde4 section 13 is the weighted second moment of irreducibles in arithmetic
progressions, and that moment is governed by the diagonal term.
H1. Re-measure kappa_sr(n) with S0 to 16 digits (ronde4 engines carry 11, which costs 0.34 at n = 27).
H2. Measure V(d) = sum_r N_r(d)^2 - I^2/Phi(d) per squarefree modulus d (primes of degree >= 2) for n up to
    the memory limit. Write the diagonal (L-function) prediction for V(d) to PREDICTIONS.md first.
H3. PASS (identity) if S0 sum_d w_d [sum_r N_r^2 - I] reproduces the engine's sum_h S A to 10 digits.
H4. PASS (diagonal) if the measured V(d), aggregated with the weights w_d, matches the diagonal prediction
    to within 10 percent at the largest n.

## I. The Poisson law over the integers (directory i_integers)

Claim under test: Var(E)/M -> 1 from below, with a 1/log x deficit, holds for real twin-type prime pairs.
I1. Write to PREDICTIONS.md, before counting: the main term used for A(h) (with its exact smooth integral,
    not x/log^2 x), the shift family (even h <= H), and the predicted sign and rough size of
    lambda_Z = sum_h E^2 / sum_h M at each x.
I2. PASS if lambda_Z increases with x over at least three x values spanning a factor 100 and lies in
    [0.4, 1.1] at the largest x.
I3. Report n(1 - lambda_Z) with n = log x and compare with c(2)/4 = 9.92 as a curiosity, not a test.

## J. Are the signs of E(h) free? (directory j_signs)

Claim under test: once S(h) is fixed, the errors E(h) of distinct shifts are uncorrelated beyond what the
four-point singular series predicts.
J1. Derive the four-point (Hardy-Littlewood) prediction for Cov(E(h), E(h')) for the pairs h' = h + k
    (fixed k) and h' = h P (fixed small prime P), and write it to PREDICTIONS.md first.
J2. Measure the normalised correlations over the full shift family at q = 2, n up to the memory limit.
J3. PASS if every measured correlation is within 3 standard errors of its prediction. A FAIL locates a layer
    of structure below the four-point series.
