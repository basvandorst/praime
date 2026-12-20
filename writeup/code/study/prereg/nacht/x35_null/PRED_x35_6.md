# PRED_x35_6 (agent X35): the control with LOGARITHMIC weights (a piece cycle 1 could not test)
Cycle 1 used a constant weight, so the parts of the pipeline that exist only because Lambda carries log n were
outside the control: the three-point term with the weight log n on the doubled point (hl29.c: lgamma form), the
diagonal with log^2 weights, and the claim that the four-point term needs no weights at all.
Control: random sieve by the odd primes l <= z0 = 31 (uniform random residues, w0 = 6.55), then independent thinning
of the survivors with probability q(n) = min(1, w0/log(n+2)); a survivor carries f(n) = w0/q(n) = max(log(n+2), w0).
Then E f = 2 on odd n, every k-point expectation at distinct points is the z0-truncated singular series exactly, and
a doubled point carries the factor g(n) = max(log(n+2), w0): the density falls like 1/log n and the weights are
logarithmic, as for Lambda. Exact in expectation:
  E[sum_h E^2] = E[diag] + T3_g + T4,  T4 = four-point sum of the truncated series with unit weights (hl29z, exact
  mode), T3_g = sum_h 2 S3(h) sum_p g(p) (exact, python), diag = realised sum f^2 f^2 (as X34: absolute units).
Code: null35b.c (existing thinning mode), hl29zl.c = hl29z.c with the original lgamma three-point weight when LOGW
is set (constant path byte-identical). L_2 subtracted with its exact expectation (the constant-weight formula plus
8 sum_k (g_k - w0) A_k). Gates seen before this file: x = 1024, z0 = 7, 20000 realisations: eps = +0.060 +- 0.073
percent of D, sum L_2^2 against its expectation -0.02 +- 0.26 percent; exact T3 formula = direct triple sum.
Data (q6.sh): x = 2^18, z0 = 31, 1500 realisations (seeds 1..1500), one engine run. No number at this x seen.
Rule (verdict6.py, total): BIASED if |eps| > 2.58 sd and > 0.5 percent of D; UNBIASED if |eps| <= 0.35 percent and
<= 2.58 sd and sd <= 0.25; otherwise UNDECIDED. Deterministic side check: the engine's lgamma three-point term (the
form used for the primes) minus the exact T3 of the control: |.| <= 0.05 percent of D.
Prediction: UNBIASED, and the side check passes.
Limits: one x, exact regime only; the density profile is 1/log n but the small-prime structure is random, z0 = 31.
