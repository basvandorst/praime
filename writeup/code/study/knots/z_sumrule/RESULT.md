# Z analogue of the F_q[t] self-dual sum rule (Theorem 2'): registered test

Registered (PREDICTION.txt, 15:17 UTC, before computing): T(0+) = 1 and T decreasing; zero crossing lambda_0 in [0.5, 2] for x = 2000, 5000, 20000, roughly x-independent; for lambda > lambda_0 a continued, roughly linear fall. Refuting: no crossing below 4, or lambda_0 drifting by more than a factor 2 between x = 2000 and 20000.

T(lambda) = mean over ordered pairs of distinct primes p, p' = 1 mod 4 in [x, 2x] of sum_{k odd squarefree <= lambda sqrt(pp')} (k/pp'). Code sumrule.py; logs sumrule_x*.log; arrays sumrule_x*.npz. Standard errors: over pairs (too small: pairs sharing a prime are correlated) and from a bootstrap over primes (200 resamples; the honest one).

| x | primes | pairs | lambda_0 (interp.) | lambda_0 bootstrap | T(0.05) | T(0.35) | T(1) | T(2.1) | T(3.1) | T(3.9) |
|---|---|---|---|---|---|---|---|---|---|---|
| 2000 | 122 | 14762 | 0.875 | 0.77 +- 0.61 | 0.85 | 0.20 +- 0.33 | 0.41 +- 0.48 | -0.89 +- 0.63 | (not computed: grid ends at 4.0; T(3.1) = -0.29) | -0.76 |
| 5000 | 280 | 78120 | 1.549 | 1.29 +- 0.53 | 0.80 | 0.36 +- 0.24 | 0.59 +- 0.33 | -0.35 +- 0.41 | +0.41 +- 0.55 | -0.14 +- 0.64 |
| 20000 | 960 | 920640 | 1.512 | 1.38 +- 0.36 | 0.79 | 0.20 +- 0.14 | 0.60 +- 0.19 | -0.66 +- 0.24 | +0.22 +- 0.31 | -0.11 +- 0.36 |

(T(0.05) is below 1 because lambda sqrt(pp') >= 100 already includes k up to ~100, not only k = 1.)

Shape at x = 20000 (bootstrap s.e. 0.07-0.36): T = 0.79 (0.05), 0.65 (0.10), 0.25 (0.30), 0.32 (0.50), 0.45 (0.70), 0.28 (0.90), 0.71 (1.10), 0.04 (1.50), -0.66 (2.10), +0.22 (3.10), -0.11 (3.90).

## Verdict
1. "T(0+) = 1, decreasing": the fall happens early (0.8 at 0.05 to about 0.25 at 0.3) and T then wanders between 0.2 and 0.7 up to lambda ~ 1.1 (all within 1-2 s.e. of a constant ~0.4): decreasing only at first. PARTIAL.
2. Zero crossing in [0.5, 2] at every x: YES (0.88, 1.55, 1.51; bootstrap 0.77 +- 0.61, 1.29 +- 0.53, 1.38 +- 0.36). Drift 2000 -> 20000 is a factor 1.7, inside the factor-2 refutation bound but with errors of 40-80 %: the crossing is real (200/200 resamples cross) but its position is poorly determined. PASS, weakly.
3. Continued linear fall beyond lambda_0: NO. T goes to -0.66 +- 0.24 at 2.1 and returns to +0.22 +- 0.31 at 3.1 and -0.11 +- 0.36 at 3.9: oscillation around zero, consistent with T = 0 +- 0.3 for lambda >= 1.5. FAIL. (The prediction confused the shell pair term, which sits at the plateau -1 per shell in F_q[t], with the cumulative sum; the cumulative sum of a character of modulus N up to lambda sqrt(N) is Polya-Vinogradov bounded and need not fall linearly.)

Reading: the Z cumulative pair symbol sum does what the sum rule says qualitatively: the k = 1 term (+1) is cancelled by the moduli up to about 1.4 sqrt(pp'), i.e. up to about the prime size, and beyond that the cumulative sum fluctuates around zero. The F_q[t] exactness (zero exactly at |g| = |f|) becomes in Z a crossing at lambda_0 ~ 1.4 +- 0.4 with the window-free sharp cutoff; T(1) is still +0.6 +- 0.2 at both larger x, so the Z cancellation completes a little above sqrt(pp'), not at it.
