# What the self-dual Legendre sum knows about the factorisation of N (registered test)

Files: `PREDICTION.txt` (registered 16:41:41 UTC, before any run on the test range), `lib7z.py`, `pilot_odd.py` / `.log` (odd weight, small N outside the range), `main_range.py` (all 8116 odd squarefree N in [300000, 320000], 159 s), `d_curve.py` (N = h p'), `analyze.py` / `analyze.log`.

## Setup

T_w(N) = sum over squarefree k of (k/N) w(k/sqrt N), w(x) = sum_m v(m^2 x).
v = v_even(x) = 2 e^{-pi x^2}(2 pi x^2 - 1/2) for N = 1 mod 4; v = v_odd(x) = 2x e^{-pi x^2}(2 pi x^2 - 3/2) for N = 3 mod 4 (odd character, Gamma_R(s+1); derived here; Theorem 7Z then holds verbatim: pilot on 9 small N, identity to 1e-15).
Theorem 7Z: T_w(N) = sum_{h | N^inf, h > 1} V_N(sqrt N / h^2), V_N(y) = sum_all k (k/N) v(k/y), V_N(sqrt N) = 0.
Derived before the test: |v(x)| < 1e-6 for x > 2.46, so h > 1.568 N^{1/4} contributes < 1e-6; for y = sqrt N/h^2 >> 1, V_N(y) is a smooth partial character sum of ~y terms, random-model RMS sqrt(c y), c = int v^2 = 0.70711 (even), 0.16881 (odd); it depends on N beyond h.

## Verdicts (Q = N^{1/4} ~ 23.5)

| clause | registered | measured | verdict |
|---|---|---|---|
| A | h1 > 1.58 Q: all abs(T) < 1e-6; 1.50 Q < h1 <= 1.58 Q: < 1e-5 | n = 2959, max 5.8e-7; n = 76, max 1.7e-6 | pass |
| B1 | h1 <= 13: abs(T) > 0.01 in > 95 % | n = 4346, 99.5 % | pass |
| B2 | T does not determine h1: std > abs(mean) for h1 = 3..13; Bayes accuracy < 50 % | std/abs(mean) 3 to 180; Bayes 0.469 (chance 0.467) | pass |
| B3 | RMS(T given h1) within factor 1.5 of sqrt(c sqrt N / h1^2) | N = 1 mod 4: ratios 0.69, 0.73, 0.72, 0.99, 0.95 (pass); N = 3 mod 4: 0.56, 0.62, 0.58, 0.70, 0.88 (3 of 5 fail) | partial |
| B4 | transition y in [0.8, 1.25] (h1 = 23): abs(T - v(1/y)) < 0.03 in > 90 % | n = 142, 100 %, median diff 0.0007 | pass |
| C1 | primes vs composites with all factors > 1.58 Q: AUC 0.5 +- 0.05 | primes max abs(T) 1.7e-14; composites max 5.8e-7; AUC 0.552 | pass (edge) |
| C2 | AUC small factor vs none > 0.999 | 1.0000 | pass |
| D1 | N = h p', y <= 1.25: abs(T - v(1/y)) < 0.03 in > 90 % | 100 % at every (h, y) with y <= 1.25, h = 7, 11, 13 | pass |
| D2 | y >= 3: std within factor 1.5 of sqrt(c y), std > abs(mean) | std > abs(mean) everywhere; std/pred 0.80, 0.55, 0.52, 0.53 (h = 7), 0.88, 0.88, 0.51, 0.93 (h = 11), 0.84, 0.99, 1.07, 0.69 (h = 13): 4 of 12 below 0.67 | partial |

Table of T by least prime factor (all N, both classes):

| h1 | n | mean | std | min | max |
|---|---|---|---|---|---|
| 3 | 2029 | +0.33 | 3.44 | -14.6 | +15.6 |
| 5 | 1019 | +0.40 | 2.17 | -5.4 | +9.8 |
| 7 | 637 | +0.37 | 1.51 | -2.6 | +7.1 |
| 11 | 369 | +0.37 | 1.29 | -3.3 | +5.7 |
| 13 | 292 | +0.13 | 1.12 | -1.6 | +3.5 |
| 17 | 209 | even: +1.08 +- 0.49; odd: +0.12 +- 0.40 | | | |
| 19 | 176 | even: +1.16 +- 0.15; odd: +0.42 +- 0.14 | | | |
| 23 | 142 | even: +0.608 +- 0.021; odd: +0.466 +- 0.009 | | | |
| > 1.58 Q | 2959 | 0 (< 6e-7) | | | |

## Reading

1. Exact and confirmed on 8116 fresh N: the self-dual squarefree sum is zero (below 1e-6) exactly when N has no prime factor below ~1.57 N^{1/4}, and nonzero otherwise (99.5 % above 0.01 for h1 <= 13). As a detector of "has a factor below N^{1/4}" it is perfect (AUC 1.0000).
2. What it does not know: the value does not determine the factor once y = sqrt N / h1^2 > ~1.3 (Bayes accuracy at chance; spread 3 to 180 times the mean). Only in the transition window h1 ~ N^{1/4} (y in [0.8, 1.25]) is T a universal function v(1/y) of the ratio alone (142 of 142 within 0.03, median error 0.0007; the F_q[t] "T = 1 at D - 2e = 0" has this as its Z twin). For small h1 the value is a Gaussian-like character sum of length ~y whose size follows sqrt(c y) for N = 1 mod 4 but is 30-45 % smaller than the random model for N = 3 mod 4 (B3, D2 partial fails): the odd-character partial sums are less random than iid signs at this length. Unregistered observation: the N = 1 mod 4 class has a positive mean (+0.65 at h1 = 3; the square k = j^2 terms of V_N), the N = 3 mod 4 class has mean ~0.
3. Primality: primes and composites with all factors above 1.57 N^{1/4} are indistinguishable at 1e-6 (AUC 0.55). In exact arithmetic the composites are not zero: the largest-factor contribution is V_N(sqrt N/h^2) ~ v(h^2/sqrt N) ~ exp(-pi h^4/N), so a factor h ~ sqrt N leaves a trace of size exp(-pi N): the Legendre matrix at the self-dual scale encodes the whole factorisation, but every factor above N^{1/4} is damped doubly exponentially. The information about "prime versus large semiprime" sits in the exponentially small tail, not in the O(1) part.
4. Honest frame: an exact identity, not an algorithm. T_w costs ~6 sqrt N Jacobi symbols, more than trial division to N^{1/4}; and the detectable range (factors below N^{1/4}) is exactly the trial-division range. What is new to us is structural: the self-dual scale sqrt N of the Legendre column of N is where the sieve information (small factors) lives, as O(1) numbers with a universal transition curve v(1/y), while the zeros-side information (large factors, primality) is exponentially suppressed there. Prior-art status of the identity: see the 9gg gate (not found; ingredients classical).

Labels: Theorem 7Z and its odd-weight version: proved (pilot checked). Clauses A, B1, B2, B4, C1, C2, D1: registered passes. B3, D2: registered partial fails (odd class smaller than the random model). Item 3's exp(-pi h^4/N) statement: derived from the formula, consistent with the measured 5.8e-7 maximum but not separately registered.
