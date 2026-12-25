# referee_100: blind reimplementation of the 10m rule on the untouched cell [2.4e6, 2.6e6)

Written 25 Dec 2026, 01:51–02:20 UTC. Read: KNOTS 10m (Rule + Protocol paragraph) and the
headings of 10a–10l only. No code of z_profile or any other fork folder was opened.

## 1. The rule as I understood it

- Reference set R: integers n in [2400000, 2600000) with n = 1 mod 4, spf(n) > 31
  (no prime factor <= 31), n not a perfect square. J = |R| = 15277. The primes of the
  cell lie inside R (they are not marked).
- Column sum S_ref(k) = sum over n in R of the Jacobi symbol (n/k), k odd.
- Thinning factor delta = P/J with P = #{p in cell, p = 1 mod 4} = 6823, delta = 0.4466.
  P is the only number taken from the primes.
- Statistic: V_pred(bin, class) = delta * mean_k[(S_ref(k)^2 - J)/J];
  V_meas(bin, class) = mean_k[(S_p(k)^2 - P)/P], S_p the same column sum over the primes.
- Binning: 31 bins of 1/6 octave in r = k/x_c over [0.25, 9), x_c = 2.5e6; class = k mod 4.
  Moduli: odd squarefree k, up to 2500 per bin and class, seed 20261225, the same k on
  both sides.

Ambiguities I had to resolve (10m's sentence does not fix them):
1. Which k: I took odd squarefree k (10m says only "moduli"); even or non-squarefree k
   would change the statistic (for k = s^2, S = J and the bin mean explodes; see 2 below).
2. (n/k) versus (k/n): I used the Jacobi symbol (n/k), k the modulus. For class 1 and
   n = 1 mod 4 the two agree; for class 3 they differ by the sign (-1)^((n-1)/2 (k-1)/2) = +1
   since n = 1 mod 4. So the choice does not matter here (reciprocity); it would for a
   reference with n = 3 mod 4.
3. x_c: midpoint of the cell. 10m's cell [1050000, 1200000) is not symmetric in r either way;
   a different convention shifts all bins by up to 4 %. At the peak this matters: the
   moduli with k inside the cell have V_pred = +0.461 (class 1) while the bin [1, 1.12) has
   +0.104, because two thirds of its moduli lie outside the cell. The bin edges have to be
   given for the peak values to be comparable.
4. "The same cell": the reference set lives in the same interval as the primes. Taken literally.
5. The normalisation (S^2 - J)/J and (S^2 - P)/P: taken literally; the factor delta
   multiplies the reference statistic (not S_ref itself).
6. Error model: 10m says "fixed from the training residual scale"; I used the registered rule
   of this brief, max(2 x k-sampling s.e. over 8 groups, 0.025 + 10 % |V|). It turned out too
   tight (see 3).
7. "spf(n) > 31" for n in R: I excluded exactly the multiples of 3, 5, ..., 31; 2 is
   excluded by n = 1 mod 4. Perfect squares removed after the sieve.

## 2. Implementation and one bug

predict.py: numpy sieve, moduli, S_ref via gmpy2.jacobi (5e6 symbols/s), 155000 moduli x
15277 elements = 2.4e9 symbols, 784 s. measure.py: 155000 x 6823 symbols, 16 random prime
groups, 310 s. Bug found before any prime symbol: my squarefree filter used primes up to
sqrt(2.6e6) = 1612 only, so k = s^2 with s prime > 1612 (8 moduli) and 4 other non-squarefree
k passed; the squares have S_ref = J - 8 and produced V_pred = +8 in two bins. They were
removed (sympy.factorint on all 155000 k), the prediction recomputed and re-registered
(PREDICTION.txt + .sha, 02:03 UTC; the buggy v1 kept as PREDICTION_v1_bug.txt). 154988 moduli.

## 3. Result (compare.txt, compare2.txt, compare.json)

Registered clauses:
- (A) >= 90 % of 62 bins within the registered error: FAILED as registered: 45/62 (73 %):
  class 1 24/31, class 3 21/31. Mean |pull| 0.60 and 0.74, chi2/dof against the registered
  error 0.65 and 0.88.
- (B) peak bin 12 class 1 within (+0.124 vs +0.104 pred); class-3 r~3 bump bin 21 within
  (+0.147 vs +0.195, pull -0.5); dip bins 14-17: 7/8 within, the miss class 1 bin 14
  (-0.104 vs -0.061, err 0.031); every sign where |V_pred| > err is right. PASS 7/8 + signs.
- (C) V_1 - V_3 at bin 12: pred +0.148, meas +0.127 (> 0); at bin 21: pred -0.240, meas -0.194
  (< 0). PASS.
- Moduli inside the cell only: class 1 pred +0.461, meas +0.420 +- 0.055; class 3 pred
  -0.054, meas -0.049 +- 0.032.

Why (A) failed: my registered error (~0.03) was below the measurement's own noise. The
delete-one-group jackknife over 16 prime groups gives s.e. 0.016-0.051 per bin (median
0.038; a bootstrap is biased for this U-statistic and was discarded). With the jackknife
error: chi2/dof 0.58 (class 1) and 0.89 (class 3); 61/62 bins within 2 s.e.; mean residual
-0.0015 +- 0.0070 and +0.0012 +- 0.0066; residual sign runs 18 and 15 of 31 (random: ~16).
Mean |E| 0.022 / 0.025, max |E| 0.060 / 0.065. One possible structure: class 3 bins 25-27
(r in [4.5, 6.35]) all measure ~0.035 above a prediction of -0.02 to -0.04 (each ~1 s.e.);
10m also reported two far-field misses of 0.04. Not significant here; worth one check with
more moduli.

Verdict on the cell: the rule reproduces both classes over five octaves within the
statistical noise of a 200000-wide cell; no systematic deviation is resolved. The registered
error budget was mine and was too tight; the rule did not fail, my clause did.

## 4. THEOREM.md

Draft proposition with explicit error terms and the labelling proved / literature /
conjectural (Hardy-Littlewood) / empirical (z = 31, symbol-blind thinning, size of E).

## 5. Judgement

- Reproducible blind? Yes: the Rule sentence plus the Protocol fixes the statistic completely
  except for items 1, 3 and 6 above. I reproduced the profile without reading any code.
- Which ambiguity would have broken it: item 1 (squarefree k). One perfect-square modulus per
  bin is enough to destroy the bin (V_pred = +8). The headings say "squarefree conductors", so
  the intent is clear, but 10m's own sentence does not say it. Item 3 (x_c and the bin edges)
  changes the peak value by a factor 4 (0.10 versus 0.46) without changing the agreement, so
  peak numbers quoted across sections must carry their bin definition.
- Does the untouched cell confirm it? Yes at the level the cell allows: |E| <= 0.065 in every
  bin, mean |E| 0.024, chi2/dof < 1 with honest errors, 61/62 within 2 s.e. It does not confirm
  the percent-level claims (the 1 % class-1 offset of 10l is far below this cell's noise of
  ~0.04 per bin), and clause (A) as registered failed. The right statement for the record:
  "confirmed within 2 s.e. in 61/62 bins; registered clause (A) failed because the registered
  error was below the measurement noise."
