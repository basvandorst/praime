# Conductor-parity split of the near field (k = 1 vs 3 mod 4): derivation, registration, fresh-cell test

Files: `PREDICTION.txt` (registered 19:49:45 UTC, before any test computation), `twist_core1.py/.log` (derivation),
`colsums.py` (test cell column sums, deleted npz), `analyze.py/.log`, `analysis.json`.

## 1. Derivation (derived, numerical to 1e-3)
Restricting the odd squarefree moduli to a class mod 4 gives, per pair N = pp' (p, p' = 1 mod 4),
pair_1 - pair_3 = twisted sum T(N; M) = sum_k chi_4(k) (k/N) Phi(k/M); psi = chi_4 (./N) is the odd primitive character
of conductor 4N. Poisson for the one-sided sum uses the odd test function sgn(m) Phi(m/L):
sum_{m>0} psi(m) Phi(m/L) = (2L/sqrt(4N)) sum_{n>0} psi(n) S(nL/4N), S(y) = int_0^inf Phi(u) sin(2 pi y u) du
(S computed exactly via Dawson's function: S = D''''(x)/(2 sqrt 2), x = 2 pi y / sqrt 2; checked against quadrature to 1e-10).
Dual-square frequencies: only odd squares b^2 survive (even n killed by the conductor 4N), psi(b^2) = 1.
Result (`twist_core1.log`): the core-1 (dual-square) part of T, including the m-side odd-square mean field and the
Mobius sum over a <= 61, is |K_core1^twist| < 0.002 kernel units at every lambda in 0.25 .. 8, and each Mobius term a
vanishes separately: the odd-square theta sum is self-dual under the sine transform. So
**the kernel law is parity-blind (plateau of V_1 - V_3 = 0) and the entire parity contrast is non-square (near-field) content**;
no leading near-field sign follows from the functional-equation side (consistent with 9kk/9oo: it sits in the free half).

## 2. Registered test, fresh cell [450000, 600000), p = 1 mod 4, N = 5704, xc = 519615, 16-group prime bootstrap
Prediction: training (loop 145) band differences scaled by rho = ((N-1)/xc)_test / ((N-1)/xc)_train = 0.970 (per-pair scaling).

| r band | V_1 | V_3 | diff measured | diff predicted | pull |
|---|---|---|---|---|---|
| [0.31,0.36) | +0.140 +- 0.033 | -0.175 +- 0.023 | +0.3145 +- 0.0450 | +0.3124 +- 0.0456 | +0.03 |
| [0.60,0.72) | -0.194 +- 0.021 | +0.042 +- 0.022 | -0.2359 +- 0.0287 | -0.2280 +- 0.0417 | -0.16 |
| [0.90,1.10) | +0.337 +- 0.020 | -0.103 +- 0.013 | +0.4397 +- 0.0244 (18 s.e.) | +0.4307 +- 0.0359 | +0.21 |
| [1.20,2.00) | -0.093 +- 0.008 | -0.044 +- 0.007 | -0.0486 +- 0.0078 | -0.0475 +- 0.0107 | -0.08 |
| [4.00,5.50) | +0.112 +- 0.006 | -0.054 +- 0.006 | +0.1659 +- 0.0076 (22 s.e.) | +0.1562 +- 0.0116 | +0.70 |
| [7, 9) (1-in-10 k) | -0.036 +- 0.015 | +0.022 +- 0.016 | -0.0574 +- 0.0213 | 0 (derived) | -2.7 |

(A) five band differences within 2 s.e.: 5/5 PASS (worst pull 0.70). (B) sign pattern + - + - +: PASS. (C) far band
[7,9): difference -0.057 +- 0.021, 2.7 s.e. from the derived 0: FAIL at the 2 s.e. clause (not at the 4 s.e. refutation);
V_1 and V_3 individually are -0.036 +- 0.015 and +0.022 +- 0.016 (V_3 not negative: the kernel law is not yet reached at
r = 7-9 for these cells, as 9qq/9vv found for the odd moduli; the subsample has only ~ 1/10 of the k's). (D) no derived
sign; training signs reproduced. Refutation: not triggered. Score: 7 of 8 clauses pass.

Window pair terms (kernel units, Den over all odd sqfree k): lambda 0.5: pair_1 +1.29 +- 0.33, pair_3 -1.73 +- 0.27,
twist +3.02 +- 0.49; lambda 1: -1.77, +0.11, twist -1.88 +- 0.21; lambda 2: +1.19, -0.13, twist +1.32 +- 0.21;
lambda 4: -0.15, +0.65, twist -0.80 +- 0.47. The twist oscillates in sign with lambda (+, -, +, -) and is as large as the
pooled pair term itself.

## 3. Interpretation (computed; structure)
With 9vv (odd vs even moduli: S^(1), S^(5) = (S +- E)/2, E the column at 2k) and this split (k = 1 vs 3 mod 4), the
pooled odd-squarefree pair term resolves exactly into the real-character families by 2-adic conductor type:
conductor k (k = 1 mod 4, even character), conductor 4k (k = 3 mod 4, odd character), and the even moduli 2k of 9vv
(conductor 8k). Exact decomposition: pair_pooled = pair_1 + pair_3 (per k-count), class contrast mod 8 = X_oe (9vv),
parity contrast = twisted term T. The dual-square (kernel-law) parts are: -1 pooled, split -2/0 by chi_N(2) (9qq),
and 0 for T (here): the kernel law does not distinguish conductor k from 4k. The near-field features: the peak at k ~ p
and the excess at 4-5.5 p belong to the even characters (conductor k), reversed for conductor 4k; the dip at 1.2-2 p is
shared; the band 0.6-0.72 splits with the opposite sign. All of it is non-square content: the free half of 9oo, now
labelled by the 2-adic type of the conductor.
