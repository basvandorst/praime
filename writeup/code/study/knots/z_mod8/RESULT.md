# Mod-8 class dependence of the self-dual pair term (fork hand-off, 24 Dec 2026, scratch only)

Files: `colsums8.py` (column sums per class mod 8), `split.py` (prime side vs Poisson dual side split into C + chi_N(2) D), `ksq.py`
(analytic core-1 / kernel-law part per class), `boot.py` (prime bootstrap of pair11, pair55, pair15), `PREDICTION.txt` (registered
17:35:16 UTC before any test-cell computation), logs `split_train.log`, `split_test.log`, `ksq_train.log`, `boot_train.log`, `boot_test.log`.
Training cell [30000, 60000) (N1 = 695, N5 = 712), test cell [60000, 90000) (N1 = 663, N5 = 667). Kernel units as in 9cc.

## 1. Derivation (proved per pair, narrow-cell approximation sqrt(pp') -> x_c)
Odd-m Poisson for N = pp', s = chi_N(2) = (2/p)(2/p') (= +1 for (1,1), (5,5); -1 for (1,5)):
  sum_{m odd} chi_N(m) Phi(m/L) = (L/sqrt N) [ sum_n chi_N(n) Phihat(Ln/N) - (s/2) sum_n chi_N(n) Phihat(Ln/2N) ].
Writing n = 2^e n_o (n_o odd), chi_N(n) = s^e chi_N(n_o), and O(L') = sum_{n odd} chi_N(n) Phihat(L'n/N):
  pair term per a = C_a + s D_a,  C_a = (L/2sqrtN) sum_{e even} O(2^e L) - mf_a,  D_a = (L/2sqrtN) [ sum_{e odd} O(2^e L) - O(L/2) ].
So pair(1,1) = pair(5,5) = C + D and pair(1,5) = C - D in expectation if the odd-core columns are class-blind.
Core-1 part (n = 2^e b^2, chi_N = s^e), computed analytically with the m-side odd squares (`ksq.py`, Moebius partial sums converge
by a = 61 at every lam): same-class pairs -2.000, mixed pairs 0.000, hence D_core1 = -1.000 exactly and the pooled 1 mod 4 value
is -1.000: **the 9b plateau -1 is the average of -2 (chi_N(2) = +1) and 0 (chi_N(2) = -1)**; for mixed pairs the dual core-1 sum
cancels the m-side mean field identically at every a (a theta identity). D = -1 + D_ns, D_ns = linear functional of the odd-core
non-square profile at the dual scales 2^e L_a (e odd) and L_a/2: the class split measures V at scales lam -> lam/2^e, 2 lam.
Identity check (same columns both sides): residual <= 0.27 at lam >= 10 (test), <= 0.14 at lam >= 4 (train); larger at lam <= 1
where the Moebius ladder is truncated (a_max 3-7).

## 2. Registered test (clauses as in PREDICTION.txt; prime bootstrap, 200 resamples)
| lam | pair11 | pair55 | pair15 | D_test | D_train | 11-55 |
|---|---|---|---|---|---|---|
| 0.5 | +5.69 +- 1.67 | -1.61 +- 1.49 | -3.19 +- 0.52 | +2.61 +- 0.58 | +1.48 +- 0.43 | +7.30 +- 2.30 |
| 1 | -3.33 +- 0.95 | -0.59 +- 1.10 | -0.41 +- 0.55 | -0.77 +- 0.44 | -0.83 +- 0.36 | -2.75 +- 1.48 |
| 2 | +0.92 +- 0.70 | +1.29 +- 0.67 | +1.27 +- 0.50 | -0.08 +- 0.36 | -0.22 +- 0.25 | -0.38 +- 0.96 |
| 4 | -0.88 +- 0.53 | -0.78 +- 0.44 | +0.61 +- 0.33 | -0.72 +- 0.23 | -0.99 +- 0.16 | -0.10 +- 0.72 |
| 10 | -1.51 +- 0.29 | -1.31 +- 0.29 | +0.35 +- 0.22 | -0.88 +- 0.16 | -0.85 +- 0.10 | -0.20 +- 0.41 |
| 20 | -1.68 +- 0.21 | -1.77 +- 0.20 | +0.30 +- 0.16 | -1.01 +- 0.12 | -1.01 +- 0.07 | +0.08 +- 0.27 |

(A) pair11 = pair55: pass at lam = 1, 2, 4, 10, 20 (1.9, 0.4, 0.1, 0.5, 0.3 s.e.); **fail at lam = 0.5 (3.2 s.e.)**, refutation (> 4) not
triggered. Training had the same signs (-3.0 +- 1.0 at lam 1, +1.4 +- 1.4 at 0.5): the (1,1)-(5,5) difference at lam <= 1 is real at
about 3 s.e. combined; see 4.
(B) D_test = D_train: pass 6/6 (pulls 1.6, 0.1, 0.3, 1.0, 0.2, 0.0). Signs: pair15 - pair11 = +2.92 +- 1.10 at lam 1 (predicted +1.67
+- 0.72, positive: pass), -8.9 +- 1.8 at lam 0.5 (predicted negative: pass).
(B') D = -1.00 at lam = 4, 10, 20: -0.72 +- 0.23, -0.88 +- 0.16, -1.01 +- 0.12: pass 3/3.
(C) identity exact (max diff 0.0 on the column sums).
(D) lam = 20: pair11 = -2 (1.5 s.e.) pass, pair55 = -2 (1.2) pass, pair15 = 0 (1.9) pass; **pooled 1 mod 4 = -0.71 +- 0.10: fail
(2.9 s.e. from -1)**; training pooled -0.83 +- 0.08 (2.2 s.e.). All three combinations sit +0.3 above the core-1 values: a class-blind
non-square part C_ns ~ +0.3 at J = 1/20, the kernel law is not yet at its plateau there (the clause assumed it was).

## 3. Verdict
Registered: 15 passes, 2 fails ((A) at lam 0.5; pooled plateau). The derived class law holds: mixed pairs chi_N(2) = -1 have NO
dual-square term (0.3 +- 0.2 and 0.35 +- 0.2 at lam 20, 10 against the pooled -1), same-class pairs have -2, and the odd-frequency
functional D is -1 for lam >= 4 at both cells, i.e. D_ns = 0 outside the near field. The near field (lam <= 2) carries D_ns = +0.2
(lam 1), +0.8 (lam 2), +2.5 to +3.6 (lam 0.5) above -1, equal at both cells within errors: the class split is a second, independent
measurement of the near field, and the two-scale relation of section 1 ties it to V at lam/2^e and 2 lam.

## 4. Unexpected (unregistered): (1,1) differs from (5,5) at lam <= 1
At lam = 1 pair11 - pair55 = -3.0 +- 1.0 (train), -2.7 +- 1.5 (test); at lam 0.5 +1.4 +- 1.4, +7.3 +- 2.3. The Poisson split (`split_*.log`)
puts it in D^{cc} (D^{11} = -1.1, -2.1 vs D^{55} = +1.0, +0.5): the odd-core columns are NOT class-blind near k ~ p. Mechanism
candidate: for k ~ p the symbol is (p/k) = ((p - k)/k) and the 2-adic valuation of the shift p - k is fixed by p mod 8 and k mod 8
(p - k = 0 mod 8 for k = p mod 8), so the resonance structure of 9mm's addendum (shared squarefree cores of the shifts) differs
between the classes beyond the chi_N(2) factor. Not derived here.

Labels: section 1 per-pair Poisson and C/D split proved; core-1 values computed analytically (Moebius sum converged); universality
in lam and class-blindness of odd cores heuristic (the latter refuted at lam <= 1); section 2 registered; section 4 computed, unregistered.
