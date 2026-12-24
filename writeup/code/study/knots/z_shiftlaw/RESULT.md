# z_shiftlaw: the k ~ p near field as shifted-prime sums of the multiplicative function (k/.)

Registered: PREDICTION.txt (sha in PREDICTION.sha) before any Legendre symbol; register.py/.log used primality only.
Cells: A = [300000, 400000) (N = 3920), B = [450000, 600000) (N = 5704, fresh). Peak band r in [0.9, 1.1], odd squarefree k, split k mod 4.
Code: decomp.py (exact squarefree-core decomposition, per prime group), analyze.py (prime bootstrap with correct baselines), smooth.py (Q-smooth shifts).

## Exact identity (proved, checked to 0 at both cells)
(p/k) = ((p-k)/k). With n = p - k = +-c m^2 (c squarefree): S_k = sum_c B_c(k), B_c = (c/k) [N_c^+ + (-1/k) N_c^-].
For p = 1 mod 4: k = 3 mod 4 has NO square shifts (k + m^2 = 3 mod 4), so B_1 = 0 and every core is even; k = 1 mod 4 has m even always.

## Derived: the c = 1 term is the Hardy-Littlewood count of primes k +- m^2
own_1 = E_k[(N1^2 - N1)]/P with N1 = #{p = k +- m^2}. PNT gives E N1 = sum_m 2/ln(k +- m^2) (A: 34.08 vs 34.09 actual; B: 40.49 vs 40.52).
HL variance over k: only q = 1 mod 4 contribute (for q = 3 mod 4 the boosts of k + m^2 and k - m^2 are opposite and cancel in the sum):
factor prod_{q = 1 mod 4} (1 + 1/(q-1)^2) = 1.0790. Derived own_1: A 0.3200 (exact from counts 0.3176), B 0.3103 (exact 0.3093). [derived]

## Decomposition (prime bootstrap s.e.)
| | A: k=1 mod 4 | A: k=3 mod 4 | B: k=1 mod 4 | B: k=3 mod 4 |
|---|---|---|---|---|
| V exact | +0.356 +- 0.023 | -0.104 +- 0.018 | +0.337 +- 0.020 | -0.103 +- 0.013 |
| own c=1 | +0.318 +- 0.005 | 0 (proved) | +0.309 +- 0.004 | 0 |
| cum c<=10 | +0.859 | +0.054 | +0.843 | +0.054 |
| cum c<=30 | +1.123 | +0.071 | +1.098 | +0.071 |
| own complement (c>=2) | +0.215 +- 0.022 | = V | +0.204 +- 0.018 | = V |
| cross 2 B_1 (S - B_1)/P | -0.177 +- 0.009 | 0 | -0.177 +- 0.008 | 0 |
own_1 share of V_1 - V_3: 69 % (A), 70 % (B). The own terms of the cores add up (sum_c E n_c^2 / P diverges like log) and are cancelled by
cross terms between different cores: these are the HL correlations between the counts n_c(k) (which depend on k mod q) and the symbols (cc'/k) = (k/cc').
The decomposition transfers between the cells to 0.01.

## Q-smooth shifts and the heavy tail (smooth.py, cell A)
Own term of the Q-smooth-shift part of the column rises to 1.18 at Q ~ 71 and only the full set returns V_1 = 0.356; the complement's own term is ~0 for Q >= 2000.
The 20 columns with the largest |S^(1)| (p = 1 mod 8): 18/20 (A), 19/20 (B) have k = 1 mod 8, and they are exactly the k with (k/q) = +1 for q = 3, 5, 7, 11, 13 (and mostly 17, 19):
for such k and p = 1 mod 8 the shift is n = 8j and (p/k) = (k/j) = +1 for every 13-smooth j. corr(S^(1), S^(1)_{223-smooth}) = 0.82 over k = 1 mod 8.
Reading: the Legendre column at k ~ p is the completely multiplicative function f_k = (k/.) sampled at the shifted primes p - k (|n| < 0.14 x);
its family moments are the moments of a random multiplicative function's mean value with prime weights. R4 (9yy) lives in k = 1 mod 4 columns:
R4(p = 1 mod 8) = +1.23 (A), +1.17 (B) for k = 1 mod 4 vs +0.03, +0.07 for k = 3 mod 4 (k-jackknife, rough); class 5 mod 8: ~ -0.06 to -0.11.
A deterministic count (the c = 1 part) has connected fourth cumulant -2 (E B^2/P)^2 ~ -0.05: it cannot produce R4; the residue-pattern columns do. [computed]

## Registered verdicts
P1 pass (proved). P2 pass (share 69/70 %, >= 50 %). P3 pass (cum c<=10 = 0.86, not within 0.10 of 0.356). P4a FAIL (complement own +0.215, predicted ~ -0.09).
P4b FAIL (cross -0.177, predicted [+0.02, +0.22]). P5 pass (c = 1 cannot produce R4). P6 pass (18/20, 19/20 in one class). P7a pass (0.3 %), P7b pass (0.028), P7c pass.
8 of 10; refutation not triggered.
