# z_crossL: cross two-point function of (L(s,chi_D), L(s,chi_{-4D})) at form-factor time tau, per sign(D)

Registered: PREDICTION.txt (sha in PREDICTION.sha), 20:20:53 UTC, before any zero was computed. Scripts: crossL.py (pari zeros to height 40, 60 moduli per class k mod 4 in r in [0.9, 1.1], cell xc = sqrt(450000*600000), seed 5; window w_tau(p) = exp(-(log p - tau log k)^2/(2 sigma^2)), sigma = 0.1), patch.py (two L-functions, k = 551381 and 561469, whose default pari zero list missed a close pair at heights 18.6 and 9.0; redone with divz = 32: the exact prime-side check then passes everywhere), analyze.py. Logs: crossL.log, analyze.log; data crossL_rows.json, analyze.json.

## 1. Degeneracy assessment of the 9zz decomposition (proved, algebra)
The 9zz identity uses ALL primes: A_1 = S_1 + S_3, A_2 = S_1 - S_3 with S_c = sum over p = c mod 4 of (k*/p) w_p. It is not degenerate. Its cross term is exactly
  cross-L = 2(A_1 A_2 - (P_1 - P_3))/(4 P_1) = [(S_1^2 - P_1) - (S_3^2 - P_3)]/(2 P_1),
i.e. half the difference between the pair term of the primes 1 mod 4 and the pair term of the primes 3 mod 4 (checked to 1e-16 on the 120 moduli here). Moreover (k*/p) = (p/k) for every odd prime p in both classes of k, so the two "L-functions" see the same column (p/k): the "cross-L" term is a prime-class split of ONE column, not a correlation between two different sign sequences on the cell. The 9zz figure "cross-L carries 42-74 %" is therefore correct arithmetic, but its meaning is: the near-field pair term of the primes 3 mod 4 is much smaller than that of the primes 1 mod 4. At the peak (tau = 1, this draw): class 1: V(p = 1 mod 4) = +0.51 +- 0.37, V(p = 3 mod 4) = +0.17 +- 0.15; class 3: -0.27 +- 0.13 and +0.02 +- 0.16 (60 moduli each, large scatter).

## 2. Cross prime term (derived)
chi_D(p) chi_{-4D}(p) = chi_{-4}(p), so the diagonal prime term of <A_1 A_2> is sum_p chi_{-4}(p) w_p^2 = P_1 - P_3: deterministic, +P at a cell of primes 1 mod 4, ~0 over all primes. On the zero side A_i = -Z_i - C_i (explicit formula, verified: rms residual 0.07-0.15 against rms 100-450 at tau = 1-1.3 after the patch), so the connected cross correlation of the zeros is X(tau) = <(Z_1 + C_1)(Z_2 + C_2) - (P_1 - P_3)>/P_all. For a random-matrix pair of independent L-functions X = 0; the Haar/ratios prediction for this pair is not independence at the prime diagonal when the cell is restricted to p = 1 mod 4 (then the diagonal is the full P), but over all primes it is 0.

## 3. Measured X(tau) per sign of D (computed; modulus bootstrap, 400)
| tau | X, D > 0 | X, D < 0 | difference |
|---|---|---|---|
| 0.25 | -0.04 (0.04) | +0.01 (0.04) | -0.04 (0.06) |
| 0.5 | -0.23 (0.15) | +0.25 (0.12) | -0.48 (0.19) |
| 0.65 | +0.05 (0.11) | +0.21 (0.09) | -0.16 (0.14) |
| 0.8 | -0.19 (0.13) | +0.17 (0.14) | -0.36 (0.19) |
| 0.9 | -0.08 (0.12) | -0.24 (0.16) | +0.16 (0.20) |
| 1.0 | +0.16 (0.21) | -0.15 (0.11) | +0.31 (0.24) |
| 1.1 | +0.12 (0.11) | -0.05 (0.12) | +0.18 (0.17) |
| 1.2 | -0.16 (0.09) | -0.01 (0.07) | -0.15 (0.12) |
| 1.3 | +0.06 (0.09) | +0.09 (0.12) | -0.02 (0.15) |
| 1.5 | +0.02 (0.09) | +0.08 (0.07) | -0.06 (0.12) |
| 1.75 | -0.05 (0.08) | -0.02 (0.09) | -0.03 (0.12) |
| 2.0 | -0.01 (0.06) | -0.05 (0.05) | +0.04 (0.08) |
Own correlations O_1, O_2 (conductor k, 4k): at tau = 1 they agree within errors in both classes (clause C); at tau = 2 all four are -0.55 +- 0.07 (the pair-scale self-dual value, same for both signs and both conductors).

## 4. Verdicts
(A) fail: X(1) for D > 0 is +0.16 +- 0.21 (0.8 s.e.), D < 0 is -0.15 +- 0.11; same signs and sizes as 9zz (+0.22/-0.13) but not significant on this independent draw of 60 + 60 moduli with the window at p ~ k. (B) fail: the largest class difference is at tau = 0.5 (-0.48 +- 0.19, 2.5 s.e., opposite sign to tau = 1), not in [0.8, 1.3]. (C) pass. (D) fail (follows from B). Refutation clause triggered: the class difference at tau = 1 is +0.31 +- 0.24 (1.3 s.e.), below 2 s.e.
Reading: the 9zz zero-side numbers reproduce in sign and size but the identification "parity split = cross correlation of the zeros at tau ~ 1" is not confirmed at 2 s.e. by an independent draw; and the decomposition's cross term is, on the prime side, a prime-class (p mod 4) split of one column, so the cleaner object to register next is V(p = 1 mod 4) - V(p = 3 mod 4) per class of k on a full cell (thousands of moduli), not zero sums of 60 moduli. The unregistered tau = 0.5 feature (window at p ~ sqrt k, opposite class pattern, 2.5 s.e.) is noted, not claimed.
Labels: section 1 proved; 2 derived; 3 computed; 4 registered (1 of 4 clauses pass, refutation triggered).
