# z_psi: registered per-class pair profile Psi_cc'(lambda), predicted from two training cells and tested at [1.2e6, 1.5e6)

Definition (z_mod8 normalisation, kernel units): Psi_cc'(lambda) = sum over odd squarefree k of Phi_4(k/M) T_k / Den / (npairs/x_c),
Phi_4(x) = x^4 e^{-x^2/2}, M = lambda x_c, x_c = sqrt(x1 x2), T_k = S_c S_c' - delta_cc' P_c, classes c, c' in {1, 5} mod 8.
Errors: 16-group prime bootstrap (B = 120), resample baseline sum m_g^2 P_g approximated by (sum m_g^2 N_g / N) P (P differs from N by at most a few units).

Training: A = [60000, 90000) (N1 = 663, N5 = 667), lambda = 2^(j/2), j = -4..8 (psi_A.log); B = [200000, 280000) (N1 = 1597, N5 = 1608), j = -4..4 (psi_B.log).
Agreement A vs B over j = -4..2: chi^2/7 = 0.90 (11), 0.13 (55), 0.35 (15) (register.log). Universality in kernel units holds across x_c 73485 -> 236643.

Registration: PREDICTION.txt (18:55 UTC, before any test column sum), predictions = inverse-variance mean of A and B, s.e. = max(weighted s.e., |A-B|/2).

Test: [1200000, 1500000), N1 = 5295, N5 = 5298, x_c = 1341641, j = -4..2 (psi_T.log, verdict.log):

| lambda | Psi11 pred / meas / pull | Psi55 pred / meas / pull | Psi15 pred / meas / pull |
|---|---|---|---|
| 0.25 | -6.60 / -8.35 / -2.04 | +0.98 / +1.26 / +0.44 | +6.08 / +6.65 / +0.49 |
| 0.35 | +2.30 / +3.41 / +1.14 | -1.61 / -2.07 / -0.57 | +1.76 / +2.02 / +0.45 |
| 0.50 | +5.97 / +7.27 / +0.98 | -1.86 / -2.09 / -0.24 | -3.06 / -3.04 / +0.05 |
| 0.71 | -2.48 / -3.63 / -1.27 | -1.84 / -1.79 / +0.07 | -2.95 / -2.97 / -0.03 |
| 1.00 | -4.05 / -5.21 / -1.49 | -0.26 / +0.13 / +0.59 | -0.70 / -1.10 / -0.82 |
| 1.41 | -1.29 / -2.00 / -1.06 | +0.37 / +0.89 / +0.91 | +0.25 / -0.68 / -2.05 |
| 2.00 | +0.32 / -0.18 / -0.77 | +1.35 / +1.82 / +0.82 | +1.10 / +0.41 / -1.80 |

Verdicts:
- (A) 21 values within 2 combined s.e.: 19 of 21 pass; 2 at 2.04 and 2.05 s.e. (Psi11 at 0.25, Psi15 at 1.41); none beyond 3. Refutation (> 3 of 21 beyond 3 s.e., or any beyond 5) NOT triggered. Formally 2 fails of 21 on the 2-s.e. clause.
- (B1) Psi11 = Psi55 at lambda = 1.41 and 2.00: FAIL at both (-2.89 +- 0.56, -2.00 +- 0.47). The training cells were too small to see it; the (1,1) and (5,5) classes differ out to lambda = 2.
- (B2) Psi11 - Psi55 in the registered ranges at lambda = 1.00, 0.50, 0.25: pass 3/3 (-5.34, +9.36, -9.61).
- (B3) six registered signs of Psi15: pass 6/6.
- (C) pooled identity: pass.

Tally: 33 clauses registered (A 21, B1 2, B2 3, B3 6, C 1), 29 pass, 4 fail (2 marginal at 2.0 s.e., 2 real: Psi11 != Psi55 at lambda 1.41, 2). Refutation clause not triggered.

Reading: the per-class pair profile is universal in kernel units from x_c = 7e4 to 1.3e6 (factor 18) at the level of the combined errors, with a systematic trend in Psi11 (test more negative than training at 0.25, 0.71, 1.0, 1.41 by 1-1.5 s.e. each: 7 of 7 Psi11 pulls have |pull| >= 0.77 and 6 of 7 point the same way as the sign of Psi11 itself, i.e. the (1,1) profile grows ~15-25 % in amplitude with x_c, or the errors of the small training cell A are underestimated). The (1,5) and (5,5) columns show no trend. The class structure is strong and stable: Psi11 - Psi55 = -9.6, +9.4, -5.3, -2.9, -2.0 at lambda = 0.25, 0.5, 1, 1.41, 2 (all > 4 s.e.), i.e. the classes 1 and 5 mod 8 are not interchangeable anywhere below lambda = 2; 9qq's "pair11 = pair55 for lambda >= 1" is refuted with power here (it passed there only at ~2 s.e. errors).

Files: colsums_psi.py / colsums_psi2.py (column sums, tiled Legendre tables; odd-only save), psi.py / psi2.py / psi3.py (profile + bootstrap; psi3 = mmap variant for the big cell), convert.py, verdict.py, register.log, pred.json, psi_A/B/T.json and .log, verdict.log, PREDICTION.txt. Column-sum caches deleted (quota).
