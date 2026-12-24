# z_even: the mod-8 class contrast is the even-modulus column of the Legendre matrix (fork hand-off, 24 Dec 2026, scratch only)

Files: `register.py`/`register.log` (training profiles of z_psi converted to the three column objects), `PREDICTION.txt`
(registered 19:16:25 UTC, before any test column sum), `colsums.py` (S_k and E_k for all primes 1 mod 4), `analyze.py`
(three objects, 16-group prime bootstrap with exact resample baselines, identity check), `analyze_train.log`, `analyze_test.log`,
`X_train.json`, `X_test.json`, `verdict.log`. Column-sum caches deleted (quota).

## 1. Identity (proved, elementary)
For p = 1 mod 4 and odd k: (2k/p) = (2/p)(k/p), and the class indicators of p mod 8 are (1 +- (2/p))/2. With
S_k = sum_{p = 1 (4)} (k/p) (odd modulus k) and E_k = sum_p (2k/p) (the Legendre column at the EVEN modulus 2k):
S^(1)_k = (S_k + E_k)/2, S^(5)_k = (S_k - E_k)/2 exactly. Hence, in kernel units (z_psi normalisation),
X_oo = (Psi11 + Psi55 + 2 Psi15)/4 (odd-column pair term = pooled 1 mod 4), X_ee = (Psi11 + Psi55 - 2 Psi15)/4 (even-column
pair term, diagonal P_k), X_oe = (Psi11 - Psi55)/4 (odd-even cross term, diagonal sum_{p not | k} (2/p)), up to the diagonal
corrections (P5 - P1)/2, N1 - N5 and N1(N1-1) vs N^2/4. Verified: the direct (S, E) computation and the class-column route agree
to 0.004-0.025 kernel units at all lambda on both cells (`analyze_*.log`, column "identity check"); the Psi values reproduce
z_psi's psi_A.json exactly (-5.855, 0.495, 5.738 at lambda 0.25).
**Reading:** the mod-8 class contrast of 9qq/9tt is not a property of the classes; it is the covariance of the odd-modulus column
k with the even-modulus column 2k, and Psi15 - (Psi11 + Psi55)/2 is the difference between the even- and odd-modulus column
variances. The Legendre matrix at even moduli enters through the primes' class mod 8 only because (2/p) is the class indicator.

## 2. Plateaus (derived from the 9qq analytic core-1 values: same-class pairs -2, mixed pairs 0)
E_k^2 - P pair part = sum over pairs of chi_N(2) x (odd pair term): (+1)(-2)/2 + (-1)(0)/2 = -1.
S_k E_k pair part = sum over pairs of (2/p')(pp'/k): the (1,1) and (5,5) blocks enter with opposite signs and cancel, mixed pairs 0.
So X_oo -> -1, X_ee -> -1, X_oe -> 0 as lambda -> infinity. On the existing z_mod8 data (test cell [60000, 90000), not blind):
lambda 20: X_oo -0.71 +- 0.11, X_ee -1.01 +- 0.11, X_oe +0.02 +- 0.07; lambda 10: -0.53, -0.88, -0.05; lambda 4: -0.11, -0.72, -0.02.
The even-column term is at its plateau -1 and the cross term at 0 already from lambda = 4, while the odd-column term is still
in its near field (-0.11 at lambda 4, -0.71 at lambda 20): the slow approach of the pooled kernel law to -1 (the 9qq pooled fail)
is entirely an odd-modulus effect. (computed; plateau values derived)

## 3. Registered test: fresh cell [700000, 900000), all primes 1 mod 4, N = 7336 (N1 = 3686, N5 = 3650), x_c = 793725
Predictions = inverse-variance mean of the z_psi cells A, B, T converted by the identity (s.e. = max(weighted s.e., half spread)).

| lambda | X_oo pred / meas / pull | X_ee pred / meas / pull | X_oe pred / meas / pull |
|---|---|---|---|
| 0.25 | +1.56+-0.31 / +1.32+-0.53 / -0.38 | -4.82+-0.44 / -5.02+-0.38 / -0.34 | -2.20+-0.41 / -2.25+-0.17 / -0.09 |
| 0.50 | -0.34+-0.22 / -0.37+-0.41 / -0.08 | +2.71+-0.22 / +2.42+-0.34 / -0.71 | +2.17+-0.26 / +2.54+-0.34 / +0.85 |
| 1.00 | -1.63+-0.32 / -1.81+-0.26 / -0.44 | -0.71+-0.18 / -0.73+-0.35 / -0.05 | -1.17+-0.32 / -1.13+-0.19 / +0.10 |
| 2.00 | +0.76+-0.29 / +0.62+-0.18 / -0.42 | +0.06+-0.20 / +0.22+-0.15 / +0.66 | -0.42+-0.20 / -0.23+-0.16 / +0.73 |

(A) identity: exact (check, not a clause). (B) 12/12 within 2 combined s.e., worst |pull| 0.85 (refutation at 4: not triggered).
(C) signs of X_oe at lambda 0.25, 0.5, 1: -, +, - at 13.0, 7.4, 5.8 s.e. from 0: 3/3 pass. (D) |X_oe(2)| = 0.23 < |X_oe(1)| = 1.13: pass.
(E) |X_ee(2) + 1| = 1.22 < |X_oo(2) + 1| = 1.62: pass. **All 17 registered clauses pass.**

## 4. What it says
The near field has three universal profiles, not one: the odd-column variance X_oo (the 9jj/9pp object), the even-column
variance X_ee, and the odd-even covariance X_oe, all per pair in kernel units, transferring from x_c = 7e4 to 8e5 (factor 11)
within errors. X_ee and X_oe are large in the near field (|X| up to 5 at lambda 0.25, with alternating signs - + - for the cross
term) and reach their derived plateaus (-1, 0) by lambda = 4, two octaves before the odd column does. The "class structure" of
9qq/9tt is these two objects seen through the class indicator (2/p). The even-modulus column 2k is the natural second coordinate
of the near field; the cross term X_oe(lambda) is the scale-2 correlation of the Legendre matrix (column k against column 2k),
the object that Theorem 9 (9ss) relates across scales 2^e lambda. Not derived here: the near-field values themselves (free half).

Labels: section 1 proved; section 2 derived (plateaus) and computed (existing data); section 3 registered, 17/17; section 4 reading.
