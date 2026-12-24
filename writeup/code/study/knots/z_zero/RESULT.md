# z_zero: the near-field peak with zero empirical constants (10i with 10g's derived Delta_ro), registered at x_c = 500000 (24-25 Dec 2026, 23:00-23:45 UTC)

Scratch only (fork). Files: measure2.py (z_synth/synth_measure.py plus the per-k square contributions Q_sm, Q_ro of the sieved
reference: sum over perfect squares s^2 in the window, s odd with spf(s) > 7, of (s^2/k) in {0, 1}, split by the 7-smoothness of the
core of |s^2 - k|), pcount.py (prime counts P per window and class, no symbols), zero.py (models Z0, Z1, measurement, bootstrap),
verdict.py; logs zero_A.log (training), zero_C_pred.log, zero_C_meas.log, verdict.log; json; PREDICTION.txt + PREDICTION.sha
(23:14 UTC, before any Legendre symbol of a prime of the fresh cell). Intermediate npz deleted.

## 1. Models (no fitted number)
Z1: remove the squares from the sieved reference (j = 1 mod 4 coprime to 105) per k and part, S'_part = S^int_part - Q_part,
J' = J - N_sq, thin at delta' = P/J' (P = prime count), F_sm = 1.04 (10c local model, derived):
  V^Z1 = F_sm delta' own'_sm + delta' own'_ro + delta' X'.
Z0: the 10i formula with b_ro = -delta E[Q_ro] and b_sm = -delta E[Q_sm] derived from the squares (10g) instead of b_ro = -cP fitted.
Z0 and Z1 agree within 0.002 at every window and class (both cells). The smooth-part intercept from the squares is small
(b_sm/P = -0.0002 to -0.0003; 10i's b_sm = 0 was right to this level).

## 2. Training, x_c = 350000 (computed): residuals meas - Z1
class 1: -0.040, -0.023, -0.040, -0.031 (a = 0.1 ... 1.0), -0.148 (a = 2), -0.086 (L);  class 3: -0.016, -0.016, -0.017, -0.020,
-0.066 (a = 2), -0.085 (L).  Compared with 10i (c fitted on this cell): identical at a <= 1 (the fitted c reproduced exactly the
squares' shift, as 10g says), a = 2 class 1 -0.19 -> -0.15, L unchanged, a = 2 class 3 +0.01 -> -0.07.
Mean shifts: measured Delta_ro(thinning with squares) -2.1, -6.7, -11.0, -24.0 vs derived b_ro -2.2, -6.5, -11.0, -22.7 (a <= 1);
residual after removing the squares (Z1) -0.2, 0.0, -1.3 signs at a <= 1, but -5.1 (a = 2) and -3.9 (L) for class 1 and +4.2, +2.3
for class 3. The smooth-part residual is +0.8 to +1.7 signs (class 1, a <= 1), +5 at L; about -0.2 for class 3.

## 3. Registered fresh cell x_c = 500000 (verdict.log): 21 of 28 clauses
| window | V_1 meas | Z1 | diff | V_3 meas | Z1 | diff | X_1 meas / Z1 | Delta_ro meas / b_ro | resid after squares (1, 3) |
|---|---|---|---|---|---|---|---|---|---|
| a0.1 | +0.664 ± 0.044 | +0.708 | -0.044 | -0.140 ± 0.019 | -0.140 | -0.000 | -0.261 / -0.223 | -2.53 / -2.31 | -0.22, -0.04 |
| a0.3 | +0.354 ± 0.026 | +0.396 | -0.041 | -0.173 ± 0.019 | -0.166 | -0.008 | -0.558 / -0.526 | -7.59 / -7.55 | -0.03, -0.67 |
| a0.5 | +0.238 ± 0.027 | +0.287 | -0.049 | -0.168 ± 0.026 | -0.170 | +0.002 | -0.764 / -0.713 | -12.44 / -12.62 | +0.19, -0.39 |
| a1.0 | +0.132 ± 0.018 | +0.193 | -0.061 | -0.154 ± 0.022 | -0.134 | -0.021 | -1.042 / -0.990 | -26.52 / -26.38 | -0.10, -2.34 |
| a2.0 | -0.325 ± 0.019 | -0.181 | -0.144 | -0.099 ± 0.018 | -0.027 | -0.072 | -1.792 / -1.680 | -79.50 / -74.96 | -4.37, +3.29 |
| L | -0.085 ± 0.025 | -0.003 | -0.082 | -0.158 ± 0.017 | -0.080 | -0.078 | -2.170 / -1.971 | -106.10 / -100.90 | -4.86, +0.26 |

(A) V within err = max(2 s.e., 0.15 |V| + 0.03): 7/12 (class 1 a = 1.0 misses by 0.002: diff -0.061 vs err 0.059; a = 2 and L fail in
both classes, as registered).  (B) the two 10i failures (class 1, a = 2 and L): 0/2, FAIL as predicted in the registration.
(C) X within 20 %: 6/6 (deviations 3-17 %).  (D) derived mean shift within 25 % of the measured Delta_ro at a <= 1: 8/8 (0.4-9 %);
residual after removing the squares within 2 signs: 7/8 (class 3 at a = 1: -2.34).  Refutation (a <= 1 class-1 entry off by > 0.10):
not triggered.  Class 1 at a <= 1 is systematically 0.04-0.06 below Z1 (training -0.02 to -0.04): the same bias in both cells.

## 4. What this says
(i) The constant c of 10i is derived: at a <= 1 the measured thinning intercept equals the squares' thinned column contribution to
0.4-9 % at a fresh cell (8/8), so the synthesis has no fitted number. (ii) The two 10i failures (a = 2, L) are NOT the constant:
with the derived shift they fail by the same amount (-0.14, -0.08). Their deficit is a second-moment effect: the cross term is
7 % (a = 2) and 10 % (L) more negative than thinning predicts (-1.79 vs -1.68, -2.17 vs -1.97; also at a <= 1 by 3-5 %), plus a
column-mean residual of 4-5 signs beyond the squares at wide windows (opposite signs in the two classes). (iii) F_sm sensitivity:
V^Z1 changes by own_sm_Z1 x dF/F = 1.0 x dF, so the F_sm = 1.04 of 10c's local model (range 1.01-1.05) moves V by +-0.02; the
measured own_sm exceeds F_sm delta' own'_sm by 2 % (1.063 vs 1.043 at a = 0.3), inside that range.

## 5. Status sentence
Every peak bin of V_1(a), V_3(a) for a <= 1 (the quarter-period windows of 10a-10h and up to the half period) is predicted with no
fitted constant by: the exact sieved-integer Gauss expansion (10d) split into smooth and rough shifts, the squares in the window
(10g, closed form prod l/(l+1)), thinning at the prime density delta' = P/J' (PNT), and the Hardy-Littlewood factor F_sm = 1.04 of
the smooth own term (10c). Accuracy at the fresh cell: class 3 within 0.02 (4/4), class 1 within 0.04-0.06 (a systematic -0.05, i.e.
the primes' cross term is 3-5 % more negative than the thinned integers'), cross term within 3-17 %, mean shifts within 9 %.
Not derived: the 3-10 % excess of the primes' smooth-rough cross term over thinning (grows with the window; -0.14/-0.08 at a = 2
and L), and the smooth-part residual of about +1 sign per column (10g), +5 at L.

Labels: Z0 = Z1 equivalence computed; squares' shift derived (10g) and registered 8/8; V at a <= 1 registered 7/8 (one miss by
0.002); a = 2 and L registered fail (announced); X 6/6; the cross-term excess computed, not derived.
