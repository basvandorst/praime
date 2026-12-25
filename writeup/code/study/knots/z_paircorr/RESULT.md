# z_paircorr: the smooth-rough cross-term excess is a sieve-level effect, not pair correlation

Registered: PREDICTION.txt (sha in PREDICTION.sha, written before any prime symbol of the fresh cell x_c = 420000 was computed).
Scripts: paircorr.py (HL pair-correlation model, training cell), ladder.py (sieve ladder, no prime symbol), pcount.py (prime counts),
measure2.py (copy of z_zero, prime measurement), compare.py (clauses). Data: ladder_A.json (x_c = 350000), ladder_D.json, P_D.json,
D_prime.npz, compare_D.json. Logs: pc_A.log, ladder_A.log, ladder_D.log, measure_D.log.

## 1. HL pair correlation does NOT produce the excess (computed, training cell)
Model: X_pred = (2/P) E_k sum_{n smooth, n' rough} (n/k)(n'/k) d(n) d(n') S_rel(n - n'), S_rel(h) = C prod_{q | h, q > 7} (q-1)/(q-2),
C = prod_{q > 7}(1 - 1/(q-1)^2) = 0.9535, d(n) the PNT density normalised to P (also constant delta).  Excess over thinning:
class 1: -0.0000, -0.0006, -0.0008, -0.0015, -0.0024, -0.0037 (a = 0.1 ... 2.0, L); class 3 the same size.
Measured excess (z_zero, training): -0.03 to -0.21.  The singular series of the DIFFERENCE n - n' explains at most 2 % of it. Refuted.

## 2. Sieve ladder (computed, no prime symbol, no constant)
Reference at level z: n = 1 mod 4, spf(n) > z, not a square; delta_z = P/J_z.  X_z = (2/P) delta_z^2 E[S_sm S_ro], V_z = delta_z E[S^2 - J]/J.
z = 7 is the 10i/z_zero baseline (delta 0.34); z = 31 has delta 0.50-0.53; z = 113 has delta 0.66-0.70; z = 499 has delta 0.9-0.96
(there the reference is nearly the primes themselves, so the ladder is no longer a prediction).
Training x_c = 350000, class 1, X_7 -> X_31 -> X_113 -> measured:
  a1.0: -1.014 -1.058 -1.060 | -1.080;  a2.0: -1.726 -1.813 -1.827 | -1.846;  L: -2.020 -2.125 -2.142 | -2.228.
own_sm_7 -> own_sm_31: 1.022 -> 1.073 at a = 0.3 (measured 1.077): the 10c factor F_sm = 1.04 IS the sieve ladder of levels 11-31
(the levels 11-31 are where delta goes from 0.34 to 0.5; the shift cores' local factors E_q of 10c act there).

## 3. Fresh cell x_c = 420000, registered (ladder z = 31 vs primes)
class 1   X_meas (se)     X_7    X_31  |  V_meas (se)    V_7    V_31
  a0.1   -0.235 (0.026) -0.218 -0.225 | +0.690 (0.032) +0.675 +0.711
  a0.3   -0.557 (0.031) -0.530 -0.534 | +0.362 (0.022) +0.362 +0.399
  a0.5   -0.757 (0.038) -0.717 -0.746 | +0.230 (0.019) +0.250 +0.274
  a1.0   -1.056 (0.047) -1.001 -1.047 | +0.145 (0.016) +0.156 +0.166
  a2.0   -1.791 (0.057) -1.700 -1.793 | -0.333 (0.010) -0.227 -0.263
  L      -2.182 (0.063) -1.991 -2.104 | -0.106 (0.014) -0.041 -0.023
class 3: X within 0.01 of X_31 at every window; V_31 within 0.03 at a <= 1 (4/4); a = 2: -0.118 vs -0.015; L: -0.158 vs -0.087 (predicted fails).
Clauses: (A) 2/2 (X below the baseline at all 6 windows; ladder beats baseline at a = 1, 2, L); (B) 6/6 (X within 2 s.e. of X_31 at
a <= 1; within 6 % at a = 2 and L: 0.1 % and 3.7 %); (C) 5/5 (V within max(2 se, 0.05) at a <= 1; V_31 closer than V_7 at a = 2);
(D) 4/4 for a <= 1, and the two predicted fails happened; (E) 1/2 (excess/step = 0.98 at a = 2, registered range 1.0-2.0; L: 1.68).
No refutation trigger fired.  Tally 18/20 clauses, 20/20 counting the two registered expected fails.

## 4. What is left (computed on the fresh cell, by part)
After the ladder the cross term X is closed at all windows (class 1: |X_meas - X_31| <= 0.08 = 1.3 s.e. at L, <= 0.01 elsewhere).
The remaining V deficit sits in own_ro only, at wide windows: own_ro meas - own_ro_31 = -0.05 (class 1, a = 2), -0.04 (class 1, L),
-0.09 (class 3, a = 2), -0.06 (class 3, L); |own_sm meas - own_sm_31| <= 0.02 except a = 2 class 1 (-0.02) and L class 1 (+0.04).
So the "wide-window failure" of 10i/z_zero is not a cross-term problem: it is the rough part's own variance beyond r = 1.5 (the dip region).

## Labels
Refuted (computed): pair-correlation (difference singular series) as the source of the cross-term excess.
Registered, confirmed on a fresh cell: the cross-term excess equals the sieve ladder from level 7 to level 31 (delta 0.34 -> 0.5), to 4 %.
Computed, interpretation: the 10c factor F_sm = 1.04 is the same ladder for own_sm.  Not yet derived: the ladder increments from the
10c local factors E_q(c) (q = 11 ... 31) in closed form; that derivation would make the near field constant-free with the ladder replacing F_sm.
Open: own_ro deficit -0.05 to -0.09 at a >= 2 (both classes).
