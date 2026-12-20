# PRED_x31_6 (angle A): does pair superposition stay exact for q = 7 at higher degree?

Context: r_K = c_tot - c_K (PRED_x31_5). Seen so far: q = 3 drifts negative (n = 5..11: -0.50 0.29 -0.80 -1.38
-1.62 -0.82 -2.14); q = 5: 0.04 -0.85 0.70 -0.42 (n = 4..7); q = 7: 0.05 -0.22 0.86 (n = 3..5); q = 11, 13 at n = 5:
-0.05, +0.04. Question: is the drift special to q = 3 (smallest odd field, prime norm 3) or does every odd q drift
once n is large enough?

Fresh: (7,6) and (7,7), nothing four-point computed there (only FFT-level pair sums at (7,6) in cycle 3).

Prediction (drift is special to q = 3): at (7,6) and (7,7)
* P6a: |r_K| < 1.0 at both.
* P6b: c_tot in [6.0, 8.5] at both (6q/(q-1) = 7.0; dev 7.28 7.42 8.48).
PASS = P6a and P6b. If (7,7) does not finish before the hard stop the verdict is on (7,6) alone and says so.
