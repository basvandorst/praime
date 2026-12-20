# PRED_x31_7 (angle A): one more degree at q = 3, n = 13

Fresh: (3,13) with the four-point count and HL4 (cycle 3 ran only the FFT-level pair sums there; nothing
four-point). One run of fqk, expected about 35 minutes; if it is not finished at 12:50 UTC it is killed by PID
and the cycle is reported as NOT RUN (no verdict).

Seen at q = 3 (n = 5..12):
  c_tot  7.91 10.40 7.80 12.13 6.81 11.55 5.93 11.11
  r_K   -0.50 +0.29 -0.80 -1.38 -1.62 -0.82 -2.14 -3.58   (exact pair superposition residual)
  r      .    2.99  2.30  2.63  2.72  3.72  2.80  2.82    (Goldbach-form residual, noticed post hoc to be stable)

Predictions at (3,13):
* P7a (odd-n coefficient keeps falling below 6q/(q-1) = 9): c_tot in [3.5, 6.5].
* P7b (superposition residual keeps drifting): r_K in [-4.8, -1.6].
* P7c (post hoc pattern, first blind test): r in [2.0, 3.9].
* gates |gateK|, |gateH| < 1e-9.
PASS = all three and the gates. Each of P7a, P7b, P7c is also reported separately.
