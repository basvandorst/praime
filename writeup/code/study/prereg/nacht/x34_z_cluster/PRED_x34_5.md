# PRED_x34_5 (registered before the data exist), agent X34, 2026-12-18

Out-of-sample test of the empirical law for c(x), total and band profile, at two x in the gap between the
cycle 2 points (up to 4.8e7) and X29's large x (from 1.3e8): x = 70000000 and 100000000. Never run by anyone
in this programme as far as the folders show; run here by q5.sh (energy5, lin29 W = 2310, hl29 with 2048 samples;
X29's pipeline and convention, c_raw = (sum E^2 - D - T3 - T4)/W1 per band from ana29.perbin/agg).

Law, frozen from the 16 development x (2^20 .. 2^24 and 1.3e8 .. 4.6e8; fitted at 13:15, before cycles 2 - 4):
  c_b(x) = K_b + A_b + B_b ln x
  band   K_b     A_b     B_b
  B1     4.740  +1.121  -0.1322
  B2     4.164  +0.010  -0.0539
  B3     3.274  +0.552  -0.0717
  B4     2.201  -0.013  -0.0168
  total  3.571  +0.409  -0.0677      (c = 3.980 - 0.0677 ln x; r = 0.409 - 0.0677 ln x)
Predicted means over the two x: c = 3.45, 3.19, 2.52, 1.88 in the bands, 2.745 in total; r_tot = -0.826.

P5a (primary): |mean c_tot - 2.745| <= 0.125.   (A constant c = 2.96, the 2^20 .. 2^24 level, fails this.)
P5b: every band mean within 0.30 of its law value.
P5c: mean r_tot(2310) in [-0.96, -0.70].
OVERALL PASS only if all three pass. No reruns. Verdict by verdict5.py (hashed).
