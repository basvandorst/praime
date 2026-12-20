# PRED_x33_2: q = 3, n = 13: r_K = c0 - N T3/HL4

Written 2026-12-18 about 13:35 UTC. (3,13) has never had its four-point count compared with HL4 (X31's cycle 7 was
killed unfinished; PRED_x31_7 is unevaluated). Pair-level numbers at (3,13) exist from X31's cycle 3
(val_fq_3_13.txt: T3 = 458101488, base^2 sum S^2 = 2.033026942e14, lam_tw = 3.886).

Law (found on dev, q = 3, odd n = 5, 7, 9, 11): r_K = c0 - x, x = N T3/HL4, c0 = 0.93 +- 0.10
(r_K + x = 0.855, 1.245, 0.881, 0.896 with block noise 0.25, 0.30, 0.21, 0.15). Even n carries an extra term from
the real character mod t^3 - t (supersingular: its two inverse roots are +-i sqrt 3, so its sum over irreducibles
vanishes at odd n and is large at even n); even n is not used.
At (3,13): x = N T3 / (base^2 sum S^2) = 3.592 (HL4 replaced by base^2 sum S^2: relative error 6e-5).

Predictions:
* P2a: r_K(3,13) in [-3.06, -2.26] (centre -2.66).
* P2b: c_tot(3,13) in [6.3, 7.5] (2 lam_tw = 7.77, lam_diag assumed 1.6 .. 2.0 as at odd n = 7, 9, 11, plus P2a).
* gates |gateK|, |gateH| < 1e-9.
PASS = P2a and P2b and gates. P2a is the test of the law; P2b depends in addition on the lam_diag guess.

What this does and does not discriminate: pure superposition (r_K = 0) and "no further drift" (r_K about -2.1 as at
n = 11) are outside the window; X31's linear fit (-0.80 - 0.39 (n - 7) = -3.14) is just outside; a slope
-n/(2 s2) with fitted constant (-2.95) is inside, so the 3-AP form of the slope is not separated from that one.
P2b conflicts in part with X31's unevaluated P7a (c_tot in [3.5, 6.5]).

Run: fqi.c (fqk.c with the g2 -> -g2 symmetry and a cache-blocked loop order; must reproduce r_K, c_tot, lam_diag
of dev points to the printed digits before it is used). One process, nice 10, ulimit -v 700000. If it has not
finished at 14:50 UTC it is killed by PID and the cycle is reported NOT RUN.
