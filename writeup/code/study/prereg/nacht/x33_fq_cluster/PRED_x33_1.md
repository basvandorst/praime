# PRED_x33_1: the residual r_K has no drift where no prime of norm 3 exists (fresh fields F_9, F_25, F_27, F_49, fresh primes 17, 19, 23)

Written 2026-12-18 about 13:33 UTC, before any run at the fresh points below.

Statistic: X31's exact pair-superposition residual r_K = c_tot - (2 lam_tw_ex + lam_diag), computed by fqg.c
(X31's fqk.c plus rows, extended to F_q with q = 9, 25, 27, 49 by field tables). x = N T3 / HL4 is the 3-AP count in
c-units. sd_blk = scatter of r_K over 64 random blocks of shifts (noise estimate, new).

Seen on dev (all X31 points re-run with noise): at q = 3, odd n = 5, 7, 9, 11: r_K + x = 0.86, 1.25, 0.88, 0.90
(sd 0.25, 0.30, 0.21, 0.15), i.e. r_K = c0 - N T3/HL4 with c0 = 0.93 +- 0.10: a drift linear in n. At q = 5, 7, 11, 13
there is no such drift (r_K + x grows with n), r_K oscillates within +-1.1 (q = 5, 7) and +-0.3 (q = 11, 13).
Protocol slip: while gating fqg I printed r_K at (9,2), (9,3), (9,4): 1.21, 0.02 +- 0.07, 0.13 +- 0.34. These three
points are therefore dev, not fresh. They already speak against a characteristic-3 origin of the drift.

Law A (registered): the drift term -N T3/HL4 belongs to F_3[t] only (the field with primes of norm 3 and units +-1);
for every other odd q, r_K stays bounded and small.

Fresh points. Quick set Q: (9,5), (17,3), (17,4), (19,3), (19,4), (23,3), (23,4), (25,3), (27,3), (49,3).
Long set L (run only if time remains after the (3,13) job of PRED_x33_2): (9,6), (25,4), (27,4).

Rules (verdict1.py):
* gates at every point: |gateK|, |gateH| < 1e-9; r_K_rows = r_K to 1e-5; I = Imob; sumA - I^2 = 0; E4gold - E4 = 0;
  T3tot = T3fft; coset sum gS = q^n - 1/(q-1) within 1e-3.
* P1a: |r_K| <= 0.8 at every fresh point, and |r_K| <= 0.5 at every fresh point with q >= 17.
* P1b: at the characteristic-3 points (9,5), (27,3) (and (9,6), (27,4) if run): r_K + x >= 1.8
  (the F_3 law would give 0.93 +- 0.4).
* P1c: sd_blk <= 0.35 at every fresh point (reported with each r_K).
PASS = gates, P1a, P1b, P1c on the points that ran; points not run are listed as not run.
