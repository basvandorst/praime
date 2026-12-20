# PRED_x31_2 (angle B, short-interval variance over Z) frozen before any run at n >= 1e9

Statistic on a window (A0, A0+W]: V/h = (1/(W h)) sum_n (psi(n+h) - psi(n) - h)^2, psi with all prime powers.
Derivation (checked on dev, N <= 4e8): V/h = mean(Lambda^2) + (2/(hW)) sum_{d<h} (h-d) R(d) - h, and with HL
R(d) = W S(d):
  EX(h) = Lbar + (2/h) sum_{d<h} (h-d) S(d) - h, Lbar = mean of log n on the window, S exact (2 C2 prod (p-1)/(p-2)),
  MS(h) = Lbar + 1 - log h - (gamma + log 2 pi)   (= log(N/h) - (gamma + log 2pi) for the window (0, N]).
Noise: sdG = sqrt(4h/(3W)) V/h (Gaussian sliding window). Dev (8 windows of 5e7, 4 of 1e8): z rms 0.4 to 0.96.
Dev at (0, 4e8]: V/h - EX = -0.005 -0.004 -0.004 -0.009 -0.007 -0.003 +0.002 at h = 50..4000.

Fresh data: windows A0 = 1e9, 2e9, 3e9, 1e10, 1e11, 1e12, W = 4e8 each, code vb.c (frozen), h list
50 100 200 500 1000 2000 4000 10000 30000 100000, D = 4096. Nothing at n > 4e8 was computed by X31 before.

Rules (verdict2.py, frozen):
* P2a: |V/h - EX| < 3 sdG for h in {50,...,4000} on all six windows (42 tests); PASS if at most 1 exceeds 3 sdG
  and none exceeds 4 sdG.
* P2b: |V/h - MS| < 3 sdG for h in {10000, 30000, 100000} (18 tests); same allowance.
* P2c (the constant, 2 percent): Khat = (gamma + log 2pi) - mean over the 6 windows and h in {200,...,4000} of
  (V/h - EX); PASS if |Khat - 2.41509| < 0.048.
* P2d (sharper): |mean (V/h - EX)| < 0.036 (3 x the expected pooled sd 0.012).
Overall PASS = all four. Third moment: printed, no verdict in this cycle.
