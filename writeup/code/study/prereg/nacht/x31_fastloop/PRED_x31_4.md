# PRED_x31_4 (angle B, third moment of primes in short intervals) frozen before the new windows are computed

M3 = (1/W) sum_n (psi(n+h) - psi(n) - h)^3 (central, on the window). Derivation by the same expansion as V, with the
exact finite singular-series sums T(h) = sum_{0<d<h} (h-d) S(d) and U(h) = sum_{0<d1<d2<h} (h-d2) S3(0,d1,d2)
(s3sum.c, checked against brute force at h = 50):
   M3 = h L2 + 6 Lbar T + 6 U - 3 h^2 Lbar - 6 h T + 2 h^3,  Lbar = mean Lambda^2, L2 = mean log^2 n on the window.
No fitted constant. Dev (0, 4e8]: M3/h measured 118.86 96.94 76.19 55.78 39.89, predicted 119.32 97.78 77.34 55.12
40.84 at h = 50 100 200 500 1000 (skewness +0.338 .. +0.037). Noise sd = sqrt(20 h/W) Var^1.5 (Gaussian estimate;
dev z rms about 0.4, so it is generous).

Fresh data: vb.c on windows A0 = 5e9, 2e10, 5e10, 2e11, 5e11, 2e12, W = 4e8 (never computed; the six windows of
cycle 2 already hold third-moment sums on disk that I have not looked at; they are not used here).

Rules (verdict4.py):
* P4a: |M3/h - pred| < 3 sd at h = 50, 100, 200, 500, 1000 on all six windows (30 tests): PASS if at most one
  exceeds 3 sd and none exceeds 4 sd.
* P4b: mean over the six windows of (meas - pred)/pred within 2 percent at h = 50 and h = 100, within 4 percent at
  h = 200 (dev: -0.4, -0.9, -1.5 percent). PASS = all three.
Overall PASS = P4a and P4b. A Gaussian (zero skewness) null fails P4b by 100 percent.
