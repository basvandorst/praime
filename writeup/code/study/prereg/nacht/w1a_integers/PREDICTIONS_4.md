# W1a, registration 4: the time structure of the class excess, zero-free for every lag (derived)

Registered before any lagged statistic was computed. Frozen with it: predict4.py, pred4.txt, sim2.c, sim2_600.txt.

## Derivation

Z_chi(u) = psi(e^u, chi) e^{-u/2} = -sum_rho e^{i gamma u}/rho + o(1). Its log-average autocovariance at lag h is
R_chi(h) = sum_rho e^{i gamma h}/|rho|^2 (GRH, simple zeros; cross terms average out). Contour integration of
xi'/xi(s,chi) x^s/(s(1-s)), x = e^h, between Re s = 2 and Re s = -1, with the functional equation on the left line (whose prime
sum vanishes because 1/(nx) < 1), gives the exact zero-free formula
  R_chi(h) = e^{-h/2} [ log(q/pi) + conj(L'/L(1,chi)) + e^h L'/L(1,chi) ] + G_a(h) - e^{-h/2} sum_{n < e^h} Lambda(n) chi(n) (1 - e^h/n),
  G_a(h) = (1/2pi) int Re digamma((1/2 + a + it)/2) cos(t h)/(1/4 + t^2) dt.
Checks built in: G_a(0) = digamma((1+a)/2) (Poisson kernel) to 6e-11, so R(0) = S for every character; for h < log 2 no prime
enters at all. Small-h limit: 2S - 2 Re R(h) ~ h [log(q/(2 pi h)) + 1 - gamma] (Brownian-like, with a log), against the Cramer
value ~ h log x.

## Statistic

SF(d, m) = log-average over checkpoints k (k + m <= 600, x = 1e6..1e12) of sum_{gcd(r,d)=1} (dev_r(k+m) - dev_r(k))^2,
dev_r = (Psi_r(x) - mean_r Psi_r(x)) / sqrt x (prime powers included). By Parseval its prediction is
SF_pred(d, m) = (1/phi) sum_{chi != chi0} (2 S(chi*) - 2 Re R_chi*(m h0)), h0 = ln 10/100 (pred4.txt, columns m = 0..150).

## Tolerance

Random-phase simulation (model zeros |gamma| <= 100, 40 draws, same estimator and checkpoints, sim2_600.txt): ratio
measured/model at lags m = 1, 2, 4, 8, 16, 30, 60, 100, 150 has mean 1.000 and relative sd s(d,m) = 0.002..0.02.

## Rules

* S1: |SF_meas/SF_pred - 1| <= 3 s(d,m) for >= 95 percent of the 58 x 9 = 522 cells.
* S1b (same, looser, in case the model sd is too small): |ratio - 1| <= 0.05 for >= 95 percent of cells.
* S2 (Cramer rejected at short lags): at m = 1, SF_meas < 0.5 * h0 * <ln x> * (1 - 1/phi) for every d (Cramer, normalised the
  same way, gives about h0 ln x (1 - 1/phi)).
* S3 (the prime term in R matters): at m = 60, 100, 150, the summed squared error over d of the full formula is below 1/4 of
  that of the formula with the prime sum dropped.
