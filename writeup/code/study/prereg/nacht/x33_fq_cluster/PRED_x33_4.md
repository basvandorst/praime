# PRED_x33_4: no steady negative part of r_K for q >= 11, tested at one larger n

Written 2026-12-18 about 14:17 UTC, after cycles 2, 3, 3b failed. Fresh points, never computed: (11,6), (17,5),
(19,5). Run with fqi.c in this order, one process, nice 10, ulimit -v 700000, each under a timeout ending 14:40 UTC
(estimated 4, 2 and 5 minutes).

Statistic: phi = r_K/u with u = N I^2/HL4 (the Poisson variance of the pair counts in c units).
Known: q = 3: phi = -0.027 at every odd n = 5 .. 13 (post hoc description). Z (X34): -0.0138. The 17 values with
q >= 11 (n = 3 .. 5) have mean -0.0030, sd 0.0095; the 9 of them with n >= 4 have mean -0.0039, sd 0.0119.
q = 5, 7 are undecided (mean -0.005 +- 0.006) and are not tested here.

Prediction: the fields with q >= 11 have no steady negative part of the Z size at the next n either.
* P4a: the mean of phi over the fresh points that ran lies in [-0.010, +0.010].
* P4b: |r_K| <= 1.0 at each fresh point.
* gates: |gateK|, |gateH| < 1e-9, T3tot = T3fft, sumA - I^2 = 0.
PASS = gates, P4a and P4b, with at least two points run; fewer than two points: NOT RUN.

Power, stated before the run: with a scatter of 0.012 per point the mean of three has sd 0.007. A steady part of the
Z size (-0.0138) would fall outside the window in roughly 70 percent of cases; no steady part falls inside in
roughly 85 percent. A weak test; its use is to extend the q >= 11 sample to larger n.
