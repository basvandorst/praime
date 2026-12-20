# PRED_x36_2b (agent X36). Follow-up to cycle 2, my own addition: where between y = 0 and y = x does eps go?
Written after the verdict of cycle 2 (known: eps_R = 1.20, 1.37, 1.25 at the origin for x = 2^18, 2^17, 2^16; in units
of the origin value k = 1: 0.77 +- 0.34, k = 2: -0.09 +- 0.09, k = 3: 0.15 +- 0.18; far 0.10 +- 0.09 percent of D) and
before any number from a window with 0 < y < x exists.

## Why
Cycle 2 says the deficit is gone for y >= 2x. Both readings I was given put the change at y = 0+ ((O): "as soon as
the left end is not at 0") or at y >> x ((P): theta = ln x / ln y). A third possibility is a smooth dependence on y/x
(the window [y, y + x] shares the fraction 1 - y/x of its sites with the origin window). Windows with a small offset
separate these: (O) in X35's form (boundary errors of the moduli d < y no longer cancel) says the deficit is mostly
gone at y = x/8; (P) and plain continuity say it is nearly intact there.

## Data (q2b.sh, no reruns): y = 2310 round(x/(8, 4, 2) / 2310) for x = 2^16, 2^17, 2^18; same code (win36, YABS), same
statistic and reference as cycle 2 (PRED_x36_2), origin window and constants from the cycle 2 files.
rho_R(y) = eps_R(y)/eps_R(0) per x, mean over the three x, se = scatter/sqrt(3). These windows overlap the origin
window, so rho is correlated with 1 by construction; that is the point of the test.

## Rule (verdict2b.py, frozen): on rho_R at y = x/8:
LEFT END if rho <= 0.25; CONTINUOUS in y/x if rho >= 0.65; otherwise IN BETWEEN.
Reported: the curve rho at y/x = 1/8, 1/4, 1/2, 1, 2, 3 in both conventions.

## Expectation: CONTINUOUS, rho(x/8) >= 0.65, and a decline through y = x/2 (0.3 to 0.8) to k = 1.
Noise: one window scatters by 0.5 to 0.7 percent of D between independent windows (cycle 2); for windows that
share 7/8 of the origin window I expect about a third of that, i.e. +-0.2 in rho per x, +-0.12 for the mean.
