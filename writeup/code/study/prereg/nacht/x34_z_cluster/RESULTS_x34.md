# RESULTS_x34: the missing negative term over Z (agent X34, 2026-12-18)

## Answer in short
* The hypothesis I was asked to examine first is refuted. The cross term 2 E[L Q] is not an O(x^2) term: in the HL
  ensemble it is +0.073, 0.041, 0.023, 0.013 W1 at x = 1024 .. 8192 (exact brute force, falls like 1/x), in truth
  |2 sum L_W Q_W| <= 0.008 W1 at 13 x for W = 2 .. 30030.
* The first-order number is larger than 3.3685 once the linear part is measured instead of modelled:
  K_first = (true - HL)[sum L_W^2]/W1 saturates from W = 210 on at 3.57 (bands 4.74, 4.16, 3.27, 2.20). So the
  overshoot is larger than thought, and the whole missing term sits in the bilinear part:
  r = (true - HL)[sum Q_W^2]/W1 = c - K_first, independent of W from 210 on.
* r is negative, is not a constant and is not a multiple of W1:
    - x: r = -0.33 (x = 3e4 .. 4e5), -0.61 (2^20 .. 2^24), -0.86 (2.4e7 .. 4.8e7), -0.94 (7e7, 1e8),
      -0.90 (1.3e8 .. 4.6e8);
    - theta (x >= 2^20): close to proportional to 1 - theta;
    - arithmetic weight: that of S(h), not S(h)^2. r is 2 to 3 times larger for 3 not| h than for 3 | h
      (two registered tests, both passed; S^2 rejected at a nominal 11 sigma).
* The simplest summary of all of it (post hoc, one parameter): the missing term is a fraction of the DIAGONAL term,
      sum_h E^2 = D (1 + T3 + T4 - eps) + K_first W1,   eps = 1.3 to 1.5 percent, K_first = 3.57,
  with eps nearly constant over four decades (1.39, 1.40, 1.49, 1.26 percent in the four x groups, 1.45 at the two
  fresh x of cycle 5) and the class weights of D. In W1 units this is r = -eps D/W1 = -0.0030 (ln x - 1)^2, which
  is what made c look like a drifting "constant".
* I have NO derivation of eps. The analytic constants I could derive (HL linear part, HL cross term) were checked by
  brute force and belong to the pieces that do not carry the missing term.

## Bookkeeping (exact) and the constants that were checked
f#_W(n) = (W/phi(W)) 1[(n,W)=1], phi_W = f - f#_W, L_W(h) = sum_n phi_W(n)[f#_W(n+h) + f#_W(n-h)], Q_W = E - L_W.
sum E^2 = sum L^2 + 2 sum L Q + sum Q^2, and with "HL" = the ensemble with exact singular series
  c = [sum E^2 - D(1+T3+T4)]/W1 = K_first(W) + (true - HL)[2 sum L Q]/W1 + r(W).
* HL[sum L_W^2], closed form (modes q | W, beta_q = log q - gamma - log 2 pi, theta profile from F(t) = t log t):
  -HL/W1 = 2.848, 3.205, 3.229, 3.082, 2.845, 2.562 for W = 2, 6, 30, 210, 2310, 30030. Brute force (hl3, O(x^3)):
  W = 2: -3.2628, -3.2689, -3.2707 at x = 1024, 2048, 4096 (limit -3.2761, units 2x^2); bands at x = 4096 agree with
  the closed form to 0.01 - 0.04 for W = 2, 6, 30; W = 210 total 3.0836 at x = 8192 against 3.0821.
* true sum L_W^2/W1 (FFT on the primes): 0.044, 0.125, 0.250, 0.471, 0.710, 0.990. Its growth with W cancels the
  fall of the HL value: K_first = 2.89, 3.33, 3.48, 3.55, 3.55, 3.55 (7 x in 2^20 .. 2^23); 16 x at W = 2310: 3.57.
* r(W) = c - K_first(W) = +0.06, -0.37, -0.52, -0.60, -0.60, -0.60 for the same W.
Ruled out by order of magnitude (THEORY_x34.md): products of pair excesses O(x log^2 x), zero-counting constants
O(x^1.5 log x), the constraint on sum_h Q(h) (relative 1/x). A prime-square bias of order sqrt(x) in E(h) would be
an O(x^2) term, but it is absent for Lambda with prime powers (argument only, not computed: the pair sums are
pinned on every major arc and the bias function lies in their span).

## Predicted versus measured (X29 convention, W = 2310)
"line" = K_first + A + B ln x per band, frozen at 13:15 from the 16 development x; total c = 3.980 - 0.0677 ln x.
group (n x)            ln x   quantity      B1     B2     B3     B4    total
first-order theory as given                4.54   3.89   2.96   1.72   3.3685
K_first measured (16 x)                    4.74   4.16   3.27   2.20   3.571
2^20 .. 2^24 (9)       15.25  c measured   3.85   3.35   2.75   1.95   2.96
                              r measured  -0.89  -0.79  -0.54  -0.26  -0.61
                              c line       3.85   3.35   2.73   1.93   2.95    (fitted on this group and the next)
1.3e8 .. 4.6e8 (7)     19.19  c measured   3.32   3.14   2.43   1.84   2.67
                              r measured  -1.42  -1.05  -0.83  -0.36  -0.90
                              c line       3.32   3.14   2.45   1.87   2.68    (fitted)
2.4e7 .. 4.8e7 (3)     17.34  c measured   3.44   3.05   2.61   1.97   2.75    out of sample (cycle 2)
                              c line       3.57   3.24   2.58   1.90   2.81
                              r measured  -1.36  -1.14  -0.67  -0.32  -0.86
7e7, 1e8 (2)           18.24  c measured   3.22   3.17   2.49   1.83   2.665   out of sample (cycle 5)
                              c line       3.45   3.19   2.52   1.88   2.745
                              r measured  -1.58  -1.00  -0.78  -0.43  -0.935   (line -0.83, constant eps -0.89)
3.3e4 .. 3.7e5 (8)     11.61  c measured   4.21   3.73   3.00   2.19   3.26    out of sample (cycle 2)
                              c line       4.33   3.55   2.99   1.99   3.19
                              r measured  -0.63  -0.49  -0.38  -0.17  -0.41    (W = 2310; with W = 210: -0.33)
Out of sample the line reproduces the total to 0.05 - 0.08 (from above at both groups beyond 2e7) and the bands to
0.25. eps = -r W1/D in percent by band: 2.00, 1.79, 1.22, 0.60 (2^20 .. 2^24); 2.32, 1.94, 1.15, 0.57
(2.4e7 .. 4.8e7); 1.95, 1.45, 1.14, 0.52 (1.3e8 .. 4.6e8): roughly 2.1 (1 - theta) percent in every group.
Class weights (exact T4, absolute units): r by class none, 5|h, 3|h, 15|h relative to r_tot = 1.99, 1.54, 0.61, 0.50
(4e4 .. 4.5e5) and 1.73, 1.19, 0.82, 0.49 (6e5, 8.5e5); weight S gives 1.63, 1.22, 0.81, 0.61, weight S^2 gives 1.

## Cycles (all times UTC, 2026-12-18; registered = PRED file hashed and made read-only)
nr  registered  verdict   content and result
0   -           13:15     development: brute force x <= 8192, 16 development x. Not a test.
1   13:18:03    13:21:39  FAIL. P1a HL cross term at x = 8192: PASS. P1b true cross term at 6 fresh x: PASS.
                          P1c absolute K_first levels at 6 fresh x: FAIL (3.65 outside [3.48, 3.63]).
2   13:27:17    13:37:15  FAIL. P2a form of r(x) at 8 small x with exact T4: FAIL (I chose A + B/ln x; the line fits,
                          SSE 0.030 against 0.124). P2b r at 2.4e7 .. 4.8e7: PASS (-0.861 in [-0.90, -0.66]).
                          P2c shape a(1 - theta) at small x: FAIL (the band theta > 1/2 is empty near x = 1e5).
3   13:42:03    13:46:53  PASS. r(3 not| h) - r(3|h) <= -0.125 at 8 fresh x: -0.357 +- 0.031.
4   13:48:13    14:00:42  PASS. Same at x = 600000, 850000: difference -0.381, ratio 0.461, r_tot -0.453, all in window.
5   13:55:19    14:16:23  PASS. c(x) line at x = 7e7, 1e8: total 2.665 against 2.745 (window 0.125), bands within
                          0.24 (window 0.30), r_tot -0.935 in [-0.96, -0.70].
6   14:02:50    14:16:24  PASS. eps stays in [1.18, 1.58] percent on the same two x: 1.448. Registered while the
                          data were being generated and unopened; not independent of cycle 5.
Count: 6 registered predictions on 5 independent data sets: 4 PASS (3, 4, 5, 6), 2 FAIL (1, 2). Of the six
sub-predictions inside the two failed cycles, three passed.

## Rigorous, numerically exact, heuristic
Rigorous (identities, no hypothesis): the decomposition E = L_W + Q_W and c = K_first + cross + r. The HL values of
sum L_W^2 and of the cross term are finite sums; the closed form for the first is a limit statement that I checked
by brute force and did not prove with an error term.
Numerically exact (arithmetic on the primes only; gate: sum E^2 at x = 2^22 identical to X29's): true sum L_W^2,
true cross term, true diagonal per class, c_raw, r, and T3/T4 in exact mode for x <= 8.5e5.
Heuristic or unproved:
* the "HL value" itself (four-point Hardy-Littlewood with exact singular series, used for T3 and T4);
* T4 by Monte Carlo above 2^20 (X29's engine);
* the form of r(x). Neighbouring x share their primes, so the 29 points are not independent. Three descriptions fit
  about equally: the line 0.41 - 0.068 ln x (2 parameters, rms 0.06; too high by 0.05 - 0.10 at both fresh groups
  beyond 2e7), eps constant (1 parameter, rms 0.08; eps falls from 1.40 to 1.26 percent at the top), and two
  plateaus (-0.60 up to 1.2e7, -0.90 from 2.4e7). Sign, size and growth over four decades are solid; the form is not;
* the reading "fraction of D" is post hoc (found at 14:01 after cycles 3 and 4) and has had one weak registered
  replication only (cycle 6);
* the mechanism. The shape (weight of the white diagonal term D, profile 1 - theta, constant fraction) is what the
  removal of a pinned subspace from the diagonal noise would look like, in the same way as K_first is the removal
  of the pinned linear statistics. I could not turn that into a number; it is a guess, not a result.

## What it means for c(x)
* c is not a constant, and "c W1" is the wrong shape for the non-linear part, which has the x-dependence and the
  arithmetic weight of D. The decomposition that the data support is
      sum_h E^2 = D (1 + T3 + T4 - eps) + K_first W1,
  so c(x) = K_first - eps D/W1 = 3.57 - 0.0030 (ln x - 1)^2 with eps = 1.38 percent; or, as a fitted line,
  c(x) = 3.98 - 0.068 ln x. At 2^21 and 2e8 the line gives 2.99 and 2.69, constant eps 3.02 and 2.59 (measured 3.00
  and 2.71).
* In kappa: kappa_true - kappa_HL = K_first W1/D - eps. The first term falls like 1/ln^2 x; the second does not if
  eps is constant. The HL four-point value would then be off by a constant 0.014 in kappa, and c changes sign.
* Extrapolation: line: c = 2.4 (1e10), 2.1 (1e12), 1.6 (1e15), zero near ln x = 59. Constant eps: 2.1 (1e10),
  1.4 (1e12), zero near x = 3e15. A saturating 1/ln x form would give c -> 1.7 .. 2.3; the small-x data (cycle 2)
  speak against it. None of this deserves trust more than a decade or two beyond 4.6e8.
* The band profile flattens with x because the term is strongest at small theta: 3.85, 3.35, 2.75, 1.95 at
  2^20 .. 2^24, 3.32, 3.14, 2.43, 1.84 at 1.3e8 .. 4.6e8.
* Practical consequence: fit eps (in units of D, by band) and K_first (in units of W1) separately. A single c, or
  band constants times W1, will keep failing out of range, and a split by 3 | h shows a spurious "c" difference
  (3.12 against 3.36 near x = 2e5).

## Protocol notes
* Six PRED files (PRED_x34_1 .. 6, each with a sha256 file, read-only). All cycles, including the two failures, are
  in CYCLES_x34.md unedited. No reruns.
* Normalisation: cycles 1, 2, 5, 6 use X29's convention (data rescaled by the diagonal ratio), cycles 3 and 4
  absolute units. The two differ by up to 0.15 in c below x = 1e5 and by less than 0.04 above 2^20; the drift is
  there in both (slope -0.064 and -0.075 on 27 x).
* Below x = 1e5 the sieve level matters: r(210) and r(2310) differ by up to 0.17 there (the closed form for
  W = 2310 is an x -> infinity value). Cycle 2 was registered and judged on r(210).
* One slip: early on I ran x29_cbands/cal2.py in place; it tried to write cal2_out.json there and failed with
  PermissionError, so nothing was written. After that I only imported ana29.py read-only (its cached .pyc there
  predates my session). Nothing else outside my folder was touched; x33_fq_cluster: a directory listing only.
* Long waits were moved to the background by the harness, which keeps their output under /tmp; my code wrote
  nothing there. No tool call was denied. One heavy process at a time, nice 10, ulimit as prescribed (700000;
  1300000 for hl29 and hl29c). Monitor tool not used. Disk use 1.2 MB.
* While assembling this file a faulty assertion made me delete my two draft fragments; the file was rewritten from
  the same numbers (verdict files and CYCLES_x34.md are the record).

## Files (all in /home/bas/tien-experimenten/nacht/x34_z_cluster)
THEORY_x34.md (bookkeeping, closed form, what is ruled out; written 13:32, before cycles 3 - 6),
CYCLES_x34.md, PRED_x34_1..6.md with .sha256, verdict_x34_1..6.txt, verdict1..6.py;
hl3.c / hl3c.c (brute-force HL sums, by class), tr.c / tr2.c (true L_W, cross term, classes), hl29c.c (X29's hl29
with class accumulators), hlprof.py (closed form), ana34.py, abs34.py, final34.py, eps34.py, classfit.py;
data in hl/, trd/, c2/, c3/, c4/, c5/.
