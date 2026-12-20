# RESULTS_x36: where does the residual eps live? (agent X36, 2026-12-18, all times UTC)

## Answer in short
* Over Z the energy deficit belongs to windows that sit at or near the origin, and it is a smooth function of y/x,
  not of the left end being exactly at 0 and not of theta = ln x / ln y. In units of the origin value (X34's
  convention, x = 2^16, 2^17, 2^18):
      y/x      1/8            1/4            1/2            1              2               3
      eps/eps0 1.14 +- 0.04   1.07 +- 0.10   0.74 +- 0.05   0.77 +- 0.34   -0.09 +- 0.09   0.15 +- 0.18
  and in percent of D at x = 2^18: k = 4..15: -0.01 +- 0.15; k = 64..128: 0.10 +- 0.09; k = 1024..1087: -0.02 +- 0.09
  (origin: 1.20). From y = 2x on the primes agree with the Hardy-Littlewood four-point value to 0.1 percent of D.
* Registered verdict of the window test (cycle 2, the brief's rule): ORIGIN, but narrowly (eps_near = 0.333 +- 0.238
  against the threshold 0.35); with the near group at 2^18 alone, and in my companion normalisation, UNDECIDED. The
  far group is not marginal: 12.8 se below the origin value, 1.2 se from zero.
* (O) as a mechanism ("the deficit drops as soon as the left end is not at 0") is refuted by the follow-up 2b: at
  y = x/8 and x/4 the deficit is intact. (P) in the form I registered (eps proportional to the pinned fraction
  theta) is refuted: it predicted 1.03 percent on the far windows and 0.0206 in F_3[t] at N = 13; measured
  0.10 +- 0.09 and -0.008 +- 0.002. (P) taken literally (one more fixed total) cannot give more than 1/N_1 = 0.004
  percent (derivation, THEORY_x36.md). My own registered expectation ("the residual does not care about the
  window") failed.
* F_3[t] (cycles 4, 4b): the deficit fades with N - n and does not vanish at N = n + 1: n = 9: phi = 0.0285, 0.0163,
  0.0119 +- 0.0063, -0.0082 +- 0.0024 at N = n, n+1, n+2, n+4. Registered verdict UNDECIDED (0.0163 lies between the
  two thresholds 0.0067 and 0.0174). The extension to n = 5, 7, 8, 10, 11 failed my registered forecast because
  n = 5 (38 irreducibles per interval) wrecks the pool; post hoc for n = 7..11: 0.0236 +- 0.0033, 0.0156 +- 0.0045,
  0.0057 +- 0.0045, and -0.0073 +- 0.0037 (n = 7, 8, 9) at N - n = 0, 1, 2, 4.
* The coin (cycle 3): the hypothesis under test fails as registered. On all even lags kappa_g = 1.45 to 1.67 at
  every c (null 1.000 +- 0.002 to 0.006): a large EXCESS, from pairs of products sharing a prime factor. On the lags
  where that cannot happen (my registered secondary) kappa_g/null goes 1.09/1.14, 1.03/1.04, 0.99/1.00, 0.95/0.97,
  0.97/0.97 for c = 0.34 .. 0.48 at x = 2^20/2^22: excess below c = 0.40, fair at 0.40, a deficit of 3 to 5 percent
  (z = -5 to -15) at c = 0.45, 0.48, with a flat profile in theta, not 1 - theta.
* What the four together say: neither (P) nor (O) as posed. The one description that fits Z and F_3[t] (post hoc,
  not derived, not tested): the deficit lives where the count of the window is pinned in absolute terms, i.e. where
  the Hardy-Littlewood variance of the count has not yet turned positive (Z: x(ln(y/x) - 1.415), formally zero at
  y = 4x; the data put the end of the deficit between y = x and y = 2x; F_q[t]: q^n (N - n - 1) = 0, N <= n + 1), and
  goes away as soon as the count fluctuates. That is "pinned total" with the
  absolute scale instead of the fraction theta, and it is still not a derivation: RESULT A says a pinned total alone
  is worth 1/N_1.
* Found on the way: the origin value itself is soft at these x. X34's 1.376 percent at x = 2^18 uses X29's l-file
  for the linear part; with the exact sum L^2 (X34's own tr.c number) the same convention gives 1.201, and with the
  realised diagonal 0.958.

## Cycle 1: theory first (registered 18:56:22, no data of its own)
Registered: THEORY_x36.md, PRED_x36_1.md, verdict1.py.
* Derived: with any finite number of species and fixed totals the second-order canonical correction of
  sum_h E^2 is -(Var_HL(N_1) - Var_can(N_1))/N_1^2 relative: at most 0.004 percent of D at x = 2^18, 0.05 percent in
  F_3[t] at n = 9 (RESULT A). To remove the fraction eps one must pin m = eps N_s/2 position-dependent modes: 917 at
  2^18, 264 at (3, 9) (RESULT B). Not derived: any number for a pinned family, or for (O).
* Registered forms and how they scored (verdict1.py, tolerance 0.35 percent / 0.0067 plus 2.58 se):
      quantity          measured             form P' (pinned fraction)     form O (zero off the origin)
      Z near (k 1..3)   0.333 +- 0.238       1.29: compatible (by 0.007)   compatible
      Z far (64..128)   0.100 +- 0.086       1.03: NOT compatible          compatible
      F_3, N = 10       0.0163 (se 0.0063*)  0.0268: compatible            compatible (only with the borrowed se;
                                                                           0.0163 itself is above 0.0067)
      F_3, N = 11       0.0119 +- 0.0063     0.0244: compatible            compatible
      F_3, N = 13       -0.0082 +- 0.0024    0.0206: NOT compatible        compatible
  (* the three intervals at N = 10 are identical; se borrowed from N = 11 as registered in cycle 4.)
  The scoring is weak where the errors are large. Sign at F_9: not measured here; X33's -0.005 +- 0.001 stands
  against the sign rule of (P).
* My registered expectations: Z "eps_near and eps_far both in [0.7, 2.1]": FAILED. F_3[t] "phi(10) within 35 percent of
  0.0268, not ORIGIN": the first half FAILED narrowly (0.0163 is 61 percent), the second half held.

## Cycle 2: window test over Z (registered 19:07:49, first data 19:07:49, verdict 19:09:41)
Statistic (PRED_x36_2.md): X34's decomposition at W = 2310 in the window (y_k, y_k + x], y_k = 2310 round(kx/2310);
reference HLQ_k = D_k + T3_k + T4 - HL[sum L^2]_k with D_k the measured diagonal, T3 with the offset in the lgamma
weight, T4 the stored exact four-point sum (independent of y), HL[sum L^2]_k = off-diagonal part (the same in every
aligned window, fixed at the origin by X34's closed form) + diagonal part with ln(y + n), exact. eps_R: theory terms
over X29's theoretical diagonal (X34's convention); eps_A: everything over the realised diagonal.
Rule: ORIGIN if eps_near <= 0.35 and 2.58 se below 1.4; PINNED TOTAL if eps_near >= 0.9 and eps_far lower by 2.58 se;
otherwise UNDECIDED; on eps_R, near = k 1..3 at 2^18 and 2^17 pooled, se x 1.25 for the overlap.
Data (percent of D_k, mean +- scatter/sqrt(n)):
      group                         n    eps_R             eps_A             scatter per window (R, A)
      origin 2^18 / 2^17 / 2^16     -    1.201 1.374 1.252  0.958 1.149 0.702
      near, 2^18 (k 1, 2, 3)        3    0.442 +- 0.345    0.370 +- 0.409    0.60, 0.71   (1.13, 0.07, 0.13)
      near, 2^17                    3    0.224 +- 0.224    0.184 +- 0.297    0.39, 0.51   (0.15, -0.12, 0.65)
      near, 2^16 (supplementary)    3    0.363 +- 0.604    0.186 +- 0.660    1.05, 1.14   (1.57, -0.31, -0.17)
      near pooled 2^18 + 2^17       6    0.333 +- 0.238    0.277 +- 0.287
      middle (k 4..15)              12   -0.007 +- 0.145   -0.012 +- 0.169   0.50, 0.59
      far (k 64..128)               65   0.100 +- 0.086    0.126 +- 0.115    0.70, 0.93
Verdict: PRIMARY ORIGIN (0.333 <= 0.35; 0.333 + 2.58 x 0.238 = 0.95 <= 1.4). Near at 2^18 alone: UNDECIDED. Companion
(rho = eps_A/eps_A(0): near 0.273 +- 0.286, far 0.131 +- 0.120): UNDECIDED. Far: +1.2 se from 0, -12.8 se (eps_R) and
-7.2 se (eps_A) from the origin value.
Class split, as registered (change against the origin window in percent of the class D_k): far: 3 not| h -0.39 +- 0.11,
3 | h -0.23 +- 0.13; middle -0.82 +- 0.19, -0.37 +- 0.20; near pooled -0.76 +- 0.31, -0.24 +- 0.32. Bands (far): -0.60 +- 0.16,
-0.63 +- 0.15, -0.23 +- 0.13, +0.21 +- 0.11.
Established: for y >= 4x the primes show no deficit against the four-point value at the 0.1 percent level, in
12 + 65 + 64 windows (k = 4..15, 64..128, and 1024..1087 from cycle 2c), and k = 2, 3 at three x agree with that; the primes scatter by 0.5 to 0.9 percent of D per window, a third to a half of X35's random sieves.
Not established: the value at k = 1 (three windows: 1.13, 0.15, 1.57 percent). The ORIGIN verdict rests on k = 2, 3.
Post hoc (posthoc2.py): what disappears between the origin and the 129 far and very far windows, in percent of the
origin diagonal of the class: 3 not| h 1.04 +- 0.21, 3 | h 0.71 +- 0.25, difference 0.33 +- 0.14 (2.3 se), ratio 1.46
(1.73 far, 1.32 very far, 2.19 middle); bands 1.46, 1.86, 0.62, -0.46 (+- 0.25). That leans to the primes' class
weight (X34: 1.63), away from X35's sieve effect (0.82), without settling it.

## Cycle 2b (my addition; registered 19:19:00, first data 19:25:39, verdict 19:28:17): CONTINUOUS
Windows with 0 < y < x, same code and reference; rho_R = eps_R(y)/eps_R(0), mean over x = 2^16, 2^17, 2^18.
Rule: LEFT END if rho(x/8) <= 0.25, CONTINUOUS if >= 0.65. Result: 1.143 +- 0.044 at x/8 (1.07, 1.14, 1.22), 1.068 +- 0.104
at x/4, 0.740 +- 0.052 at x/2. In the absolute convention 1.37 +- 0.22, 1.44 +- 0.29, 1.06 +- 0.11 (driven by x = 2^16, where
the origin value is 0.70). These windows share most of their sites with the origin window, so the small errors
are not independent evidence of a level; what they show is that moving the left end off 0 does nothing.

## Cycle 2c (my addition; registered 19:29:30, first data 19:31:42, verdict 19:32:33): NO DEFICIT, NO DRIFT
x = 2^18, k = 1024..1087 (y/x about 1000): eps_R = -0.021 +- 0.089, eps_A = -0.053 +- 0.125; difference to the far group
-0.12 +- 0.12. The reference does not drift with ln y. This is a consistency check on the primes, not a null control.

## Cycle 3: the coin at scale sqrt x (registered 19:12:54, first data 19:12:54, verdict 19:22:43 / 19:23:19)
Object: z-rough odd n <= x, z = x^c; g = 1[prime] - rho(cell), cell = (quarter-octave block of n) x (class mod 30);
kappa_g against 200 label permutations inside cells. Rule: COIN if fair at 0.34, z <= -2.58 at 0.48 and falling;
FAIR EVERYWHERE; otherwise OTHER.
      c       2^20: all lags   z      clean lags  z       2^22: all lags   z      clean lags  z
      0.34    1.540            +151   1.093       +19.2   1.667            +397   1.136       +61.3
      0.37    1.467            +142   1.033       +7.9    1.507            +279   1.042       +20.8
      0.40    1.449            +114   0.992       -1.9    1.454            +253   0.996       -2.1
      0.45    1.522            +121   0.953       -10.0   1.514            +253   0.966       -15.3
      0.48    1.622            +108   0.969       -5.3    1.605            +217   0.974       -9.5
(null means 0.9999 to 1.0009, sd 0.0017 to 0.0059.) Verdict PRIMARY: OTHER, excess at all five c at both x; profile
of the excess 1 : 0.93 : 0.77 : 0.52, not a deficit. SECONDARY (clean lags, 41 to 89 percent of the Poisson value):
OTHER: excess, excess, fair, deficit, deficit at both x; the deficit at c = 0.45 is flat in theta (-0.026, -0.041,
-0.039, -0.024 at 2^22).
Established: a fair coin with the right mean is the wrong baseline on all lags by 45 to 67 percent; on clean lags
the statistic crosses the null near c = 0.40 and is 3 to 5 percent below it at c = 0.45, 0.48, the same at both x.
Not established: that the clean-lag deficit is "placement of the coin". Clean lags still carry the four-point
structure of the primes above z (the analogue of T4), which no permutation null contains, and I cannot convert
3 to 5 percent of the Poisson value of g into percent of D.
BUG after data: the frozen verdict3.py crashed (division by a zero null sd in the empty band B4 at c = 0.48) after
printing 2^20, c <= 0.45. verdict3_fix.py changes that one line (z = nan); rule and data untouched.

## Cycle 4: F_3[t] and F_5[t] (registered 19:23:52, first data 19:23:52, verdict 19:24:14): UNDECIDED
Intervals f0 + {deg < n}, deg f0 = N; per interval base = I^2/q^n, HL4 scaled by I^4, T3 and the superposition term
c_K from the interval's own counts and pair excess; phi = -r_K HL4/(q^n I^2). All intervals instead of 64 random ones.
      q, n    N      intervals   I        phi                     r_K      c_K
      3, 9    9      1           2184     0.02849 (gate)          -1.623   8.430
      3, 9    10     3           1960     0.01626 (identical)     -1.150   7.107
      3, 9    11     9           1789.3   0.01186 +- 0.00632      -1.006   -5.827
      3, 9    13     81          1514.1   -0.00817 +- 0.00243     +0.940   -16.649
      5, 6    6      1           2580     -0.02045 (gate)         +0.697   9.556
      5, 6    7      5           2232     -0.01671 (identical)    +0.761   2.294
      5, 6    8      25          1950.0   +0.01738 +- 0.00482     -1.055   -3.850
Rule (q = 3): ORIGIN if phi(10) <= 0.0067; PINNED TOTAL if phi(10) >= 0.0174 and phi(13) lower by 2.58 se. phi(10) =
0.0163: UNDECIDED. q = 5: no verdict (no steady residual at the origin; the values change sign with N).
Cycle 4b (my addition; registered 19:25:39, first data 19:28:13, verdict 19:31:48): my forecast FADE FAILED, brief rule
on pooled values UNDECIDED (pooled phi/0.0268 at n+1: -0.44 +- 1.03).
      n      N = n      n + 1                n + 2                n + 4
      5      0.0230     -0.1211 +- 0.0479    -0.0301 +- 0.0178    +0.0108 +- 0.0114
      7      0.0225     0.0326               0.0199 +- 0.0100     -0.0006 +- 0.0031
      8      0.0298     0.0126 +- 0.0112     0.0005 +- 0.0038     -0.0132 +- 0.0030
      10     0.0116     0.0094               -0.0045 +- 0.0070    not run
      11     0.0254     0.0073 +- 0.0035     0.0007 +- 0.0035     not run
Post hoc, n = 7..11 (n = 5 dropped after seeing it; that is a selection): 0.0236 +- 0.0033, 0.0156 +- 0.0045,
0.0057 +- 0.0045, -0.0073 +- 0.0037: two thirds at N = n + 1, a quarter at n + 2, slightly negative at n + 4.
Established: in F_3[t], where no interval has a boundary error, the origin deficit is still partly there at
N = n + 1 and gone by N = n + 4. Not established: a law in N - n; the single-interval scatter is 0.02, as large as
the effect, and the points at N = n + 1 are one to three distinct numbers each.

## Gates (numbers in CYCLES_x36.md)
* Cycle 2: (1) origin window at 2^18 against X29/X34 files: sum E^2, its 3|h part, diagonal, n3, sum S^2 w, sum L^2,
  sum L E all equal to the printed digits; (2) X35's random sieve (z = 1061, seeds 1..3) through win36 against null35c:
  six quantities to 4e-13, so X35's eps_null = -0.022 +- 0.059 at 2^18 is carried over, NOT rerun; (3) HL[sum L^2] in
  shifted windows at x = 4096 against brute force: off-diagonal part identical in all aligned windows, diagonal part
  equal per cell to 13 digits; brute force at y = 0 equals hl3.
* Cycle 3: lambda on all n <= 2^20: kappa = 0.9961472042 (x19: 0.996147204), T equal; null at x = 16384: 1.021 +- 0.034
  (se 0.002): 1 within its scatter, not within its se (small cells); at the data x the null means are 1.0000 to 1.0009.
* Cycle 4: N = n reproduces X33's r_K at (3, 9), (5, 6), (3, 7), (3, 11) to six decimals; the interval counts sum to the
  exact number of irreducibles of degree N (5880, 16104, 11160).

## Post hoc checks (not registered)
* HL cross term 2 HL[sum L Q]/W1 at W = 2310 by brute force (hl3y): origin 0.053 (x = 2048), 0.033 (4096); k = 2: 0.027,
  0.018; k = 32: -0.005, -0.002. Smaller in shifted windows than at the origin and falling with x: setting it to zero
  is harmless.
* Closed form of HL[sum L^2] at the origin, -HL/W1 by brute force: 3.005, 2.921, 2.854, 2.835 at x = 2048 .. 16384;
  closed form 2.845. So the absolute level of eps carries about +-0.01 W1 (0.04 percent of D) from the closed form;
  differences between windows do not use it.
* Prime content of three shifted windows (k = 1, 3, 100) against an independent sieve: psi and counts identical.

## Not run, and limits
* No random control of the shifted-window pieces with logarithmic weights (T3 offset, diagonal part of the linear
  reference). Cycle 2c and the brute-force gate cover them only indirectly.
* X35's 1000-realisation null was not repeated through win36 (identity of the numbers on three seeds instead).
* x = 2^18 is the only x with middle and far groups. No theta bands in X34's convention off the origin (bands and
  classes only as differences to the origin window).
* 64 random f0 replaced by all intervals; N = n + 4 at n = 10, 11 not run; q = 5 has no verdict; F_9 not run.
* Cycle 3: rho from cell averages, not from Buchstab; no null that keeps the sieve by the primes above z.

## Protocol notes
* Seven PRED files (1, 2, 2b, 2c, 3, 4, 4b), each hashed with its frozen script and sources and made read-only before
  its first data. 2b, 2c, 4b are my own additions, written after earlier verdicts and saying what was known.
* Failed forecasts of mine: Z "stays" (cycle 1), F_3 "within 35 percent" (cycle 1, narrowly), FADE (4b). Held: cycle 3
  (the hypothesis under test fails, with an excess), 2b (CONTINUOUS), 2c.
* Bugs: (1) verdict3.py crash after data (above); (2) before registration: a column offset in my first gate script and
  two formatting errors in verdict2.py, fixed on a synthetic copy of the origin window; (3) design error in 4b:
  n = 5 should not have been pooled.
* Seen before registration: one dry run of cycle 3 at x = 65536 (kappa_g = 1.42), disclosed in PRED_x36_3.md.
* Deviations from the brief: aligned windows (shift < 1155); the decomposition taken as a difference to the origin
  window with X34's closed form only at the origin; two normalisations with the rule applied to X34's; near group
  pooled over 2^18 and 2^17; cell-average rho and a clean-lag secondary in cycle 3; all intervals in cycle 4; three
  extra registered cycles.
* Machine: one queue at a time (q2, q3, q4, q2b, q4b, q2c: PIDs 429139, 429372, 429957, 430671, 430799, 431838), all
  ended by themselves; ulimit -v 1500000, nice. One foreground wait was moved to the background by the harness
  (its output under /tmp; my code wrote nothing there). Nothing outside x36_distributie was written; X34's
  eps34.py and ana34 were run read-only with bytecode writing off. Directory size 1.5 MB.

## Files
THEORY_x36.md, PRED_x36_{1,2,2b,2c,3,4,4b}.md with .sha256, CYCLES_x36.md, verdict_x36_{1_Z,1_F3,2,2b,2c,3,3_fix,4,4b}.txt,
posthoc_x36_2.txt, ph_cross.txt, ph_closed.txt. Code: win36.c, bf36.c, rd36.py, coin36.c, fqw.c (from X33's fqj.c),
hl3y.c (hl3 with offset), verdict1.py .. verdict4b.py, verdict3_fix.py, posthoc2.py, q*.sh. Data d2_*, d2b_*, d2c_*,
d3_*, d4_*, d4b_*; gates g_*.
