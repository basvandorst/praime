# CYCLES_x36 (agent X36, 2026-12-18, all times UTC). Hard stop 20:51.
* 18:52 start. Read x34 RESULTS/THEORY, x35 RESULTS, x33 RESULTS sections 0-2, x16 THEORY sections 2-3, PRED_x35_1.
## Cycle 1 (theory first)
* THEORY_x36.md written, PRED_x36_1.md + verdict1.py registered registered 2026-12-18 18:56:22 UTC. No data of its own; scored
  against the data of cycles 2 and 4.
## Cycle 2 (window test over Z)
Gates (19:01 - 19:07), before any shifted-window number:
* G1, y = 0, x = 2^18 (win36 262144 0 0, 39 s): sum E^2 1.023329242101e12 (stored 1.023329242101e12); 3|h part
  4.694395328922e11 (stored 4.694395328922e11); diag 4.5115515579e12 (stored 4.5115515579e12); n3 5.291047060823e11
  (stored 5.291047060823e11); sum S^2 w 7.904469600668e10 (stored 7.904469600667e10); sum L_2310^2 1.3416003148e11
  (X34 tr.c 1.3416003147932e11); sum L E 1.3326367001e11 (1.3326367000895e11).
* G2, random sieve z = 1061, seeds 1, 2, 3, x = 2^18: relative differences win36 - null35c: sum E^2 <= 1e-13, diag <= 1e-13,
  sum L_2^2 <= 4.2e-13, sum L_2 E <= 4.1e-13, sum L_2310^2 <= 1.6e-13, sum Q_2310^2 <= 2.7e-13. X35's eps_null carried
  over, not rerun.
* G3, x = 4096, W = 2310: bf36 y = 0 total -1.119906597637e8 = hl3 sumA -1.1199065976e8; OD = -3.450050159629e8 at
  y = 0, 4620, 131670, 263340; diagonal part 2.330143561992e8, 3.663246125414e8, 6.438304365153e8, 7.069593837183e8
  = win36 Hd, max relative cell difference 0.
* Origin value at x = 2^18 with my numbers: eps_R(0) = 1.201, eps_A(0) = 0.958 percent of D; X34's eps34.py prints 1.376
  (it uses X29's l-file, sum L^2 = 1.404e11 instead of 1.3416e11). X34 table for 2^15 .. 2^18: 2.349, 1.841, 1.531, 1.376.
* One bug before registration: my first gate script read the columns of win36 shifted by one; fixed (rd36.py).
  verdict2.py had two formatting errors, fixed on a synthetic copy of the origin window before freezing.
* Registered: registered 2026-12-18 19:07:49 UTC
* First data 19:07:49 (q2.sh, PID 429139, finished 19:08:46). Verdict 19:09:41 (verdict_x36_2.txt, frozen script, no rerun).
  PRIMARY (eps_R, near pooled 2^18 + 2^17, 6 windows, se x 1.25): near 0.333 +- 0.238, far 0.100 +- 0.086 -> ORIGIN.
  Near at 2^18 alone: 0.442 +- 0.345 -> UNDECIDED. COMPANION (rho = eps_A/eps_A(0)): near 0.273 +- 0.286, far
  0.131 +- 0.120 -> UNDECIDED. Middle (k 4..15): eps_R -0.007 +- 0.145. FAR against 0: +1.2 se; against the origin
  value: -12.8 se (eps_R), -7.2 se (eps_A). Scatter per window: 0.5 to 0.7 (eps_R), 0.6 to 0.9 (eps_A).
  My registered expectation ("stays", eps_near and eps_far in [0.7, 2.1]) FAILED.
## Cycle 3 (the coin at scale sqrt x)
* Gates 19:10 - 19:12: lambda on all n <= 2^20 through coin36's energy routine: T 5.476372e11, kappa 0.9961472042
  (x19 fftmu: 547637194712, 0.996147204). Null at x = 16384, c = 0.40, 300 permutations: 1.0213 +- 0.0336 (se 0.0019);
  clean lags 1.0264 +- 0.0387: 1 within its scatter, not within its se (small cells).
* Dry run seen before registration: x = 65536, c = 0.40: kappa_g 1.423 against null 1.00 +- 0.013 (20 permutations).
* Registered: registered 2026-12-18 19:12:54 UTC. q3.sh started 19:12:54, PID 429372.
* First data 19:12:54 (q3.sh, PID 429372, finished 19:22:34). Verdict 19:22:43: the frozen verdict3.py CRASHED
  (ZeroDivisionError: at c = 0.48 the band B4 holds no pairs, null sd = 0) after printing 2^20, c <= 0.45.
  BUG in the frozen script, found after data. verdict3_fix.py differs in one line (z = nan when sd = 0); the rule is
  untouched; output verdict_x36_3_fix.txt at 19:23:19.
  PRIMARY (all even lags): OTHER, excess at every c at both x: kappa_g = 1.540, 1.467, 1.449, 1.522, 1.622 (2^20) and
  1.667, 1.507, 1.454, 1.514, 1.605 (2^22) for c = 0.34 .. 0.48; null 1.000 +- 0.002 to 0.006; z = +108 to +397.
  The hypothesis under test (1 at 0.34, falling to 0.48, profile 1 - theta) FAILS as registered.
  SECONDARY (clean lags): OTHER: 1.093, 1.033, 0.992, 0.953, 0.969 (2^20; z +19.2, +7.9, -1.9, -10.0, -5.3) and
  1.136, 1.042, 0.996, 0.966, 0.974 (2^22; z +61, +21, -2.1, -15.3, -9.5).
## Cycle 4 (F_3[t], F_5[t])
* Gates 19:22 - 19:23: N = n: r_K -1.623090 at (3,9) (X33 -1.623090), +0.696790 at (5,6) (X33 +0.696790); 0.21 s and 0.10 s.
  Counts: q = 3: N = 10: 1960 x 3 = 5880; N = 11: sum 16104; q = 5, N = 7: 2232 x 5 = 11160; all equal to the exact
  numbers of irreducibles.
* Registered: registered 2026-12-18 19:23:52 UTC.
* First data 19:23:52 (q4.sh, PID 429957, finished 19:24:13). Verdict 19:24:14 (verdict_x36_4.txt): UNDECIDED.
  q = 3, n = 9: phi = 0.02849 (N = 9, gate), 0.01626 (N = 10, three identical intervals), 0.01186 +- 0.00632 (N = 11, 9
  intervals, three distinct values 0.0132, 0.0330, -0.0107), -0.00817 +- 0.00243 (N = 13, 81 intervals, sd 0.022).
  q = 5, n = 6: phi = -0.02045 (N = 6), -0.01671 (N = 7), +0.01738 +- 0.00482 (N = 8, 25 intervals). No verdict for q = 5.
## Cycle 2b (follow-up, my addition): registered registered 2026-12-18 19:19:00 UTC; q2b.sh started 19:25:39, PID 430671.
* Cycle 2b: first data 19:25:39 (q2b.sh, PID 430671, finished 19:28:12). Verdict 19:28:17 (verdict_x36_2b.txt): CONTINUOUS.
  rho_R = eps_R(y)/eps_R(0), mean over x = 2^16, 2^17, 2^18: y = x/8: 1.143 +- 0.044; x/4: 1.068 +- 0.104; x/2: 0.740 +- 0.052;
  (cycle 2 windows, same units) k = 1: 0.768 +- 0.342; k = 2: -0.093 +- 0.088; k = 3: 0.147 +- 0.175.
  In the absolute convention: 1.37 +- 0.22, 1.44 +- 0.29, 1.06 +- 0.11; 1.13 +- 0.62, -0.28 +- 0.14, -0.04 +- 0.42.
## Cycle 4b (extension to other n, my addition)
* Gates: N = n at (3,7): r_K -0.798008 (X33 -0.798008), phi 0.02253; (3,11): -2.144101 (X33 -2.144101), phi 0.02537, 14.0 s.
* Registered: registered 2026-12-18 19:25:39 UTC. q4b.sh started 19:28:13, PID 430799.
* Cycle 4b: first data 19:28:13 (q4b.sh, PID 430799, finished 19:31:40). Verdict 19:31:48 (verdict_x36_4b.txt): brief rule on
  pooled values UNDECIDED; my forecast FADE: FAIL (pooled R_1 = -0.44 +- 1.03, R_2 = -0.10 +- 0.30, R_4 = -0.04 +- 0.26).
  phi at N = n, n+1, n+2, n+4:  n = 5: 0.0230, -0.1211 +- 0.0479, -0.0301 +- 0.0178, +0.0108 +- 0.0114 (I = 38: this n wrecks the pool);
  n = 7: 0.0225, 0.0326, 0.0199 +- 0.0100, -0.0006 +- 0.0031;  n = 8: 0.0298, 0.0126 +- 0.0112, 0.0005 +- 0.0038, -0.0132 +- 0.0030;
  n = 10: 0.0116, 0.0094, -0.0045 +- 0.0070;  n = 11: 0.0254, 0.0073 +- 0.0035, 0.0007 +- 0.0035.
* Cycle 2c: registered 2026-12-18 19:29:30 UTC; first data 19:31:42 (q2c.sh, PID 431838, finished 19:32:30); verdict 19:32:33: NO DEFICIT, NO DRIFT: very far (k 1024..1087) eps_R -0.021 +- 0.089, eps_A -0.053 +- 0.125; difference to the far group -0.121 +- 0.124.
## Post hoc (not registered), 19:32 - 19:35
* HL cross term at W = 2310 by brute force (hl3y, ph_cross.txt): 2 HL[sum L Q]/W1 = 0.053, 0.027, -0.005 at x = 2048 (k = 0, 2, 32);
  0.033, 0.018, -0.002 at x = 4096.
* -HL[sum L^2]/W1 at the origin by brute force: 3.005, 2.921, 2.854, 2.835 at x = 2048, 4096, 8192, 16384 (closed form 2.845).
* Class and band split of origin minus far (posthoc_x36_2.txt). Independent sieve check of windows k = 1, 3, 100: identical.
* F_3 pooled without n = 5: 0.0236 +- 0.0033, 0.0156 +- 0.0045, 0.0057 +- 0.0045, -0.0073 +- 0.0037 at N - n = 0, 1, 2, 4.
* RESULTS_x36.md written 19:36. All six queues ended by themselves; no process of mine is running.
