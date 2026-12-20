# CYCLES_x35 (agent X35, null control of the sum_h E^2 pipeline). All times UTC, 2026-12-18.

## Cycle 0 (gates and development, not registered) 16:56 - 17:07
* 16:56 - 17:00 read RESULTS_x34.md, THEORY_x34.md, CYCLES_x34.md, hl29.c, energy5.c, ana29.py, ana34.py, eps34.py.
* 17:00 hl29z.c = hl29.c with all prime products cut at z (env ZT; unset = original code path). null35.c = energy5.c
  with the random sieve instead of the primes, S_z instead of S, plus the W = 2 linear part L_2 and its exact control
  value HL[sum L_2^2] (two-point sums, prefix sums). gate35.c = independent brute force (direct O(x^2) sums, own S_z).
* 17:01 Gate A (full enumeration of all residue choices, exact):
    x = 1024, z = 7 (105 choices):  brute mean sum E^2 = 127639.3907335, hl29z D+T3+T4 = 127639.3907295; per band equal.
    x = 1024, z = 11 (1155):        432769.9599535 against 432769.9599541.
    x = 2048, z = 13 (15015):       2348805.828603 against 2348805.828605.
    mean diagonal = w^2 sum S_z (x-h) to 12 digits. Mean of sum L_2^2 = HL[sum L_2^2]: 442467.0176794 against
    442467.017678744 (x = 2048, z = 13), per band equal.
* 17:01 Gate B (FFT path against direct sums, single residue choices): sum E^2 identical to 12 digits.
* 17:02 Gate C (full product, the real primes): hl29z with ZT unset: exact mode at x = 32768 byte-identical to X34's
  c2/hl32768.txt; MC mode at x = 2^20, K = 2048, seed 51502: d4cf_est -8.606413867723e13 against X29's
  -8.606413867706e13 (2e-12 relative: compiler flags; X34's binary gives output byte-identical to mine).
* 17:03 Gate D (random residues, tiny x): x = 4096, z = 31, 4000 realisations, direct sums: mean sum E^2 - prediction
  = +0.029 +- 0.041 percent of D. x = 4096, z = 101, 3000 realisations: -0.17 +- 0.14 percent of D without linear
  subtraction; single-realisation sd 7.7 percent of D, of which the linear part L_2 carries most (sd of sum L_2^2 6.3
  percent of D; sd of sum E^2 - sum L_2^2 2.8 percent). Hence the registered statistic subtracts L_2 with its exact
  control value.
* 17:06 Dry run of verdict1.py on gate data (x = 4096, z = 101, 2000 realisations through null35):
  eps_null = +0.077 +- 0.062 percent, c_null = -0.021 +- 0.027, K_first_null(W=2) = -0.009 +- 0.023.
* Timing: null35 0.9 s at 2^22; hl29z MC 12.5 s at 2^22 (K = 2048); exact about 45 s at 2^18.
* Slips: one gate35 run (x = 8192, z = 157) crashed (array of 32 primes too small); not used. `grep` and
  /usr/bin/time fail under ulimit -v 700000 (wrapper needs address space); bash `time` used instead.

## Cycle 1: PRED_x35_1 registered 17:07:01 (sha256 of PRED, verdict1.py, q1.sh, null35.c, hl29z.c, gate35.c; read-only)
q1.sh started 17:07:01 (PID in pid_q1.txt).
* 17:14:18 interim look (allowed by the frozen script, no decision taken): exact regime complete, pooled
  eps_null = -0.008 +- 0.035 percent, c_null = -0.037 +- 0.039.

## Cycle 2: PRED_x35_2 registered 17:14:59 (sha256 of PRED, verdict2a.py, verdict2.py, q2.sh, null35b.c; read-only)
Registered while cycle 1's MC regime was still running; no hybrid number at x >= 2^18 existed. Dry runs of both
analysis scripts on tiny data only (x = 4096: z0 = 7, 13 with z = 101; z0 = 7 unthinned).
* 17:15:56 unregistered, deterministic (engine files only, no control data): the four-point sum at the same x with
  the product cut at z_main against the full product (X29's cal/hlex files):
    x = 2^17: d4(z = 719) - d4(full) = +1.754e11 = +17.6 percent of the primes' D (D = 9.960e11),
    x = 2^18: d4(z = 1061) - d4(full) = +7.487e11 = +16.6 percent of the primes' D (D = 4.512e12) = +4.7 W1.
  The primes between x^0.56 and x carry -17 percent of D in T4 (the long-range, linear-statistics part).
* 17:16:50 / 17:17:47 gate for the closed form of hybrid A (bern_gate.c, direct sums with real Bernoulli thinning,
  x = 1024): z0 = 7, q = 0.5, 20000 thinnings: +1.25 se; z0 = 13, q = 0.3, 20000: +1.56 se; z0 = 7, q = 0.5,
  300000 thinnings: simulated 3.30996e7 +- 3.7e4 against closed form 3.31149e7 (-0.41 se). The first two were both
  high, so I ran the third with 15 times the sample before trusting the formula; all three are reported.
* 17:20:36 slip found in the design of cycle 1: the realisations at different x use the same seeds 1..n, and the
  random stream assigns residues in order of the primes, so realisation s at x and at 2x share the residues of all
  common primes (nested, like the primes themselves). The registered pooled sd assumes independence across x. The
  frozen rule is applied as registered; corr1.py adds the pooled sd with the measured covariance (same-seed
  correlation of eps_null: 0.20 - 0.27 for a factor 2 in x, 0.08 - 0.10 for a factor 4, 0.02 for a factor 8).
* 17:24 - 17:26 dry runs for cycle 3 at tiny x (x = 4096 and 2048), seen before PRED_x35_3 and stated in it.

## Cycle 3: PRED_x35_3 registered 17:26:08 (sha256 of PRED, ana3.py, ana3b.py, q3.sh, hl3z.c; read-only)
Deterministic: z-dependence of the HL reference (T4, HL[sum L_W^2], HL[sum Q_W^2]) between z_main and the full product.

## Cycle 1 verdict 17:29:35 (verdict1.py as frozen; verdict_x35_1.txt) -> UNBIASED in both regimes
Data 17:07:01 - 17:29:17 (c1/q1.log). q1.sh was stopped by PID at 17:29:35 after its core part; the optional
extensions (small z, 2^23) were moved behind cycles 2 and 3 (q1x.sh, same commands).
* EXACT regime (x = 2^17, 2^18, 2^19; 1000 realisations each; exact T4):
    per x: eps_null = -0.010 +- 0.064, -0.022 +- 0.059, +0.010 +- 0.056 percent of D;
           c_null = +0.016 +- 0.064, +0.006 +- 0.070, -0.134 +- 0.069; K_first_null(W=2) = +0.013, -0.002, -0.131.
    pooled eps_null = -0.0075 +- 0.0345 percent (-0.22 sd), c_null = -0.037 +- 0.039 -> UNBIASED.
* MC regime (x = 2^20: 1000 realisations, 2^22: 600; T4 = mean of 8 GREG runs, K = 2048):
    per x: eps_null = +0.005 +- 0.055 (engine 0.018), +0.076 +- 0.066 (engine 0.031);
           c_null = -0.085 +- 0.074, -0.075 +- 0.122.
    pooled eps_null = +0.041 +- 0.047 percent (0.88 sd), c_null = -0.080 +- 0.072 -> UNBIASED.
* P2 (engine only): MC - exact T4 at x = 2^18, z = 1061, 8 runs: +0.004 +- 0.026 percent of D (bands +0.026 +- 0.051,
  +0.081 +- 0.081, -0.068 +- 0.028, -0.018 +- 0.030) -> PASS. B3 alone is 2.4 se from zero.
* Corrected errors (corr1.py, bands1.py; covariance of shared seeds across x included; not part of the frozen rule):
    EXACT eps_null -0.007 +- 0.041, c_null -0.037 +- 0.046, K_first_null -0.040 +- 0.039;
    MC    eps_null +0.041 +- 0.048, c_null -0.080 +- 0.076, K_first_null -0.059 +- 0.062. Verdicts unchanged.
  Bands (eps_null, percent of the band's D): EXACT +0.019 +- 0.044, +0.011 +- 0.041, -0.002 +- 0.046, -0.057 +- 0.056;
  MC +0.142 +- 0.069, +0.065 +- 0.061, +0.004 +- 0.071, -0.040 +- 0.066 (B1 of the MC regime is 2.1 sd; one of ten).
* Secondary: eps in X29's ratio convention differs from the absolute one by at most 0.008; eps without the linear
  subtraction: EXACT +0.095 +- 0.116, MC +0.176 +- 0.150 (three times noisier, consistent with zero); true cross
  term 2 sum L_2 Q_2/W1 between -0.0006 and +0.0004 at every x.
* Not registered, seen in the data: one realisation scatters by 1.6 - 2.0 percent of D in eps_null (2.0 - 2.3 W1 in
  c_null), skew -1.0 to -1.2, median +0.25 to +0.33 percent; 20 - 25 percent of the realisations have eps >= 1.4
  percent at a given x.

## Cycle 2 running (q2.sh started 17:29:35 inside q_all.sh)
* 17:30 - 17:33 interim looks at hybrid A, x = 2^18 and 2^20 (posthoc2.py, not registered): the pinned sieve is at the
  bottom of its translate distribution for u between 3.6 and 4.2 (sum (E - L_2)^2: pinned/mean 0.833, rank 0 of 200 at
  2^18/z0 = 31; 0.900, rank 0 of 200 at 2^20/47; 0.941, rank 9 at 2^20/31; 0.871, rank 9 at 2^18/19) and far above it
  for u <= 3.25 (1.49, 1.69, 1.41 at 2^18/z0 = 47, 61, 101). The linear part sum L_2^2 of the pinned sieve is about
  half the translate mean for u >= 4.7 (0.56, 0.51, 0.54) and many times the mean for u <= 4.0 (density mismatch).

## Cycle 4: PRED_x35_4 registered 17:33:45 (sha256 of PRED, verdict4.py, q4.sh; read-only)
A fresh test of that observation on z0 not yet run (and on 2^22, of which no hybrid number had been seen).
* 17:34:01 queue re-chained: q_all.sh stopped by PID (its child q2.sh left running), chain2.sh waits for q2.sh and
  then runs q3.sh, q4.sh, q1x.sh in that order.

## Cycle 5: PRED_x35_5 registered 17:36:32 (sha256 of PRED, verdict5.py, q5.sh, null35c.c; read-only)
The same origin-against-translates comparison at X34's level W = 210, 2310 (null35c.c, gated against direct sums).
* 17:36:50 queue re-chained again: chain2.sh stopped by PID before it had started anything; chain3.sh waits for
  q2.sh and then runs q5.sh, q3.sh, q4.sh; the optional extensions of cycle 1 (q1x.sh) only if that is done before
  18:06.
* 17:37 - 17:39 interim looks at hybrid A, x = 2^22 (cycle 2 data; the 2^22/47 case also counts in P4a):
  z0 = 13 (u = 5.95): sum (E - L_2)^2 pinned/mean 0.766, rank 4 of 120; z0 = 31 (u = 4.44): 0.892, rank 0 of 114;
  z0 = 47 (u = 3.96): 1.269, rank 120 of 120, an EXCESS, with sum L_2^2 at 62 times the translate mean. So u is not
  the right variable: the excess sets in where the density mismatch of the pinned sieve (here -1.7e-4) times x is
  large, and P4a has its first failing case before q4 has started.

## Cycle 2, hybrid A verdict 17:40:41 (verdict2a.py as frozen; verdict_x35_2a.txt) -> NOT FROM SMALL PRIMES
Data 17:29:35 - 17:40:40. eps_hyb in percent of the hybrid's D (registered statistic, G = sum E^2 - sum L_2^2):
* the seven cases with u >= 4: 2^18: +0.0007 (z0 = 13), +0.0073 (19); 2^20: -0.0001 (13), +0.0007 (19), +0.0064 (31);
  2^22: +0.0001 (13), +0.0036 (31). Max 0.0073 percent, against 1.4 percent for the primes: rule satisfied, as
  predicted (I had expected < 0.2 percent).
* u < 4, reported as registered: 2^18: +0.056 (z0 = 31), -0.52 (47), -1.26 (61), -1.44 (101); 2^20: +0.043 (47),
  -0.71 (61), -8.7 (101); 2^22: -0.045 (47), -4.8 (101). Negative = energy EXCESS, growing with z0, as predicted;
  but two cases just below u = 4 (2^18/31, 2^20/47) are positive, which I had not predicted.
* Position of the pinned sieve among its translates (table_x35_2a.txt, post hoc): bilinear energy sum (E - L_2)^2
  pinned/mean 0.77 - 0.94 with rank 0 of 200, 0 of 200, 0 of 120 at 2^18/31, 2^20/47, 2^22/31 and ranks 4 - 9 in
  three more cases; 1.3 - 5.8 (above every translate) at 2^18/47, 61, 101, 2^20/61, 101, 2^22/47, 101.
  Linear energy sum L_2^2 pinned/mean: 0.49 - 0.56 where the density mismatch is negligible (2^18/13, 2^20/13, 19,
  2^22/13), 0.93 - 0.95 at 2^18/19 and 2^22/31, then 3 to 700.

## Cycle 2, hybrid B verdict 17:45:56 (verdict2.py as frozen; verdict_x35_2b.txt) -> NO-EFFECT
x = 2^20, z0 = 31 pinned (a_l = 0), random residues for 31 < l <= 2351; 600 pinned realisations against 30 fixed
random residue sets for l <= 31 with 40 realisations each. Total: eps pinned +0.047 +- 0.070, translates
-0.010 +- 0.041 (between-translate sd 0), Delta eps = +0.057 +- 0.081 percent of D (0.70 sd) -> NO-EFFECT.
Bands Delta: +0.124 +- 0.084, +0.058 +- 0.084, +0.038 +- 0.097, +0.012 +- 0.114. c: -0.106 +- 0.124; K_first(2):
-0.083 +- 0.106 (W1).

## Cycle 6: PRED_x35_6 registered 17:48:56 (sha256 of PRED, verdict6.py, q6.sh, hl29zl.c, null35b.c; read-only)
Idea (17:45): X34's residual has exactly the weight and the profile of the diagonal term D (S(h)(x-h)), and the
pieces that carry log weights (D, T3) are the ones my constant-weight control did not touch. Control with
logarithmic weights and 1/log n density: random sieve to z0 = 31, thinned with q(n) = w0/log(n+2).
Gates before registration (gt6/): engine constant path byte-identical; lgamma three-point term against a direct
triple sum over odd p at x = 1024: 4.276688e6 against 4.275773e6 (2e-4, the all-integers approximation of the log
sum, ~1/x); x = 1024, z0 = 7, 20000 realisations through verdict6.run: eps = +0.060 +- 0.073 percent of D, without
the L_2 subtraction +0.085 +- 0.296, sum L_2^2 against its expectation -0.02 +- 0.26 percent of D.
The 20000 tiny runs (22 s) overlapped with q5.
* 17:49:09 queue re-chained: chain3.sh stopped by PID (q5.sh keeps running); chain4.sh waits for q5.sh and then runs
  q6.sh, q3.sh, q4.sh. The optional extensions of cycle 1 (q1x.sh: small z at 2^18/2^22, x = 2^23) are dropped.

## Cycle 5 interim (17:49 - 17:50, looks at the running queue) and PRED_x35_5b
P5 is failing: at W = 210 and 2310 the pinned sieve is below every translate in all eight cases seen, with a ratio
pinned/mean of 0.81 - 0.88 for sum (E - L_2310)^2, also for z0 = 47, 61, 101 at 2^18 where the W = 2 statistic shows
an excess (the excess was the linear modes, as feared; the deficit is underneath). posthoc5.py gives the deficit in
percent of the sieve's D: 2^18: +0.026, +0.104, +0.364, +0.621, +0.900 (z0 = 19, 31, 47, 61, 101; translate sd 0.010 to
0.143); 2^20: +0.042, +0.093, +0.169 (31, 41, 47).
PRED_x35_5b registered for the four cases not yet seen (2^20: 61, 101; 2^22: 47, 71): rank 0 and ratio in
[0.80, 0.90] at W = 2310, all four.
* PRED_x35_5b registered 2026-12-18 17:51:30 UTC
  (2^20/61 finished at 17:51:29, one second before the registration; I had not opened it.)

## Cycle 7: PRED_x35_7 registered 17:54:35 (sha256 of PRED, posthoc7.py, q7.sh, null35c.c; read-only)
The origin deficit at larger z0 (151 .. 509 at 2^18, 151 and 211 at 2^20), towards the primes (u = 2).
Seen before registration (17:53): 2^20/61 and 2^20/101 of cycle 5: ratio 0.865 and 0.872 at W = 2310, rank 0 of 100
both (two of the four cases of P5b), although sum L_2310^2 of the pinned sieve is 29 and 128 times the translate
mean there. Also seen 17:52 (bands5.py, W = 2 data of cycle 2): the band profile of the deficit is too noisy to
compare with the primes' (2^18/31: flat in units of the band D; 2^20/47: B4 zero).
* 17:54:51 queue re-chained: chain4.sh stopped by PID before it had started anything; chain5.sh waits for q5.sh and
  then runs q6.sh, q7.sh, q3.sh, and q4.sh only if q3 is done before 18:12 (cycle 4 uses the W = 2 statistic that
  cycle 5 has superseded).

## Cycle 5 verdict 17:58:39 (verdict5.py as frozen; verdict_x35_5.txt) -> P5 FAILS: ORIGIN DEFICIT, not TYPICAL
Data 17:46 - 17:58:38. Seven cases with 3.55 <= u <= 4.3: at W = 210 and at W = 2310 all seven pinned sieves lie in the
lowest 5 percent of their translates (six of them below every translate, 2^18/19 at W = 210 has rank 1 of 200).
My registered prediction (TYPICAL, 60 percent) is wrong; the registered alternative holds.
All twelve cases, sum (E - L_2310)^2 pinned/mean (rank among translates): 2^18: 0.806 (0/200), 0.868 (0), 0.838 (0),
0.822 (0), 0.866 (0) for z0 = 19, 31, 47, 61, 101; 2^20: 0.882 (0/100), 0.873 (0), 0.859 (0), 0.865 (0), 0.872 (0) for
31, 41, 47, 61, 101; 2^22: 0.866 (0/60), 0.831 (0/60) for 47, 71. z-scores -2.5 to -10. At W = 2 the same data give
0.83 - 0.94 where the linear energy is near normal and 1.3 - 5.2 where it is blown up (table_x35_5.txt).
Deficit in percent of the sieve's D (posthoc_x35_5.txt): 2^18: 0.026, 0.104, 0.364, 0.621, 0.900; 2^20: 0.042, 0.093,
0.171, 0.274, 0.566; 2^22: 0.081, 0.253.
P5b (registered 17:51:30; cases 2^20/61, 2^20/101, 2^22/47, 2^22/71): ratios 0.865, 0.872, 0.866, 0.831, rank 0 in
all four -> PASS. (2^20/61 and 101 were seen at 17:53, 2^22/47 at 17:55, a partial 2^22/71 at 17:57.)
Cycle 4 (P4a, W = 2 statistic): from the cases available in cycles 2 and 5, 2^22/47 fails (ratio 1.27, above every
translate), 2^20/41 passes (0.878, rank 0 of 100), 2^22/71 passes (0.905, rank 0 of 60); see cycle 4 below.
* 17:57 - 17:58:40: one foreground wait loop of about 95 s (sleep 2 in an until-loop) for the end of q5.

## Cycle 6 verdict 18:00:32 (verdict6.py as frozen; verdict_x35_6.txt) -> UNBIASED with logarithmic weights
Data 17:58:38 - 18:00:30 (engine 46 s, 1500 realisations). x = 2^18, z0 = 31, w0 = 6.5423, T3/D = 0.1177, T4/D = -0.3868.
eps_null,log = +0.132 +- 0.167 percent of D (0.79 sd; single-realisation sd 6.5 percent: the thinning is noisy).
Without the L_2 subtraction +0.16 +- 0.88; sum L_2^2 against its expectation -0.03 +- 0.76 percent of D.
Side check: the engine's lgamma three-point term minus the exact T3 of the control: 0.0000 percent of D -> PASS.
As predicted. A bias of 1.4 percent of D in the log-weight pieces is excluded at 7.6 sd; the bound is four times
weaker than in cycle 1.
* 18:00 extra gate after the fact: null35c with the pinned residues (ZFIX path) against an independent direct sum
  in python at x = 2048, z0 = 13, W = 2, 210, 2310: equal to 11 digits (the earlier gate used explicit residues).
* 18:00 post hoc: cross term 2 sum L_2310 Q_2310 of the pinned sieve in units of the translate-mean sum Q^2:
  +0.008, +0.004, -0.005, +0.005 (2^18/31, 2^20/47, 2^22/47, 2^22/71), -0.10 and +0.24 at 2^18/101 and 2^20/101 where
  sum L^2 is 7 and 41 times sum Q^2 (rescaling L optimally would change sum Q^2 by cross^2/(4 sum L^2) < 0.001).

## Cycle 7 interim 18:00:56 and PRED_x35_7b (registered 18:01:50; sha256 of PRED, posthoc7b.py, q7b.sh, null35d.c)
Cycle 7 is failing as feared in its own registration: the unnormalised statistic is contaminated by the density
mismatch already at 2^18/151 (ratio 1.03, rank 94 of 100; sum L_2310^2 at 218 times the translate mean) and 2^18/211
(1.27). Translate-mean bilinear energy there: 10.1 and 13.1 percent of D.
Cycle 7b: the same comparison with every realisation normalised to mean 2 in its own window (null35d.c, gated).
* 18:02:00 queue re-chained: chain5.sh stopped by PID (q7.sh keeps running); chain6.sh waits for q7.sh and then runs
  q7b.sh and q3.sh. q4.sh (cycle 4) will not be run.

## Cycle 7 verdict 18:02:46 (posthoc7.py as frozen; verdict_x35_7.txt) -> P7 FAILS (1 of 4)
Data 18:00:32 - 18:02:44. W = 2310, pinned/mean (rank), sum L^2 pinned/mean: 2^18: z0 = 151: 1.029 (94/100), 218;
211: 1.272 (100), 503; 307: 1.537 (100), 644; 509: 1.228 (100), 87. 2^20: 151: 0.847 (0/80), 10.2, deficit +1.10 +- 0.12
percent of D; 211: 0.989 (22/80), 267. The one case in which the linear energy is still moderate (2^20/151) shows
the deficit at the usual fraction; the others are swamped by what the density mismatch leaves in Q_W, as stated in
advance. Translate-mean bilinear energy sum Q_2310^2 in percent of D: 10.1, 13.1, 16.5, 21.3 at 2^18 (z0 = 151 .. 509)
and 7.2, 9.8 at 2^20. (At u = 2 the random sieve has 21.3 percent; X34's numbers give 20.7 percent for the HL value
of the primes at 2^18.)

## Cycle 7b verdict 18:06:13 (posthoc7b.py as frozen; verdict_x35_7b.txt) -> P7b FAILS (4 of 6)
Data 18:02:46 - 18:06:12, self-normalised weights. W = 2310, pinned/mean (rank), deficit in percent of D:
2^18: z0 = 61: 0.803 (0/100), +0.69; 101: 0.872 (0), +0.86; 151: 0.984 (18), +0.17 +- 0.20; 211: 1.092 (100), -1.2;
307: 1.184 (100), -3.0; 509 (u = 2): 1.218 (100), -4.6. 2^20: 101: 0.811 (0/60), +0.83; 211: 0.925 (0), +0.73;
509: 1.201 (60), -3.5; 1021 (u = 2): 1.552 (60), -12.9.
The four cases with u >= 2.59 pass, 2^18/151 and 2^18/211 (u = 2.49, 2.33) fail: dividing out the global density does
not rescue the probe below u = 2.6. The linear energy of the pinned sieve is still 2 to 600 times a translate's
there: the density of z0-rough numbers is not flat across the window (they are the primes below z0^2), and that
profile is not in L_W. Translate-mean sum Q_2310^2 at u = 2: 21.3 percent of D at 2^18 and 23.5 at 2^20, against 20.7
and 23.6 for the HL value of the primes from X34's and X29's numbers.

## Cycle 8: PRED_x35_8 registered 18:09:07 (sha256 of PRED, verdict8.py, q8.sh, null35e.c; read-only)
Band and class resolution of the origin deficit at W = 2310, against the two fingerprints of X34's residual
(B4/B1 = 0.30; 3 not| h over 3 | h = 1.63 in units of the cell's D). Gate and tiny dry run in the PRED file.
* 18:09:20 chain7.sh started: waits for q3.sh and then runs q8.sh.

## Cycle 3 part A verdict 18:09:24 (ana3.py as frozen; verdict_x35_3.txt) -> P3a FAILS (outside the window, above)
Data 18:06:13 - 18:09:16. d HLQ_2 (z_main - full product, constant weight ln x) = +4.505 percent of D at 2^17 and
+4.518 at 2^18 (+1.36 and +1.53 W1). The registered window was [+1.0, +3.0]: FAIL; the qualitative statement of P3a
(the W = 2 bilinear reference is not robust against the primes above z_main) holds more strongly than predicted.
z-dependence at 2^18 (percent of D): z = 1061: T4 +14.0, HL[sum L_2^2] +9.5, HLQ_2 +4.52; z = 4243: +7.0, +5.3, +1.68;
z = 16001: +3.2, +2.7, +0.51; z = 131071: +0.62, +0.53, +0.09. At the full product HL[sum L_2^2] = -4.8 percent of D
(negative: the formal HL value is not the second moment of any ensemble), HLQ_2 = 30.2 percent of D.
* 18:10:44 q3.sh stopped by PID during part B (the hl3z runs at x = 16384 take minutes each and would have run past
  the deadline). BUG found in q3.sh part B: the shell function h3 assigns the global variable z, so after the first
  "inf" call every later call used z = inf: the z-cut runs for W = 210 and 2310 at x = 8192 were never made (only
  W = 2). Part B as registered therefore has no data for P3b. Repair, not in the registered script: the two missing
  runs (hl3z 8192, W = 210 and 2310, ZT = 149) are made by hand after q8; x = 16384 and the cross-term run are dropped.
* 18:11 the background verdict runner (waiting for a log line that will not come) stopped by PID.

## Cycle 8 verdict 18:12:13 (verdict8.py as frozen; verdict_x35_8.txt) -> MIXED: P8a PASS, P8b FAIL
Data 18:10:44 - 18:12:12 (first case seen at 18:11:12 before the others were done). Origin deficit of
sum (E - L_2310)^2 in percent of the D of the cell, pooled over 2^18/101, 2^20/101, 2^20/151:
bands B1 .. B4: 1.333, 1.142, 0.898, 0.499 (primes: 2.00, 1.79, 1.22, 0.60); B4/B1 = 0.37 (primes 0.30) -> P8a PASS.
By case: 1.37, 1.06, 0.72, 0.29 (translate sd 0.17); 1.10, 0.97, 0.79, 0.51 (0.08); 1.54, 1.29, 1.00, 0.50 (0.14).
Class: 3 not| h 0.867, 3 | h 1.055, ratio 0.82 (by case 0.80, 0.87, 0.79; primes 1.63) -> P8b FAIL.
Totals 0.845, 0.835, 1.075 percent of D; pinned/mean 0.874, 0.811, 0.851.

## Cycle 3 part B, repaired and reduced, 18:12:23 (verdict_x35_3b.txt written by hand from ana3b.run) -> P3b FAILS
x = 8192 only, z_main = 149, the two missing runs made by hand at 18:12:13 - 18:12:23 (hl3z, ZT = 149, W = 210, 2310).
(z_main) - (full product), percent of D: dT4 +18.9; d HL[sum L_W^2] +14.6, +18.4, +18.6 for W = 2, 210, 2310;
d HL[sum Q_W^2] (cross term ignored) +4.38, +0.57, +0.40. Rule |.| <= 0.35 for W = 210, 2310: FAIL (0.57, 0.40), on
half of the registered data (x = 16384 and the cross-term run were not made).

## Close 18:15
All sha256 files re-checked against the registered files: OK. No process of mine is running. RESULTS_x35.md final.
