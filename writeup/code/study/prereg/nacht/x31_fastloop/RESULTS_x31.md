# RESULTS_x31 (fast loop; angles 3 and 4 of REVIEW_ANGLES.md), 2026-12-18

Second X31 instance, 11:00 to 12:51 UTC. Seven cycles registered (PRED_x31_1..7, sha256 before the fresh data),
verdicts in CYCLES_x31.md and verdict_x31_k.txt. Every run took 0.1 s to 4 minutes, except the last one ((3,13): killed unfinished after 61 minutes).
Totals: 7 registered, 5 PASS, 1 FAIL, 1 not run.

## 1. Cycles

| # | registered (UTC) | what | fresh data | verdict |
|---|---|---|---|---|
| 1 | 11:07:27 | F2[t]: four-point excess = pair excess superposed, cell by cell | n = 20..24 | PASS |
| 2 | 11:10:57 | Z: V/h = exact singular-series form; constant gamma + log 2 pi | 6 windows of 4e8 at 1e9..1e12 | PASS |
| 3 | 11:29:42 | odd q: singular-series sum rule, top class, coefficient 6q/(q-1), profile | 14 pairs (q,n), q = 3..13 | PASS |
| 4 | 11:33:43 | Z: third moment from exact triple singular series | 6 new windows 5e9..2e12 | PASS |
| 5 | 11:38:06 | odd q: exact pair superposition r_K small for q >= 5, drifting at q = 3 | (3,10..12), (5,7), (5,8), (11,5), (13,5) | PASS |
| 6 | 11:41:04 | q = 7 at n = 6, 7: superposition stays exact (abs r_K < 1)? | (7,6), (7,7) | FAIL (r_K = -1.07 at (7,6), bar 1.0) |
| 7 | 11:46:51 | q = 3, n = 13: coefficient, drift, Goldbach-form residual | (3,13) | NOT RUN (killed at 12:50 as registered; no output seen) |

Not registered but logged: my a-priori guess for odd q (c = 2 lam_tw + lam_G, "two parallel pairings plus a Goldbach
term") was wrong on dev (residual 2.3 to 10); the Lambda-weighted variant was dropped (prime powers are not
HL-admissible); a three-term-progression version of the superposition test (fqt.c) was too noisy on dev to use
(excess between -158 and +146 at q = 3, n = 6..9). Two own bugs found before registration (long-double cancellation
in a constant; a missed factor 2 in s3sum.c), one own analysis slip (Lbar for log N). A diagonal-degree profile
(fqd.c, dev runs only) was not taken further.

## 2. Angle A, F2[t]: where the 3 comes from

Setting of w4b (u-space, N = 2^(n-2), base = I^2/N, E(g) = A(g) - base S(g)).

* The 3/N is not a four-point effect. It is the pair excess over Hardy-Littlewood, superposed over the six pairs
  of a four-tuple. A plane {0,a,b,a+b} has three difference vectors, each carried by two pairs; the excess of the
  cell (j;k) (two vectors of degree j, one of degree k) is lam_k + 2 lam_j, with lam_d the S-weighted pair sum rule
  of degree class d. Fresh n = 20..24: residual r3 = c_tot - 3 clin_tot = 0.064, 0.177, -0.071, -0.032, 0.004 (bar
  0.22), and the cell variance left after the pair terms is 0.0015 .. 0.0002 of the variance around a flat 3.
* So c_tot itself is not 3. It is 3 clin_tot: 3.13, 3.42, 3.01, 2.80, 2.69 at n = 20..24 (clin_tot = 1.02, 1.08, 1.03,
  0.94, 0.89, the kappa_sr/2 of ronde4, which fluctuates with the zeros).
* The mean pair excess is exact arithmetic. sum_{g != 0} A(g) = I(I-1), and (found here, numerically exact)
  sum_{g != 0} S(g) = N - n/4 - 1/2 in the u-space. With N/I = n/4 (1 + O(2^(-n/2))) this gives
  sum E = base/2, a relative excess 1/(2N) per pair. Six pairs: 6/(2N) = 3/N. Measured sum E/base: 0.4951, 0.4997,
  0.4973, 0.5000, 0.4984 at n = 20..24.
* Profile by shift degree: flat in the mean (same relative excess in every degree class), not the Z shape.
  Top two classes at odd n: 0.2500 and 0.124 of base (proportional to class size); at even n 0.126 and 0.188.
  Lower classes carry zero noise that grows as the class shrinks, and the four-point cells inherit it.

Exact: sum A. Numerically exact (2e-6), not proved here: sum S. Given both, the mean pair excess 1/(2N) follows
rigorously. Heuristic but tested blind: superposition over pairs (r3 = 0.03 +- 0.09 on five fresh n).

## 3. Angle A, odd q: the coefficient is q-dependent

All monic polynomials of degree n, N = q^n. Code fq.c / fqk.c; the four-point singular series sum is exact (gate
against brute force to 14 digits).

* Sum rule (fresh q = 7, 11, 13 and fresh n for q = 3, 5; 14 pairs, largest deviation 1.3e-4):
  sum_{g != 0, deg g < n} S(g) = q^n - n - q/(q-1), and on a coset of sums: q^n - 1/(q-1).
  This is the F_q[t] form of sum_{0<|d|<=h} S(d) = 2h - log h - (gamma + log 2 pi): log h <-> n,
  gamma + log 2 pi <-> q/(q-1). For q = 2 it reproduces the u-space value (4 (N_u - n/4 - 1/2) = 2^n - n - 2).
* Mean pair excess: (q/(q-1))/q^n per pair, in every shift-degree class. Total sum E/base at fresh points: q = 3:
  1.458, 1.500, 1.482, 1.500 (n = 10..13; 3/2); q = 5: 1.250, 1.237 (5/4); q = 7: 1.083, 1.165, 1.147 (7/6);
  q = 11: 1.075, 1.067, 1.100 (11/10); q = 13: 1.065, 1.060 (13/12). Odd n sits on the value, even n slightly
  below (the N/I - n term is not negligible there). Top class: sum E/base = 0.9935 .. 1.0007 at 14 fresh (q,n)
  (predicted 1). Derivation: sum of E over shifts of degree <= n-m equals base times the
  difference between the true zero count of the even characters mod t^m, averaged over conductors,
  m - 2 - (1 - q^(2-m))/(q-1), and the count HL assumes, m - 2 - 1/(q-1). The difference q^(2-m)/(q-1) is
  proportional to the number of shifts: uniform. This is a sketch: exact for m <= 3 (0 or 1 zero), random-phase beyond.
* Coefficient relative to N = q^n. Uniform superposition gives 6 q/(q-1): 12 (q = 2), 9 (q = 3), 7.5 (q = 5),
  7 (q = 7), 6.6, 6.5. The measured values scatter around it and are clearly q-dependent. F4 was not run (the
  code handles prime q only).
  So "3" is 12/q^n at q = 2 only. Measured c_tot:

| q | n: c_tot | 6q/(q-1) |
|---|---|---|
| 3 | 4: 9.31, 5: 7.91, 6: 10.40, 7: 7.80, 8: 12.13, 9: 6.81, 10: 11.55, 11: 5.93, 12: 11.11 | 9 |
| 5 | 3: 7.94, 4: 7.94, 5: 7.44, 6: 10.25, 7: 7.35, 8: 10.69 | 7.5 |
| 7 | 3: 7.28, 4: 7.42, 5: 8.48, 6: 7.30, 7: 6.79 | 7.0 |
| 11 | 3: 6.63, 4: 7.09, 5: 6.95 | 6.6 |
| 13 | 3: 6.77, 4: 6.71, 5: 6.87 | 6.5 |

  q = 3 swings with the parity of n (even high, odd low and falling); q = 5 does so from n = 6; q = 7 shows none.
  My reading (not tested separately): even n carries a Chebyshev term, because only irreducibles are counted and
  real characters see the missing prime squares. The odd-n values at q = 3 fall away from 9, so "c tends to
  6q/(q-1)" is not established for q = 3.
* Profile by shift degree (odd q): as in F2, each class is dominated by its own S-weighted pair sum rule;
  what is left is flat (Vline/Vflat = 0.0004, 0.0002, 0.0009 on fresh data).
* Pair superposition, exact form. The six pairs of (u, u+g, u+g2, u+g+g2) have differences g, g, g2, g2, g+g2,
  g-g2. c_K = 2 lam_tw_ex + lam_diag uses the measured pair excess of every shift with the exact HL weights;
  r_K = c_tot - c_K:

| q | r_K by n |
|---|---|
| 3 | 5: -0.50, 6: +0.29, 7: -0.80, 8: -1.38, 9: -1.62, 10: -0.82, 11: -2.14, 12: -3.58 |
| 5 | 4: +0.04, 5: -0.85, 6: +0.70, 7: -0.42, 8: +0.26 |
| 7 | 3: +0.05, 4: -0.22, 5: +0.86, 6: -1.07, 7: -0.69 |
| 11 | 3: -0.14, 4: -0.03, 5: -0.05 |
| 13 | 3: +0.07, 4: -0.26, 5: +0.04 |

  For q = 11, 13 superposition holds to 0.3 or better at every n reached (fresh: -0.05, +0.04), where the
  Goldbach-form guess is off by 10. For q = 5 the residual is below 0.9 and alternates with the parity of n.
  For q = 3 it drifts negative as n grows (registered windows for n = 10, 11, 12 all hit; c_tot/c_K = 0.76 at
  n = 12). Cycle 6 asked whether that drift is special to q = 3 and failed as registered: q = 7 gives -1.07 and
  -0.69 at n = 6, 7. So pair superposition is a good first approximation that degrades as n grows at fixed q, fastest
  for small q; it is not exact. There is no noise estimate for r_K, so I cannot say whether q = 5, 7 drift or
  fluctuate. I have no derivation of the residual.
* Read as a split into the four parallel pairs (2 lam_tw_ex) and the two diagonal pairs (G = c_tot - 2 lam_tw_ex,
  to be compared with lam_diag; r_K = G - lam_diag). Fresh points, G against lam_diag: q = 13, n = 5: 2.19 / 2.15;
  q = 11, n = 5: 2.12 / 2.18; q = 5, n = 7, 8: 1.89 / 2.30, 2.28 / 2.03; q = 7, n = 6, 7: 1.06 / 2.14, 1.57 / 2.26;
  q = 3, n = 10, 11, 12: -0.46 / 0.36, -0.35 / 1.79, -3.86 / -0.28. For large q the diagonal pairs deliver their
  2q/(q-1); at q = 3 the diagonal part is absent or negative. The split of the residual between parallel and
  diagonal pairs is a convention; only r_K is measured.
* Noticed post hoc, not yet tested (cycle 7 did not finish): for q = 3 the Goldbach-form residual r = c - 2 lam_tw - lam_G is stable
  (2.99 2.30 2.63 2.72 3.72 2.80 2.82 at n = 6..12) while r_K drifts. Unexplained.
* Structural remark (not tested): in characteristic 2 the six pair differences are three vectors, each twice; in
  characteristic 3 they are g, g, g2, g2, g+g2, g-g2 with (g+g2) + (g-g2) + g = 0, so they exhaust the directions
  of the F3-plane spanned by g and g2; for larger q the two diagonals are independent of the sides. At q = 2
  superposition holds to 0.03 +- 0.09 up to n = 24; at q = 3 it fails by n = 9.

## 4. Angle B: short-interval variance and third moment over Z

V/h on a window (A0, A0+W], psi with prime powers; vb.c, 10 s per window of 4e8.

* Derivation checked: V/h = mean Lambda^2 + (2/(hW)) sum_{d<h} (h-d) R(d) - h (identity, reconstructed from the
  measured R(d) to 2e-3 or better), and with R(d) = W S(d) and Montgomery-Soundararajan's average this is
  log(N/h) - (gamma + log 2 pi) on (0, N], or Lbar + 1 - log h - (gamma + log 2 pi) on a window.
* Sharper form EX(h) with the exact finite sum of S(d). Fresh windows at 1e9, 2e9, 3e9, 1e10, 1e11, 1e12:
  0 of 42 residuals beyond 3 sd (largest 1.7 sd), mean V/h - EX = +0.0073 (bar 0.036). The constant comes out as
  2.4078 against gamma + log 2 pi = 2.4151: 0.3 percent. For h = 10^4 .. 10^5 the asymptotic form holds within noise
  (0 of 18 beyond 3 sd). The exact sum matters below h = 200: the asymptotic form is off by +0.04 at h = 50, 100.
* Third moment: M3 = h L2 + 6 Lbar T + 6 U - 3 h^2 Lbar - 6 h T + 2 h^3 with the exact pair sum T and triple sum U
  (s3sum.c). No fitted constant. Six new windows 5e9 .. 2e12: 0 of 30 beyond 3 sd; pooled relative deviation
  +0.05, +0.11, +0.27 percent at h = 50, 100, 200. Skewness +0.42 .. +0.53 at h = 50 (prediction within 0.2
  percent), +0.06 .. +0.09 at h = 1000 (within 8 percent, inside the noise). The Gaussian limit has zero odd
  moments; this formula gives the lower-order term. I did not derive a closed asymptotic form for it.
* Link to the kappa constants: the same constant gamma + log 2 pi is the pair sum-rule excess of X16
  (b = (gamma + log 2 pi)/2), and its F_q[t] counterpart is the q/(q-1) of section 3. In F_q[t] the truth minus HL
  (heuristically) for the variance at interval size H is (q/(q-1)) H/N; the Z analogue at h/x = 1e-5 is 2e-5, far below the noise
  0.007. So angle B confirms HL plus the constant at short range and cannot see the excess itself.
* X28's K is a different object (the linear term from real characters modulo the sieve modulus Q0). Its
  polynomial counterpart is visible in section 3: for odd q the even degrees carry a real-character term (missing
  prime squares) that lifts c_tot, and the odd degrees are free of it. The odd-n values are the ones to compare
  with the K-corrected c on Z.
* A bound that matters for X29: if the whole sum-rule excess (gamma + log 2 pi) x/2 sat at pair distances below
  D0 (spread evenly), V/h - EX would be 2.4 h/(2 D0) for h < D0. Measured over all twelve windows:
  -0.006 +- 0.016 at h = 4000, -0.030 +- 0.037 at h = 3e4, -0.075 +- 0.061 at h = 1e5. At 2 sd that gives
  D0 > 2e5, 8e5, 2.5e6 respectively; I quote D0 > 5e5 for x = 1e9 .. 2e12. This is a post hoc reading, not a
  registered prediction, and it treats D0 as one absolute scale. The "short" cross pairs of X29 are short only
  relative to x, not in absolute terms.

Rigorous: the expansion identities and the singular-series sums. Heuristic: HL for R(d) and for triples
(that is what the test confirms, to 0.3 percent in the constant and 0.1 percent in the third moment).

## 5. What this says about c on Z

* The "3" of F2[t] is not a universal four-point constant. It is (number of pairs) x (pair sum-rule constant):
  6 x 1/2 in the u-space normalisation, 6 q/(q-1) relative to q^n in general. The constant q/(q-1) is the
  F_q[t] counterpart of gamma + log 2 pi. The Z version of the same computation is X16's
  c_th = (4/3)(gamma + log 2 pi) + 0.09 = 3.31, which the blind round rejected (measured about 2.5 to 2.7).
* So the question on Z is not where a 3 comes from but why the measured c sits below the uniform
  superposition value. The polynomial side shows two mechanisms that do this, both measured here:
  (a) the S-weighted pair excess is not the mean pair excess: clin_tot runs 0.89 .. 1.08 at q = 2 and swings
  with the parity of n at q = 3 (c_tot 5.9 at n = 11, 11.1 at n = 12); (b) superposition itself falls short as n
  grows for small q: c_tot/c_K = 0.94, 1.03, 0.91, 0.90, 0.81, 0.93, 0.73, 0.76 at q = 3, n = 5..12. The Z ratio
  2.66/3.31 = 0.80 is of that size. This is an analogy, not a derivation.
* In F_q[t] the return of the missing mass is uniform over shift-degree classes, and that is exact for the top
  classes because the classes are defined by conductor. Z has no such classes: the deficit measure is
  -dh/(2h) plus the point mass, and angle B shows that none of the excess sits at distances below about 5e5
  for x up to 2e12. There HL holds: the pair constant comes out to 0.3 percent, the third moment to 0.1 to 0.3 percent.
  So c on Z is decided at distances comparable to x. That agrees with X29's picture (c depends on theta through
  cross pairs at a fixed fraction of x) and leaves no room for a short-range explanation.
* What I would test next: (1) a noise estimate for r_K (several disjoint cosets at fixed (q,n)), to tell drift
  from fluctuation at q = 5, 7; (2) the exact Kirkwood residual on Z with the measured pair excess of every
  distance, the direct analogue of r_K, instead of the uniform eps = 2b/x.

## 6. Files

prof2.c, an2.py, an3.py (F2); vb.c, anb.py, anb3.py, s3sum.c, s3_table.txt (Z); fq.c, fqk.c, anq.py, brute_fq.py (odd q);
fqw.c (Lambda-weighted, dropped), fqt.c (three-term test, unusable); fqd.c (diagonal-degree profile, dev only); PRED_x31_1..7 (+ .sha256), verdict*.py,
verdict_x31_*.txt, dev_*, val_*, CYCLES_x31.md. Disk 3 MB.

## 7. Protocol notes

* No tool call was denied.
* One lapse: during the (7,7) run I started seven short dev runs (1 to 5 s each), so two of my processes overlapped
  for about 20 s. Logged in CYCLES_x31.md.
* Cycle 7 did not finish: my run-time estimate (35 minutes) was wrong, the run was killed at 12:50 after 61 minutes
  with an empty output file. PRED_x31_7 is unevaluated and (3,13) is still blind. Its c_tot and r predictions are
  one test, not two (the pair-level terms at (3,13) were known from cycle 3; logged before any output existed).
* Nothing written outside this folder by me. The harness itself keeps background-task output under /tmp.
* The previous X31 instance's prof2.c, an2.py and dev_f2_*.txt were used unchanged; CYCLES_x31.md was only appended.
