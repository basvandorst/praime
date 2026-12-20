# RESULTS_x33: the law for the residual r_K in F_q[t] (agent X33, 2026-12-18)

All times UTC. Work directory x33_fq_cluster. Cycle log: CYCLES_x33.md. Registered predictions: PRED_x33_1.md,
PRED_x33_2.md (both read-only since 13:31:34), PRED_x33_3.md (13:54:12), PRED_x33_3b.md (14:02:26),
PRED_x33_4.md (14:15:45); sha256 files next to them. The work was interrupted by a usage limit from about 14:25 to
16:52; cycle 4 was completed and this file finalised between 16:52 and 17:10.

## 0. Short version

* r_K is real signal, not noise. New block-noise estimate (64 random blocks of shifts): sd 0.02 to 0.3 at odd n,
  against |r_K| up to 3.2 (q = 3) and 1.2 (q = 5, 7).
* Rigorous part: the pair level and the triple level of the cluster expansion are both pinned by exact sum
  identities. The pinned (mean) parts contribute nothing to r_K beyond O(n^2/N). r_K has an exact meaning: the
  variance of the pair counts A(g) over the shifts g, minus its Hardy-Littlewood value, minus what pair
  superposition gives for that variance (section 2). What is not pinned is the part of the connected triple
  term that varies with the position of the third point, and the connected four-point term; sum_g A(g)^2 alone
  cannot separate the two.
* Four registered cycles (five verdicts): two PASS, three FAIL.
  Cycle 1 (r_K small where no prime of norm 3 exists; 13 fresh points in F_9, F_17, F_19, F_23, F_25, F_27, F_49,
  n = 3 .. 6): PASS.
  Cycle 2 (my law for q = 3, r_K = 0.93 - N T3/HL4, at the fresh point (3,13)): FAIL, r_K = -3.213 against the
  window [-3.06, -2.26].
  Cycle 3 (no drift at q = 5, fresh point (5,9), window [-1.0, +0.2]): FAIL, r_K = -1.229.
  Cycle 3b (q = 5 residual is an alternating term dying like 5^(-n/2), window [-0.35, +0.05]): FAIL, same point.
  Cycle 4 (no steady negative part for q >= 11 at the next n; fresh (11,6), (17,5), (19,5); mean of
  r_K/(N I^2/HL4) in [-0.010, +0.010]): PASS, mean -0.0056; a weak test by its own stated power, and (11,6) alone
  is at -0.0143.
  So neither of my two closed-form descriptions survived a fresh point, and "no drift for q != 3" failed at
  q = 5 and passed only in the weak pooled form for q >= 11.
* What stands for q = 3: a negative residual that keeps growing with n (odd n = 5 .. 13: -0.50, -0.80, -1.62,
  -2.14, -3.21). The 3-AP form with coefficient one is refuted. After the fact, one constant describes all five
  points: r_K = -phi N I^2/HL4 with phi = 0.0268 +- 0.0010 (chi^2 = 1.2 on 4 degrees of freedom), i.e. the pair
  counts of F_3[t] fluctuate less than Hardy-Littlewood plus superposition predicts by 2.7 percent of the Poisson
  value, at every n. This is a post hoc reading and has no fresh test ((3,15) is out of reach).
* Other fields, same post hoc units (mean of r_K/(N I^2/HL4) over n, sd of the mean from the scatter):
  q = 5 (n = 4 .. 9): -0.006 +- 0.008; q = 7 (n = 3 .. 7): -0.004 +- 0.011; q = 9 (n = 3 .. 6): +0.005 +- 0.001;
  q = 11 (n = 3 .. 6): -0.008 +- 0.004; q = 13 (n = 3 .. 5): -0.002 +- 0.007; all 20 values with q >= 11:
  -0.0034 +- 0.0021. So: compatible with zero at q = 5, 7, 13, slightly positive at q = 9, and at q = 11 about
  2 sd below zero. q = 5 and 7 jump with n by about +-0.7 in r_K (q = 5, n = 4 .. 9: +0.04, -0.85, +0.70,
  -0.42, +0.26, -1.23). A steady part of the q = 3 size (0.027) is disfavoured at q = 5, 7 at about 2.5 sd; one
  of the Z size (0.014) is not excluded at q = 5, 7, 11 taken singly, and is 5 sd away from the pooled q >= 11.
* For Z: the Z residual of X34 has the same sign as the F_3[t] residual, is about half as large in every
  currency I can compare (0.47 of a 3-AP term against 1.27; 1.3 to 1.5 percent of Poisson against 2.7), also
  grows with the size of the range, and has the same distribution over the arithmetic classes of the shift
  (larger per Hardy-Littlewood weight on the shifts not divisible by 3, roughly flat per Poisson weight).
  X34 reached the form "constant fraction of the diagonal term" independently for Z (his final value: 1.3 to
  1.5 percent of D, weight S(h), profile about 1 - theta). F_9[t] does not have it (four values of n); for
  F_5[t], F_7[t], F_11[t] taken singly the data cannot exclude a steady part of the Z size. So I can say
  that the term is not universal in size (F_9 against F_3), not that it needs primes of norm 2 or 3; that
  reading is a guess (section 6).

## 1. Setting (X31's, unchanged)

Monic polynomials of degree n over F_q, N = q^n, I irreducibles, A(g) = #{u : u, u+g irreducible}, base = I^2/N,
E(g) = A(g) - base S(g), eps = E/(base S). nd = sum_g A(g)^2 - (2 I^2 - I) - 2 T3 is the number of non-degenerate
parallelograms (u, u+g, u+g2, u+g+g2) of irreducibles, HL4 its Hardy-Littlewood value, c_tot = N (nd - HL4)/HL4.
c_K = 2 lam_tw_ex + lam_diag is exact pair superposition (the measured pair excess eps put on the six pairs of the
parallelogram with the exact Hardy-Littlewood weights: lam_tw_ex for the two pairs with difference g, the same
again for the two pairs with difference g2, lam_diag for the two diagonals). r_K = c_tot - c_K.

## 2. Derivation: the cluster expansion order by order

Write the true four-point density as HL4 x (1 + sum over 6 pairs of e2 + sum over 4 triples of e3 + e4), with e3,
e4 the connected parts.

1. Pair order, pinned. sum_{g != 0} A(g) = I (I - 1) and sum_{g != 0} S(g) = N - n - q/(q-1) (X31) fix the mean
   pair excess: sum_g E(g) = base (kappa - q/I) for prime n, kappa = q/(q-1). This is the first order of the canonical
   (Lebowitz-Percus-Verlet) correction for a fixed particle number; its next order is 1/N^2, so nothing of r_K is a
   zero-mode effect. New, finer pinning (brute force, classsum.py and pairpat.c): when the irreducibles are exactly
   equidistributed mod a linear prime P (odd n; fails at (5,4), (7,3)), the excess summed over the shifts g = c
   mod P is base (q-2)/(q-1)^2 for each c != 0 and 2 base/(q-1) (minus base q/I) for c = 0. Measured: 0.1875 and
   0.4921 at (5,5), 0.2505 and 0.9892 at (3,7). At q = 3, odd n, all of the pair excess sits on the shifts with
   exactly two linear factors: N eps = 0.00, -0.01, 4.01, -0.01 for 0, 1, 2, 3 linear factors at (3,11). All of
   this is inside c_K, because c_K uses the measured eps.
2. Triple order, pinned in the mean. For every g, sum over g2 of #{u : u, u+g, u+g2 irreducible} = A(g) (I - 2):
   the g2-sum of the connected triple term e3, with the three-point weights, is fixed for each g, and the fixed
   value is the canonical one (pair additive, next order 1/N^2). So a triple term that is uniform in g2
   contributes nothing to r_K: prediction r_K = 0 from the pinned part, no constant to fit. What the identity
   does not fix is a part of e3 that varies with g2 with zero mean; it enters the four-point count through its
   correlation with the conditional density of the fourth point. Its natural size is third order in the
   fluctuation amplitude, q^(3n/2)/N^2 = q^(-n/2) relative to the Poisson term, so it should die out with n.
   I took the q = 5 development data (n = 5 .. 8) for an example of this and registered it (cycle 3b); it failed
   at n = 9, so I have no confirmed instance of a decaying triple term. I did not measure three-point counts.
   X34 measured the corresponding cross term over Z and found it below 0.008 in c units.
   The degenerate three-point pieces of sum_g A(g)^2 (3-AP count minus its HL value, and pair excess times HL
   variance) are O(n^2/N) in c units (checked: the identity below closes to 0.0003 .. 0.004 without them).
3. What is left is exact. With V_HL(g) = base S(g) + 2 T3_HL(g) - [base^2 S(g)^2 - sum_{g2} HL4(g, g2)], the
   Hardy-Littlewood variance of the pair count A(g),

       c_tot = lam_tw_ex + W + O(n^2/N),   W = N sum_g [E(g)^2 - V_HL(g)] / HL4,
       r_K = W - (lam_tw_ex + lam_diag).

   (All of e3 and e4 of the parallelogram is inside W; the formula is exact bookkeeping, not a model.)

   Checked numerically (pp2.c, pp3.c): at (3,9), (3,11), (5,7), (7,6), (11,4) the two sides agree to 0.004, 0.0003,
   0.001, 0.001, 0.003 (with the true T3 in place of its HL value). Sizes at (3,11): N sum E^2/HL4 = 20.20,
   N sum V_HL/HL4 = 17.41, superposition 4.93,
   r_K = -2.14. So r_K says: the pair counts of the true irreducibles fluctuate over the shifts about 10 percent
   less than Hardy-Littlewood plus pair superposition allows. The pair counts are strongly sub-Poissonian
   (sum E^2 / sum base S = 0.15 .. 0.26, as Hardy-Littlewood itself predicts), which is also why a Poisson noise
   formula is useless here (it overestimates the noise of r_K by a factor 4 to 6).
4. Not derived: the value of W - (lam_tw_ex + lam_diag), i.e. the unpinned triple part plus the connected
   four-point term. Things I tried and
   that do not give it: a single-character kurtosis term (each minor-arc mode mixes about q^(n/2) characters, the
   term is diluted to nothing); the 3-AP count mismatch (negligible); the Goldbach hole correction of the sum
   channel (r' = c - 2 lam_tw - lam_G' is -2.3 .. -4.4 at q = 3, about 0 for q = 11, 13: it moves the q = 3
   residual somewhere else, it does not remove it).

## 3. Noise estimate for r_K (new)

fqr.c (X31's fqk.c plus rows) writes r_K as a sum over the shifts g; sd_blk is the scatter of that sum over 64
random blocks of shifts, sd_rms the same from the row variance. Gate: the row sum reproduces X31's r_K to all
printed digits at every point. Odd n and q >= 5: sd 0.02 .. 0.3 (table). At q = 3, even n, the rows carry a
coherent sign pattern (the real character mod t^3 - t: its L-function is 1 + 3u^2, so its sum over irreducibles
vanishes at odd n and is of full size at even n) that cancels in the total; there sd_blk about 2 is an
overestimate and the even-n points scatter by about +-1 around the odd-n trend for a deterministic reason.

## 4. Development table (all X31 points, re-run with rows; x = N T3/HL4)

     q  n     r_K  sd_blk     x    r_K+x  lam_diag lam_tw_ex
     3  5  -0.498  0.249   1.354  +0.855   1.474   3.466
     3  6  +0.286  1.906   1.542  +1.828   0.249   4.934
     3  7  -0.798  0.324   2.043  +1.245   1.681   3.460
     3  8  -1.383  3.323   2.174  +0.790  -0.251   6.884
     3  9  -1.623  0.211   2.504  +0.881   1.675   3.378
     3 10  -0.815  1.677   2.778  +1.963   0.360   6.001
     3 11  -2.144  0.161   3.040  +0.896   1.794   3.140
     3 12  -3.584  1.769   3.322  -0.262  -0.278   7.484
     5  4  +0.041  0.467   2.816  +2.858   1.825   3.038
     5  5  -0.852  0.110   3.309  +2.457   2.290   3.002
     5  6  +0.697  0.207   3.981  +4.678   1.992   3.782
     5  7  -0.415  0.084   4.599  +4.185   2.302   2.730
     5  8  +0.255  0.127   5.256  +5.511   2.029   4.203
     7  3  +0.050  0.211   2.537  +2.587   2.157   2.539
     7  4  -0.223  0.101   3.250  +3.027   2.038   2.805
     7  5  +0.856  0.107   3.935  +4.791   2.254   2.684
     7  6  -1.073  0.058   4.736  +3.663   2.137   3.117
     7  7  -0.687  0.026   5.507  +4.820   2.257   2.607
    11  3  -0.138  0.032   2.701  +2.563   2.137   2.315
    11  4  -0.035  0.040   3.566  +3.532   2.091   2.517
    11  5  -0.053  0.027   4.410  +4.356   2.175   2.416
    13  3  +0.072  0.142   2.751  +2.824   2.119   2.291
    13  4  -0.256  0.028   3.636  +3.380   2.090   2.440
    13  5  +0.040  0.024   4.519  +4.560   2.150   2.342
     9  2  +1.211  1.04    (dev by a protocol slip, see section 8)
     9  3  +0.021  0.071   2.62
     9  4  +0.133  0.34    3.43

Least squares r_K = c0 - a x per field, error from the scatter about the line (reg.py; development data only,
before (3,13)):
a = 1.02 +- 0.18 (q = 3, odd n; all n: 1.43 +- 0.37), -0.16 +- 0.34 (q = 5), 0.32 +- 0.31 (q = 7),
-0.09 (q = 9), -0.05 +- 0.04 (q = 11), 0.02 +- 0.20 (q = 13).
Drift per ln N: 0.262 +- 0.031 (q = 3), -0.05 +- 0.13 (q = 5), 0.12 +- 0.12 (q = 7), -0.03, -0.02, 0.01 (9, 11, 13).

## 5. The law and its tests

What I registered for q = 3 (from odd n = 5 .. 11): r_K(n) = c0 - N T3/HL4, c0 = 0.93 +- 0.10
(r_K + x = 0.855, 1.245, 0.881, 0.896, chi^2 = 1.3 on 3 degrees of freedom with the block noise). This FAILED at
n = 13 (cycle 2 below). What I registered for q != 3 (law A): no drift; rule |r_K| <= 0.8 at every fresh point
(<= 0.5 for q >= 17) and, in characteristic 3 without norm-3 primes, r_K + x >= 1.8. This passed at n = 3 .. 6
(cycle 1) and then failed at (5,9) (cycle 3, window [-1.0, +0.2], outcome -1.229).
Observed sizes: about 0.6 for q = 5, 7, 0.1 .. 0.45 for q = 9 .. 23, below 0.04 at n = 3 for q >= 17.

Already on the development data the 3-AP reading had a weak point, which I recorded before the n = 13 result: the
drift does not sit where the 3-APs are. A 3-AP u, u+g, u-g of irreducibles needs all three linear primes to
divide g, but those shifts carry only 0.21 (n = 9) and 0.22 (n = 11) of the residual; the shares over shifts with
0, 1, 2, 3 linear factors are 0.10, 0.45, 0.24, 0.21 (n = 9) and 0.12, 0.23, 0.43, 0.22 (n = 11), against the HL4
weights 0.037, 0.222, 0.445, 0.296 and against 0.125, 0.375, 0.375, 0.125 for a term with one power of S(g) less.
  The residual is spread over all shifts, between the two weightings. Per unit of HL4 weight, with block errors
  (omprof2.py; values in c units, the total is r_K):

       n    r_K     0 linear factors   1               2               3 (carries the 3-APs)
       5  -0.498    -0.89 +- 4.71     -0.88 +- 0.45   -0.03 +- 0.27   -0.97 +- 0.48
       7  -0.798    -3.22 +- 1.91     -1.85 +- 0.68   +0.37 +- 0.39   -1.50 +- 0.57
       9  -1.623    -4.38 +- 1.62     -3.31 +- 0.67   -0.86 +- 0.33   -1.16 +- 0.22
      11  -2.144    -6.96 +- 0.95     -2.17 +- 0.37   -2.09 +- 0.21   -1.61 +- 0.20

  The class that carries the 3-APs is the one that drifts least (-0.97 to -1.61 from n = 5 to 11); the drift is
  carried by the shifts that at least one linear prime does not divide. For such a prime P the parallelogram is
  forced: P must divide g2, u = g mod P, and the four points fill both nonzero classes mod P two by two. This
  cannot happen for a prime of norm 5 or more.

Cycle 1 (PRED_x33_1, registered 13:31:34, quick set run 13:32:49 .. 13:34:14, verdict 13:38): PASS.
Fresh fields F_9 (n = 5), F_17, F_19, F_23 (n = 3, 4), F_25, F_27, F_49 (n = 3), computed with fqg.c (general
finite field; reproduces fqr exactly at (3,7), (5,5), (7,4)).

     q  n     r_K  sd_blk     x    r_K+x   c_tot
     9  5  +0.165  0.055  4.247  +4.412   7.342
    17  3  -0.006  0.032  2.809  +2.803   6.517
    17  4  +0.172  0.052  3.735  +3.908   6.927
    19  3  +0.001  0.106  2.831  +2.832   6.493
    19  4  -0.440  0.018  3.766  +3.326   6.247
    23  3  -0.012  0.014  2.862  +2.850   6.386
    23  4  +0.154  0.013  3.810  +3.965   6.729
    25  3  -0.017  0.092  2.873  +2.856   6.363
    27  3  -0.035  0.011  2.883  +2.848   6.307
    49  3  -0.015  0.041  2.937  +2.922   6.184

All gates pass at all ten points. P1a (|r_K| <= 0.8, <= 0.5 for q >= 17): pass, (19,4) at -0.44 is close to
the bar. P1b (characteristic 3 without norm-3 primes does not follow the F_3 law: r_K + x >= 1.8): pass, 4.41
and 2.85. P1c (sd_blk <= 0.35): pass.
Long set (run 13:52:41 .. 13:59:54 after the (3,13) job, verdict 14:00): also PASS, all gates ok.

     q  n     r_K  sd_blk     x    r_K+x   c_tot
     9  6  +0.117  0.038  5.092  +5.209   8.008
    25  4  -0.054  0.055  3.826  +3.772   6.478
    27  4  -0.102  0.005  3.840  +3.738   6.392

Final verdict of cycle 1 on all 13 fresh points: PASS. F_9 over n = 3 .. 6: r_K = 0.02, 0.13, 0.17, 0.12 (n = 3, 4
development by the slip of section 8, n = 5, 6 fresh): flat, where the F_3 behaviour would have meant a fall by
more than 2.
What this cycle does and does not show: it shows that the F_3 drift is not a property of characteristic 3 and
not a property of all F_q[t]. It does not exclude, for q = 5 and 7 separately, a drift a few times smaller than
at q = 3: the sign-changing term there is too large (section 4).

Cycle 2 (PRED_x33_2, registered 13:31:34; fqi 3 13 ran 13:34:14 .. 13:52:41, 1107 s; verdict 13:53): FAIL.
(3,13): I = 122640, c_tot = 6.354, lam_tw_ex = 3.886, lam_diag = 1.796, r_K = -3.213, x = N T3/HL4 = 3.593,
r_K + x = +0.379 (law: 0.93 +- 0.10). Gates ok (gateK 1.0e-14, gateH 9.1e-16, T3tot = T3fft, sumA - I^2 = 0).
P2a (r_K in [-3.06, -2.26]): FAIL. P2b (c_tot in [6.3, 7.5]): pass. fqi.c has no rows, so there is no block
noise at (3,13); extrapolating the odd-n values (0.25, 0.32, 0.21, 0.16) gives 0.12 to 0.16, so the miss
(0.55 below the law value) is three to four sd including the error of c0.
Consequence: the drift at q = 3 is steeper than the 3-AP term. X31's linear fit, which I had listed in the
prediction as just outside my window, gave -3.14 and is 0.07 from the outcome. For the record, the three
windows of X31's unevaluated PRED_x31_7 all hold: c_tot 6.354 in [3.5, 6.5], r_K -3.213 in [-4.8, -1.6],
r 3.507 in [2.0, 3.9].

Post hoc (posthoc.py; odd n = 5 .. 13, sd 0.14 assumed at n = 13; none of this is a registered result):

     form                         parameters                      chi^2
     r_K = c - a N T3/HL4         a = 1.27 +- 0.12, c = 1.51      5.1 on 3
     r_K = c - a n                a = 0.351 +- 0.032, c = 1.49    4.2 on 3
     r_K = - phi n^2              phi = 0.0187 +- 0.0007          1.1 on 4
     r_K = - phi N I^2/HL4        phi = 0.0268 +- 0.0010          1.2 on 4
     r_K = - a N T3/HL4, - a n    (no constant)                   24, 23 on 4

The two proportional forms, fitted on n = 5 .. 11 alone, give -3.05 and -3.07 at n = 13. N I^2/HL4 is the
Poisson variance of the pair counts in c units (it is n^2/s2, 21.7 .. 118.0 for n = 5 .. 13), so the last form
says: sum_g E(g)^2 is below (Hardy-Littlewood variance + superposition) by the fixed fraction 0.027 of
sum_g A(g). In these units, r_K/(N I^2/HL4) with block sd:

     q = 3, n = 5 .. 13:  -0.023(12) +0.010(64) -0.023(9) -0.030(72) -0.029(4) -0.012(24) -0.025(2) -0.036(18) -0.027
     q = 5, n = 4 .. 9:   +0.002(27) -0.036(5) +0.021(6) -0.009(2) +0.004(2) -0.016   (n = 9 from cycle 3)
     q = 7, n = 3 .. 7:   +0.005(21) -0.014(6) +0.035(4) -0.031(2) -0.015(1)
     q = 9, n = 3 .. 6:   +0.002(8) +0.008(21) +0.007(2) +0.003(1)
     q = 11, n = 3 .. 5:  -0.015(3) -0.002(3) -0.002(1)
     q = 13, n = 3 .. 5:  +0.008(16) -0.016(2) +0.002(1)

So the size of the mismatch at q = 3 is not unusual (q = 5, 7 reach 0.03 to 0.036 at single n); what is special
is that it keeps one sign and one size at every n, even n included within their larger errors, while for
q = 5, 7 it jumps with n. A steady fraction of a term that grows like n^2 is what makes r_K itself grow at
q = 3. On n = 5 .. 8 the q = 5 values looked like an alternating term shrinking like q^(-n/2)
((-1)^n 5^(n/2) r_K/u = 2.04, 2.57, 2.56, 2.68, u = N I^2/HL4); cycle 3b tested that at n = 9 and it failed
(22.9). Scaling remark (heuristic): with fluctuation amplitudes of order q^(n/2) per mode, a term of fourth order
in the fluctuation is of relative size q^(2n)/N^2 = 1, a term of third order q^(-n/2). In the per-mode expansion
of |P + G|^4 these are |G|^4 - 4 s |G|^2 + 2 s^2 and 4 Re(conj(P) G)(|G|^2 - 2s). A steady fraction of the
Poisson term is what a fourth cumulant of the minor-arc amplitudes that does not average out would give; I could
not compute it.

Cycle 3 (PRED_x33_3, registered 13:54:12, after the failure of cycle 2: (5,9), no drift at q = 5, r_K in
[-1.0, +0.2]; PRED_x33_3b, registered 14:02:26 while the job was running and had printed nothing: the q = 5
residual is the alternating term that shrinks like 5^(-n/2), r_K(5,9) in [-0.35, +0.05], centre -0.14; a steady
part as at q = 3 would give about -2.1). fqi 5 9 ran 13:59:57 .. 14:12:50 (773 s); verdicts 14:13: both FAIL.
(5,9): I = 217000, c_tot = 6.699, lam_tw_ex = 2.813, lam_diag = 2.302, r_K = -1.229, x = 5.907, u = 74.92,
r_K/u = -0.0164. Gates ok (gateK 3.9e-14, gateH 1.1e-14, T3tot = T3fft, sumA - I^2 = 0). No block noise (fqi has
no rows); it was 0.08 and 0.13 at n = 7, 8.
The outcome is 0.23 below my window and just inside what I had written down as the alternative ("below -1.2 in
any case"); it is 0.9 above the value that the full q = 3 fraction would give (-2.1). The q = 5 series is now
r_K = +0.04, -0.85, +0.70, -0.42, +0.26, -1.23 (n = 4 .. 9): odd n -0.85, -0.42, -1.23, even n +0.04, +0.70,
+0.26. Mean of r_K/u: -0.006 +- 0.008; drift of r_K per ln N: -0.07 +- 0.11. This neither shows a steady part
nor excludes one of half the q = 3 size. What it does show: my bound on the n-to-n jumps at q = 5 was too
tight, and the decaying-term picture of cycle 3b is wrong.

Summary over the fields (mean of r_K/u over n with sd of the mean; drift of r_K per ln N; the q = 11 row
includes (11,6) from cycle 4, the drift column is from before cycle 4):

     q = 3   n = 5 .. 13 (odd)   -0.0268 +- 0.0010 (fit)     drift -0.32 +- 0.03
     q = 5   n = 4 .. 9          -0.0057 +- 0.0080           drift -0.07 +- 0.11
     q = 7   n = 3 .. 7          -0.0037 +- 0.0112           drift -0.12 +- 0.12
     q = 9   n = 3 .. 6          +0.0051 +- 0.0014           drift +0.015 +- 0.012
     q = 11  n = 3 .. 6          -0.0084 +- 0.0036           drift +0.018 +- 0.015 (n = 3 .. 5)
     q = 13  n = 3 .. 5          -0.0021 +- 0.0071           drift -0.006 +- 0.070
     Z (X34) x = 3e4 .. 5e8      -0.013 .. -0.015 (his eps; one-parameter value 0.0138)

Pooled, unweighted (post hoc; state before cycle 4): q = 3, odd n: -0.0253 +- 0.0012 (5 values); q = 3, even n:
-0.017 +- 0.010 (4); q = 5, 7: -0.0048 +- 0.0064 (11); q = 9: +0.0051 +- 0.0014 (4); q >= 11: -0.0030 +- 0.0023
(17 values, n = 3 .. 5; the 9 with n >= 4: -0.0039 +- 0.0040); all q >= 5: -0.0026 +- 0.0025 (32). A steady part
of the Z size common to the fields with q >= 11 is excluded by this pool at small n; for q = 5, 7 alone it is
1.4 sd away. After cycle 4: q = 11: -0.0084 +- 0.0036 (4 values); all q >= 11: -0.0034 +- 0.0021 (20); all
q >= 5: -0.0029 +- 0.0023 (35).

Cycle 4 (PRED_x33_4, registered 14:15:45: fresh points (11,6), (17,5), (19,5); mean of r_K/u in
[-0.010, +0.010], each |r_K| <= 1.0; a weak test by its own stated power): PASS as registered, after a tool
failure and a rerun.
What happened: (11,6) ran with fqi 14:15:46 .. 14:19:13 and is valid. (17,5) and (19,5) were first run with
fqi, whose FFT work arrays (inherited from X31's fqk.c) have size 16: for q = 17, 19 they overflow. The gates
caught it ((17,5): A0 = -366, sumA - I^2 = -8.1e10, c_tot = -1.4e6); I killed my (19,5) job by PID at 14:24; both
outputs are kept as invalid_fqi_17_5.txt, invalid_fqi_19_5.txt (the second is empty: the job was killed before it
printed). A rerun of (17,5) with fqg.c hit its timeout at
14:46 with no output (timedout_fqg_17_5.txt). After the interruption: fqj.c = fqi.c with those arrays sized 32
(two-line diff), gated at (17,3), (17,4), (19,4), (11,4) against the valid fqg/fqr outputs (identical to the
printed digits); (17,5) ran 16:56:10 .. 16:57:37, (19,5) 16:57:37 .. 17:01:31; verdict 17:01. PRED_x33_4 was not
edited.

     q  n     r_K   u = N I^2/HL4   r_K/u     c_tot  lam_tw_ex lam_diag  gates
    11  6  -0.509      35.66       -0.0143    6.852    2.610    2.140     ok
    17  5  +0.088      24.90       +0.0035    6.714    2.255    2.116     ok
    19  5  -0.148      24.92       -0.0060    6.413    2.229    2.104     ok

P4a: mean of r_K/u = -0.0056, window [-0.010, +0.010]: pass. P4b: every |r_K| <= 1.0: pass. Gates: pass.
What it shows: no more than the registration said it could. The mean of three has an sd of about 0.005 to
0.007, so -0.0056 is about 1 sd from zero and about 1.5 sd from the Z value -0.0138; (11,6) by itself equals the
Z value. Pooled with the earlier points: q >= 11, n >= 5: -0.0034 +- 0.0032 (5 values); all q >= 11:
-0.0034 +- 0.0021 (20 values); q = 11 alone: -0.015, -0.002, -0.002, -0.014 for n = 3 .. 6.

## 6. What this implies for Z (heuristic)

Dictionary: N <-> x (number of positions), n ln q <-> ln x, c units: relative correction c/N to the count of
parallelograms. X34's band residual r(theta, x) = -a(x) (1 - theta), theta = h/x, stands for a relative correction
-2a/x to the count of two parallel pairs (his THEORY_x34, section 4), so his r is half of my c at theta = 0.
X34 numbers below were read from his files (read-only) between 13:42 and 14:10 and checked against his final
RESULTS_x34.md at 16:57. His final summary: the missing term over Z is a fraction eps = 1.3 to 1.5 percent of
the diagonal term D (1.39, 1.40, 1.49, 1.26 percent in four groups of x, 1.45 at two fresh x), with the
arithmetic weight of S(h) and a theta profile close to 1 - theta; in his units r = -0.0030 (ln x - 1)^2. He has
no derivation of eps.

* Which term corresponds. Not the pair level and not the pinned part of the triple level; X34 measured the
  triple cross term over Z directly and found it negligible. It is the connected four-point term: the variance
  of the pair counts beyond Hardy-Littlewood plus superposition (section 2, point 3). X34's r(W) = (true - HL)[sum Q_W^2]/W1 is the same kind of object.
* Size, in three currencies (F_3[t] against Z; the conversions for Z are mine and approximate):
  - slope in the logarithm of the size: relative correction -(0.32 +- 0.03) ln N / N (linear fit, n = 5 .. 13)
    against -(0.20 .. 0.23) ln x / x (X34: a = 0.90 near x = 3e6, 1.37 near 2e8; total slope -0.068 per ln x;
    X29 had -0.071 +- 0.011);
  - in units of one 3-AP term (0.1435 ln x in X34's units, = 2 C2 / (8 prod_{p>2} (1 + 1/(p-1)^3)) ln x):
    1.27 +- 0.12 against 0.47 +- 0.08;
  - as a fraction of the Poisson variance of the pair counts: 0.0268 +- 0.0010 against 0.012 .. 0.015 (my
    conversion: X34's r_tot = -0.28, -0.60, -0.86, -0.91 near x = 1e5, 3e6, 3.4e7, 2e8, divided by
    (ln^2 x - 2 ln x + 2)/4.6). X34 made the same conversion himself with his exact diagonal D (his CYCLES_x34.md,
    post hoc entry of 14:01, read at 14:05): -r W1/D = 1.40, 1.49, 1.26 percent in his three groups above 2^20,
    "nearly constant in x"; his one-parameter value is 1.38 percent (PRED_x34_6, registered 14:03; his final
    file reports 1.45 percent at the two fresh x of that test).
  Z has roughly half of the F_3[t] effect in each currency. The third currency is the one in which both rings,
  analysed independently, come out constant: a fixed fraction of the Poisson (diagonal) term, 2.7 percent in
  F_3[t] over n = 5 .. 13 and 1.3 to 1.5 percent in Z over x = 3e4 .. 5e8: a ratio of 1.9 +- 0.1 between the rings,
  for which I have no explanation.
* Growth. F_3[t] shows no saturation over ln N = 5.5 .. 14.3, and the growth is at least linear in ln N; a
  fixed fraction of the Poisson term (growth like ln^2 N, no constant) fits best. X34's numbers do not separate
  the two forms either: his r divided by (ln^2 x - 2 ln x + 2) is -0.0025, -0.0031, -0.0032, -0.0028 over four
  decades of x, as flat as his straight line in ln x is straight.
* Profile over the separation. A literal 3-AP term would have the band profile (1 - 2 theta)_+ / (1 - theta):
  band slopes -0.246, -0.115, 0, 0 per ln x for coefficient 1. X34 measures -0.107, -0.082, -0.068, -0.049: the
  drift is there for h > x/2, where no 3-AP fits. So the term is not a 3-AP term over Z either. A fixed fraction
  of the Poisson term taken shift by shift would be flat in theta in these units; X34's final profile is close
  to (1 - theta), so over Z the fraction holds for the total and for the arithmetic classes, not band by band.
  F_q[t] has no window edge, so it cannot decide this.
* Profile over the arithmetic of the shift. X34's cycle 3 (PASS, 13:46): per unit of S^2 weight the residual is
  3.2 times larger on the shifts h not divisible by 3 than on those divisible by 3 (class means 1.99, 1.54,
  0.61, 0.50 of the total for none, 5|h, 3|h, 15|h). F_3[t] shows the same direction: 3.2, 1.0, 1.0, 0.75 of the
  total at n = 11 for shifts with 0, 1, 2, 3 of the norm-3 primes dividing them (section 5). In both rings the
  missing term sits preferentially on the shifts coprime to the norm-3 primes, where the parallelogram is
  forced mod 3 (3 must divide the other side, and the four points fill both nonzero classes two by two).
  Expressed per unit of Poisson weight instead (omprof3.py), the F_3[t] residual is much flatter over the
  classes: 0.024(3), 0.015(3), 0.029(3), 0.045(6) at n = 11 and 0.023(8), 0.035(7), 0.018(7), 0.048(9) at n = 9
  for 0, 1, 2, 3 linear factors (total 0.025, 0.029). X34's cycle 4 finds the same over Z: in units of D the
  residual is flat over his four classes (0.48, 0.44, 0.46, 0.36 against 0.78, 0.54, 0.37, 0.22 in W1 units).
* What F_q[t] rules out, and what it does not. A steady negative fraction is absent in F_9 (+0.005 +- 0.001 over
  n = 3 .. 6) and in the pool of the fields with q >= 11 (-0.0034 +- 0.0021, 20 values, cycle 4 included). Field
  by field it is less clear: F_11 gives -0.008 +- 0.004 over n = 3 .. 6 with (11,6) at -0.014, F_13 -0.002 +- 0.007.
  For F_5 and F_7 the residual jumps with n and the mean fraction, -0.006 +- 0.008 and -0.004 +- 0.011, is
  compatible both with zero and with the Z value 0.014;
  my registered claim "no drift at q = 5" failed at (5,9). So the term is not universal in size (F_9 against F_3,
  both of characteristic 3), which means it is not forced by what all these rings share (Hardy-Littlewood
  correlations, sum rules, Riemann hypothesis). Whether it is tied to primes of small norm (F_3: norm 3; Z: 2 and
  3) or only shrinks with q is open; the first reading is a guess, and the factor 1.9 between F_3[t] and Z is an
  observation, not a prediction.
* Consequence for c over Z: c(x) = (pair-level terms, which X34 finds saturated by W = 210) + r(x), with r
  negative and still growing in size; nothing in F_3[t] up to n = 13 suggests that it stops. Extrapolations of
  c(x) should carry both forms, r = 0.41 - 0.068 ln x and r = -0.0029 (ln^2 x - 2 ln x + 2) (X34's units); at
  x = 1e12 they give -1.47 and -2.06. Taken literally, with X34's saturated pair-level value 3.59, c would change
  sign near ln x = 59 (first form) or ln x = 36 (second form); in F_3[t] the same extrapolation puts the zero
  of c_tot (pair level 8.1 .. 9.6) near n = 30 (linear form) or n = 22 (n^2 form). These are extrapolations of
  fitted forms far outside the data, not predictions I would register.

## 7. Rigorous versus heuristic

Rigorous (exact identities, checked numerically to the digits quoted): the pair pinning; the triple pinning
(of the g2-mean only); c_tot = lam_tw_ex + W + O(n^2/N); the vanishing of the real character sum mod t^3 - t at
odd n. Numerical only (brute force, constants not proved; my first derivation had a wrong constant): the class
refinement of the pair pinning. Empirical with a registered test that passed: r_K is small (|r_K| <= 0.45) in the
fields without primes of norm 3 at n = 3 .. 6 (cycle 1); the mean Poisson fraction at three fresh points with
q >= 11 is within +-0.010 (cycle 4, weak). Registered and refuted: r_K = 0.93 - N T3/HL4 at q = 3
(cycle 2); no drift at q = 5 within [-1.0, +0.2] (cycle 3); alternating decaying term at q = 5 (cycle 3b).
Post hoc, untested here: the constant fraction 0.027 of the Poisson term at q = 3 (X34's registered P6 tests the
same form over Z). Heuristic: every statement about why q = 3 is special, and the whole of section 6.

## 8. Protocol notes

* Slip: while gating fqg.c I printed r_K at (9,2), (9,3), (9,4) before anything was registered. Those three
  points are development data and are listed as such; (9,5) was fresh.
* PRED_x33_2 used lam_tw at (3,13) from X31's pair-level file. Its P2b window overlaps X31's unevaluated P7a
  only in [6.3, 6.5]; the outcome 6.354 is inside both. The cycle is a FAIL because of P2a; nothing was rerun.
* PRED_x33_3 was written after the failure of cycle 2 and tests the q != 3 half of the claim, not a repaired
  q = 3 law. PRED_x33_3b was added while the (5,9) job was running (output file still empty); its text quotes
  2.72 for the n = 8 value where 2.68 is right. Both failed and stand as failures. No fresh q = 3 point is reachable ((3,14) would take about 3 hours), so the post hoc description of
  q = 3 stays untested.
* The run of (3,13) was done with fqi.c (a faster loop order than X31's fqk.c), validated at (3,5), (3,8), (3,9),
  (5,6), (7,4) to the printed digits before use.
* I was told never to write to /tmp. Two waits were started as background shell commands; the harness itself
  writes the few lines of their output under /tmp/claude-1000/. My own files are all in the work directory.
* One-process rule: the long jobs ran one at a time (nice 10, ulimit -v 700000 in their own subshell). Several
  gate and analysis runs of under 3 s ran next to a long job; one of them executed ../x31_fastloop/fqk
  (read-only, 2.5 s). No process was killed by pattern. Nothing outside this folder was written.
* Tool failure in cycle 4: I registered q = 17, 19 for an engine (fqi) that I had validated only at q = 3, 5, 7;
  its FFT arrays hold q <= 16. The gates caught the garbage; the points were rerun with the fixed and re-gated
  fqj.c. One job of mine was killed, by its PID. The fqg rerun of (17,5) ran unattended to its own timeout
  (14:46) while I was cut off by the usage limit.
* Registration times are those in the .sha256 files; the text of PRED_x33_4 says "about 14:17", the stamp is
  14:15:45.
* No tool call was denied.

## 9. Files

fqr.c (rows and noise), fqg.c (general finite field), fqh.c, fqi.c (fast variants for (3,13), (5,9)), pairpat.c,
pp2.c, pp3.c (pair-level class sums and the variance identity), classsum.py (brute force), tab.py, reg.py,
posthoc.py, omprof.py, omprof2.py, omprof3.py, epspat.py, verdict1.py .. verdict4.py, fqj.c (fqi with FFT
arrays for q <= 32); out_q_n.txt
(development), val_q_n.txt (fresh), verdict_x33_1_quick.txt, verdict_x33_1_all.txt, verdict_x33_2.txt,
verdict_x33_3.txt, verdict_x33_4.txt, queue.log .. queue5.log (run times), invalid_fqi_17_5.txt,
invalid_fqi_19_5.txt, timedout_fqg_17_5.txt. PRED_x33_1.md, PRED_x33_2.md, PRED_x33_3.md, PRED_x33_3b.md,
PRED_x33_4.md with their .sha256 files.
