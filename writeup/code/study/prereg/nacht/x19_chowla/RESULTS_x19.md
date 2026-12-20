# X19 results: the correlation energy of mu and lambda (Chowla side)

Written 2026-12-18 about 01:10 UTC by agent X19. Directory: /home/bas/tien-experimenten/nacht/x19_chowla.

## Verdict in a few lines

* kappa_f = T/D with T = sum_{1<=h<x} R(h)^2, D = (Q^2 - Q)/2 the exact n = m diagonal, for f = mu, lambda
  and their odd-n restrictions. Chowla kills the HL term, so there is no T3, T4 or c W1/D analogue
  (W1 = 0 identically). The derived law is kappa = 1 + (exact square-tuple piece) + O(x^(-1/2)).
* That law holds blind at all 8 new x (2^23 .. 2^28): |kappa - 1| <= 25/sqrt(x) everywhere, so there is no
  order-one excess and no per-tuple constant of the F_2[t] type. Over Z, mu has no analogue of c.
* The O(x^(-1/2)) remainder has structure. z = (kappa - 1) sqrt(x) was negative at all 68 x from
  36864 to 2^25, for each of mu, mu_odd, lam, lam_odd (272 values), near -7 to -9 for mu. A registered
  constant-z law passed blind in round 1 (2^23-2^25) and was then rejected in round 2 (2^26-2^28):
  z_mu = -7.0, -4.2, -2.1 and z_mu_odd = -7.3, -1.5, +1.9. So it was a long excursion (about 10 octaves)
  of a slowly varying z(log x), not a law. The random-multiplicative-function model (RMF, no fitted
  constant, z = 0 +- 3) failed its registered round-1 test narrowly and passed round 2. RMF paths do show
  multi-octave excursions, only shallower and shorter.
* The two lower-order structures I could derive are both too small to explain it: Mertens/1-over-zeta
  smallness of partial sums gives O(1/x) (Parseval plus a simulation), and the square tuples give
  +0.06 x^(-1/2) for mu. No derivation of the size of z was found. The constant-z law was empirical and failed round 2.
* Liouville: the parity structure is not like Lambda's four-point structure. lambda has a large
  deterministic positive square-tuple piece (+8.6 x^(-1/2), every tuple with abcd a square contributes +1),
  yet its z is negative too (-3 to -6), and drifting toward 0 at large x.

## 1. Setup, engines, gates

* brute.c: direct O(x^2) T, plus exact square-tuple counts by kernel collision (small x).
* fftmu.c: exact T from int|F|^4 = (1/L) sum_k |F(k/L)|^4 (|F|^4 is a trig polynomial of degree 2x - 2,
  so L >= 2x points are exact), inverse FFT to the integer R(h). Checks at every x: R(0) = Q,
  sum_h R(h) = (M(x)^2 - Q)/2, sum_h N2(h) = D, T(direct) = T(Fourier).
* blind.c (round 1) and big.c (round 2, class-by-class decimation, length-2^24 FFTs, segmented sieve).
* Gates: brute = fftmu at x = 64, 1024, 4096 (exact integers); blind.c = fftmu at 2^20 (T_mu =
  201679915320); big.c = blind.c at 4194304 (all four sequences) and 25000000 (mu, mu_odd), to the
  integer. Unmodified energy5 at x = 4194304: kappa 0.262459914 (matches).
* Null models by Monte Carlo (rmf.c, var.c): Rademacher signs on the same support; random multiplicative
  functions (RMF: eps_p random, mu-type and completely multiplicative lambda-type).

## 2. Theory (question 1)

Exact (rigorous):
1. T - D = 2 sum over (h, unordered {n,m}, n != m) of f(n)f(n+h)f(m)f(m+h). For squarefree entries
   mu(a)mu(b)mu(c)mu(d) = mu(ker abcd); for lambda the product is lambda(abcd). So every tuple whose
   product is a square contributes exactly +1: T = D + 2 S_sq + (non-square tuples). n = m is the only
   other pairing; the "m = n + h" coincidences are 3-point terms mu(n)mu^2(n+h)mu(n+2h), not diagonal
   (they are diagonal only when n(n+2h) is a square, impossible for squarefree n, possible for lambda;
   they are included in S_sq).
2. D_mu = (Q^2 - Q)/2 exactly, Q the squarefree count; the squarefree pair densities
   N2(h) = #{n: n, n+h squarefree} sum exactly to D, so all mu^2(n)mu^2(n+h) structure is inside D.
3. sum_h R(h) = (M(x)^2 - Q)/2. Through the mean of R it changes kappa by (M^2 - Q)^2/(4xD) = O(1/x).
4. int|F|^2 = Q is fixed, so suppressing |F|^2 on major arcs of measure W (what 1/zeta does at a/q with
   small q) raises int|F|^4 by about 2Q^2 W: kappa changes by +O(W) = +O(1/x) for bounded denominators.
   The Mertens fluctuation, the analogue of X15's dev term, is therefore negligible here.
5. For random signs on the same support, E T = D exactly and Var T = 16 N4 + 4 N3: sd(kappa) = C x^(-1/2),
   C = 2.2-2.4 measured (Rademacher), 2.9-3.5 (RMF, which adds the dilation couplings
   mu(pn) = -mu(n)).

Heuristic (Chowla as RMF):
6. E_RMF T = D + 2 S_sq. Exact counts: 2 S_sq sqrt(x)/D = 0.17, 0.12, 0.087, 0.060 for mu
   (x = 2^10, 12, 14, 16; decaying), 7.2, 8.3, 8.8, 8.5 for lambda (not decaying).
7. A Mertens model (Rademacher with drift -gamma M/Q, gamma = 5.75, so M^2/Q is about 0.08 as for mu)
   gives z = 0 +- 2.3 (x = 2^18, 12 runs): confirms item 4.

Parameter-free prediction (M0): kappa = 1 + 2 S_sq/D + N(0, (3/sqrt x)^2). For mu this is
kappa = 1 + O(x^(-1/2)); nothing beats it at order one, and it is the "trivial prediction" of the brief.

## 3. Known data (not blind, x <= 7.9e6)

| log2 x | 10 | 12 | 14 | 16 | 18 | 20 | 22 |
|---|---|---|---|---|---|---|---|
| kappa_mu | 1.6116 | 1.2072 | 1.0504 | 0.97887 | 0.97732 | 0.99263 | 0.99567 |
| kappa_lam | 0.8250 | 0.8830 | 0.9597 | 0.97908 | 0.98320 | 0.99615 | 0.99882 |
| z_mu | +19.6 | +13.3 | +6.4 | -5.4 | -11.6 | -7.6 | -8.9 |
| z_lam | -5.6 | -7.5 | -5.2 | -5.4 | -8.6 | -3.9 | -2.4 |

* On a grid of 8 x per octave, 2^16 <= x < 2^23 (56 x), every z is negative for all four sequences:
  mu mean -9.2 (range -13.4..-5.4), mu_odd -9.2, lam -5.8, lam_odd -7.2. RMF at the same x: mean 0,
  sd 2.9 (2^16, 100 runs), 3.1 (2^22, 12 runs). At registration I argued that consecutive octaves
  correlate only about 0.35 under RMF, so 7 octaves at about -3 sigma reject RMF. The RMF paths in
  section 6 show more memory than that, so this known-data case was overstated.
* Small x: mu has a positive excess (kappa 1.6 at 2^10) that falls through 1 at about 2^15. In z units it
  drifts from +20 to -9 and then stays.
* Where it lives (diagnostics at 2^18-2^20): (a) random signs on blocks of length <= x/64 restore
  z = 0 +- 2, blocks of x/8 partly keep it: the effect needs sign coherence over the whole range;
  (b) smooth weights (sin, C-infinity bump) keep it: not a cut-off effect; (c) it is spread over the
  circle, not concentrated at small-denominator rationals (spectral split by nearest a/q, q <= sqrt x);
  (d) twisted versions mu chi_3, mu chi_4 (= mu_odd up to a frequency shift), lam chi_4 show it too;
  (e) flipping the sign of mu on the multiples of one small prime p moves z by up to 45 units (p = 7 at
  2^18) and by much less at 2^20: the tuples with an odd number of multiples of p carry deterministic
  sums of 10+ RMF sigma that nearly cancel in mu itself; (f) RMF with eps_p = -1 for small p and random
  for large p (or the reverse) gives huge z (10^2-10^5): mu's near-zero z is a cancellation across all
  primes at once.
* Same quantity over F_2[t] (W3b law V1, ratio R(n) = sum C^2 / sum 2 N2): in units 2^(-n/2) it is
  -1.9, -1.3, -10, -6.7, -6.8, -10.9, -5.0, -2.2 (n = 14..21), then +2.0, +14.8, +14.8, +6.4, +12.3
  (n = 22..26). Also O(x^(-1/2)) with amplitude about 10, but changing sign. What transfers: "Gaussian
  with exact variance" (order one: kappa -> 1) and the dilation couplings (here mu(pn) = -mu(n),
  the analogue of W3b's law X). The PGL2(F_2) symmetries do not exist over Z.

## 4. Registration and data timestamps

* REG_x19.md, PRED_x19.json, verdict19.py, blind.c, mkpred.py: sha256 in REG_x19.sha256, chmod a-w,
  mtime 00:45:19 UTC. Round-1 blind data: data/blind_*.txt, 00:45:36 to 00:47:21 UTC (all after).
* REG2_x19_20261218.md, PRED2_x19.json, verdict2_19.py, big.c, mkpred2.py: sha256 in REG2_x19.sha256,
  chmod a-w, mtime 00:49:59 UTC. Round-2 blind data: data/b2_*.txt, from 00:51:01 UTC (all after).
* sha256sum -c of both files: OK at verdict time.

## 5. Round 1 (blind: x = 2^23, 1.2e7, 2^24, 2.5e7, 2^25)

z (kappa) per x:

| f | 2^23 | 1.2e7 | 2^24 | 2.5e7 | 2^25 |
|---|---|---|---|---|---|
| mu | -6.54 | -6.48 | -8.01 | -9.54 | -6.76 |
| mu_odd | -6.83 | -5.93 | -7.61 | -3.65 | -5.01 |
| lam | -0.14 | -2.34 | -5.29 | -2.79 | -3.74 |
| lam_odd | -1.78 | -2.58 | -5.72 | -1.79 | -1.77 |

kappa_mu at 2^25 = 0.998833323, kappa_lam = 0.999354415.

* L1 (order-one law, |kappa - 1| <= 25/sqrt x): PASS.
* L2 (sign law): PASS for both families (20 of 20 z negative).
* M0 (RMF, no fitted constant): Moebius family mean z -6.64 < -6.06: FAIL (as predicted in advance;
  the margin is small because the rule was made conservative against full correlation). Liouville: PASS.
* Race (chi2, 5 points): mu M1 2.99, M3 5.01, M0 31.0, M2 139.3; mu_odd M3 1.14, M1 5.32, M0 19.4,
  M2 123.3; lam M1 2.77, M3 4.52, M0 6.0, M2 29.0; lam_odd M3 1.56, M0 5.56, M1 10.65, M2 101.3.
  M2 (kappa - 1 = -c/log x, a slowly decaying "c-like" excess) fails 3 sigma for all four: rejected.
  M1 and M3 pass everywhere, no decisive winner. Headline rule (M1 passes for mu and mu_odd and beats
  M2 by > 9): CONFIRMED, but M3 is not excluded.

## 6. Round 2 (blind: x = 2^26, 2^27, 2^28)

z (kappa) per x:

| f | 2^26 | 2^27 | 2^28 |
|---|---|---|---|
| mu | -7.03 | -4.19 | -2.13 |
| mu_odd | -7.30 | -1.50 | +1.90 |
| lam | -2.79 | -2.30 | -0.82 |
| lam_odd | -6.37 | +0.88 | +0.83 |

kappa_mu(2^28) = 0.999870132, kappa_mu_odd = 1.000116258, kappa_lam = 0.999949740,
kappa_lam_odd = 1.000050845.

* R1 (order-one law): PASS (largest |kappa - 1| sqrt x is 7.3 against the bound 25).
* R2 (sign law): FAIL for both families (mu_odd +1.90 at 2^28; lam_odd +0.88, +0.83).
* R3 (chi2, 3 points): mu M3' 2.21, M0 7.80, M1' 8.14; mu_odd M3' 3.41, M0 6.41, M1' 15.9 (M1' fails
  3 sigma); lam M1' 1.00, M3' 1.12, M0 2.13; lam_odd M0 3.41, M3' 5.14, M1' 8.37.
* R4 (headline, pooled Moebius family): Delta = chi2(M3') - chi2(M1') = -18.4: "z decays". The
  constant-z law M1 that round 1 confirmed is rejected by the round-2 rule. Liouville: Delta -3.1,
  UNDECIDED.
* R5 (M0, RMF): PASS for both families (mean z -3.37 Moebius, -1.76 Liouville).

Post hoc (not registered, no weight): the RMF paths themselves have long excursions. Seven paths
(real mu plus 6 RMF draws) on 4 points per octave from 2^14 to 2^22 (data/path.txt): RMF sd of z
1.9-3.0, lag-one-octave autocorrelation 0.04-0.55, excursions of one sign lasting 3-4 octaves at
|z| up to 6. Real mu: sd 4.75, mean -7.0, and one excursion at -5 to -13 lasting about 10 octaves
(2^15.5 to 2^26) before z climbs back to about 0 by 2^28. My statement in REG_x19.md that consecutive
octaves "correlate only about 0.35" understated the RMF memory, so the known-data case against M0 was
weaker than claimed there. What stays true: the mu excursion is about twice as deep and two to three
times as long as anything in the 6 RMF paths, and the same kind of long-wave z appears over F_2[t]
(negative for n <= 21, positive for n >= 22, amplitude 10-15 in the same units).

## 7. Answers

Q1. What Chowla plus known structure predicts, with no fitted constants:
kappa_f = 1 + 2 S_sq/D + R_f(x), with
* D = (Q^2 - Q)/2 exact (it contains all the squarefree pair densities mu^2(n)mu^2(n+h));
* S_sq the tuples whose product is a square (each contributes exactly +1). Measured: 0.06 x^(-1/2) for mu
  (decaying), +8.6 x^(-1/2) for lambda (not decaying, up to 2^16);
* Mertens / 1/zeta (the analogue of X15's dev term): O(1/x), proved up to the Parseval heuristic for
  major arcs and confirmed by an OU simulation; it is not an x^(-1/2) term;
* R_f(x) = O(x^(-1/2)) with no deterministic part predicted (RMF: mean 0, sd about 3 x^(-1/2)).
Blind status: the order-one part (kappa -> 1, no excess) PASSES at all 8 blind x (2^23 to 2^28). Nothing
beats the trivial prediction kappa = 1 + (exact diagonal pieces) in a registered blind test. The one
structure I found beyond it (a negative z of about -8 from 2^15 to 2^26) passed round 1 and then failed
round 2: z came back to about 0 (and positive for the odd restrictions) by 2^27-2^28.

Q2. An excess analogous to c: none. Over Z, c multiplies W1 = 2 sum S(h)^2 w, and for mu the singular
series is 0, so W1 = 0 identically. A per-tuple constant c'/N (the F_2[t] Lambda form) would give an
order-one offset in kappa. Blind bound: |kappa - 1| <= 9.6/sqrt x at every new x, and |kappa - 1| <= 1.2e-4
at 2^28. If there is a per-tuple effect it is of size N^(-3/2) (z = -8 means a mean four-point
correlation of about -12 x^(-3/2) per tuple) and it does not keep its sign. From W3b (q = 2) what
transfers: Gaussian behaviour with the exact diagonal variance (kappa -> 1), the dilation couplings
(mu(pn) = -mu(n), W3b's law X), and, empirically, a long-wave O(x^(-1/2)) remainder of amplitude about
10 that changes sign once (n = 22 over F_2[t]; between 2^27 and 2^28 for mu_odd over Z). The PGL2(F_2)
symmetries have no counterpart over Z.

Q3. Liouville vs Moebius. lambda's parity structure does not behave like Lambda's four-point structure.
Lambda has order-one HL terms (T3 + T4 + c W1/D about -0.74 at 4.2e6) and the c W1/D excess. lambda has none of
these: kappa_lam -> 1 like mu. Its one exact extra piece, the square tuples (abcd a square, not
necessarily squarefree), is positive and about +8.6 x^(-1/2). Yet lambda's z is negative at every x computed,
2^10 to 2^28 (-10.4 to -0.14), and the odd restriction turns positive at 2^27. So the non-square tuples of lambda
carry a negative sum of about -10 to -14 x^(-1/2) at 2^14-2^22, larger than mu's. That is not what RMF-lambda
predicts (mean about +5 at 2^16, +1.6 at 2^22). In the registered tests lambda behaved like mu: L1 and
round-1 sign law PASS, M2 rejected, M1 vs M3 undecided.

## 8. Rigorous vs heuristic

Rigorous: the identities in section 2, items 1-3 and 5 (exact diagonal, square tuples contribute +1,
window identity, random-sign variance formula), the exactness of the engines (integer T, cross-checked by
three independent methods and a brute force), all data values.
Heuristic: the Parseval/major-arc argument that the Mertens term is O(1/x) (supported by the OU model);
treating RMF as "Chowla"; chi2 that ignores the correlation between nested x; the RMF null's sd (Monte
Carlo, 6-200 draws, heavy tails for lambda).
Empirical, failed: the constant-z law M1 (confirmed in round 1, rejected in round 2).

## 9. Caveats

* All x share their small n (nested data). The 5 + 3 blind points per sequence are far from independent,
  and the long memory of z in log x makes this worse than chi2 assumes.
* The round-1 M0 FAIL was by a small margin (-6.64 against -6.06). Read together with round 2 and the
  RMF paths, the fair summary is "mu sat at the edge of the RMF range for about 10 octaves", not "RMF is
  refuted".
* T is exact. The engines are cross-checked to the integer at x up to 2.5e7. At 2^26-2^28 the double
  FFT error is about 1e-12 relative in I4, far below the 1e-6 effect sizes.
* Liouville square-tuple counts are exact only up to 2^16; beyond that I assumed +8.6, unchecked.
* No mechanism for the size or shape of z was found. The flip and partial-RMF experiments show it comes
  from near-cancellation of large class sums over all primes, which is where a theory would have to start.

## Files

REG_x19.md / PRED_x19.json / verdict19.py / verdicts19.txt (round 1); REG2_x19_20261218.md /
PRED2_x19.json / verdict2_19.py / verdicts2_19.txt (round 2); *.sha256; engines brute.c, rh.c, fftmu.c,
blind.c, big.c, var.c, rmf.c, ou.c, blk.c, spec.c, wt.c, flip.c, epsmix.c, sq.c, path.c; energy5_orig.c
(gate); data/ (known: k*.txt, fine.txt, train_*.txt, rmf*.txt, var_16_20.txt, path.txt; blind:
blind_*.txt, b2_*.txt; logs blind_queue.log, b2_queue.log).
