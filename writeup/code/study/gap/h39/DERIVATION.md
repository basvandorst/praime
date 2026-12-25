# gapH39: referee report on the "average theorem in outline" for the hyperbola vertex count (loops 405-410)

Object: V(Y) = number of vertices of the lower convex hull of {(a, b): a in (Y^0.41, sqrt Y], b = floor(Y/a) + 1};
claim (h36 section 3): sum_{Y ~ X} V(Y) = c' sum_Y Y^(1/3) ln(A/z) (1 + o(1)), c' = 2^(1/3) (2/pi^2) I = 0.692.

## 1. Scaling statement (P6): the exact criterion depends only on (lam, phi, theta0, s)   [verified: 100 %]
Exact (h36): on lattice line p'a + qb = m the points strictly above the curve are a ≡ m p'^-1 (mod q) in the open interval
((m - sqrt(m^2 - 4nY))/(2p'), (m + sqrt(...))/(2p')). Write m = G + j + phi (G = 2 sqrt(nY), j = 0, 1, ...). Then
  width in spacing units: W^2 = (j+phi)(2G + j+phi)/n^2 = 8(j+phi)/lam + (j+phi)^2/n^2,   lam = 2n^(3/2)/sqrt Y,
  centre offset from x* = G/(2p') in spacing units: (j+phi)/(2n).
Both corrections are O(1/n) = O(Y^(-1/3)) (derived), so the count on line j is #{k : |theta0 + j s + k| < W_j/2} with
W_j = 2 sqrt(2(j+phi)/lam), theta0 = ((m0 p'^-1 mod q) - x*)/q mod 1, s = (p'^-1 mod q)/q, up to threshold events of
probability O(Y^(-1/3)). scaling.py compares the exact criterion with the (lam, phi, theta0, s)-criterion direction by
direction (first non-empty line and >= 2 points): Y = 1e8+7: 974/974 agree, first line agrees 974/974; Y = 1e9+7:
2376/2376 and 2376/2376. P6 PASS. (Computed; the O(1/n) derivation is exact algebra.)

## 2. The direction sum is exact, not a model   [proved, h30/h36; re-checked here]
V(Y) - 1 = #{primitive (q, p'): x* in band, supporting line has >= 2 points} + (band-end terms): the hull edges of a point
set are exactly its supporting lines with two or more points. No independence between directions is assumed anywhere.
So the only approximations in the average theorem are the distribution of (phi, theta0, s), the density of primitive
directions, and the end terms.

## 3. The Riemann-sum step (b)   [sound]
For fixed (q, p'): phi = {-G}, m0 mod q = (floor(G) + 1) mod q, theta0 = {m0 p'^-1/q - G/(2n)}: all functions of G mod 2n
(q | 2n). G(Y) = 2 sqrt(nY), G' = sqrt(n/Y) ~ X^(-1/3) << 1, range over [X, 2X] ~ 0.83 sqrt(nX) ~ X^(2/3) >> 2n. The pushed
counting measure is a Riemann sum with X^(1/3) points per unit of G and density varying by 1 + O(2n/X^(2/3)) per period:
({G}, floor(G) mod 2n) equidistributed with discrepancy O(X^(-1/3)); the indicator is piecewise smooth in (phi, theta0) for
fixed (lam, s); lam varies by sqrt 2 over the dyadic range, smoothly. Sound. The independence of s from (phi, theta0) is
automatic: s is a constant of the direction, (phi, theta0) are uniform for each direction under the Y-average.

## 4. The direction-density step (c) and the Weil step   [sound asymptotically; the SLOW part at finite size]
Hull-edge directions have q = a (lam/2Y)^(1/3), so q runs over [Y^(0.41 - 1/3), Y^(1/6)] = [Y^0.077, Y^(1/6)] for lam ~ 1:
q from 5 to 32 at Y = 1e9, 6 to 46 at 1e10, 8 to 100 at 1e12. Two consequences, both verified:
(i) the exact direction set vs the density (6/pi^2) q dq dsigma: model_dirs.py sums the s-uniform P_edge(lam) over the
    ACTUAL primitive directions (lam <= 200): c'_mod = 0.7026, 0.6992, 0.6966, 0.6946, 0.6939, 0.6933 at Y = 1e7..1e12,
    monotone, +1.5 % at 1e7, +0.7 % at 1e9, +0.3 % at 1e11 above the continuum value 0.692 (tab: I = 2.714, c' = 0.693).
(ii) the shifts s for q <= 10 are rationals with small denominators, far from uniform, and q <= 10 carries 53 % of the
    edges at 1.5e9 and 40 % at 1.5e10 (model_s.py). The theorem's proof produces P^{(s)} per direction (Y-average at fixed
    direction), and the s-uniform I is only the limit. With the actual s per direction (300 and 200 MC samples per
    direction, lam <= 60): c'_mod,s = 0.6923 at 1.5e9 and 0.6912 at 1.5e10, against the s-uniform 0.6947 and 0.6930 for the
    same lam range (the lam > 60 tail adds about +0.0017 to both). So the s-equidistribution replacement costs 0.3 % at
    1e9-1e10 and decays only like the inverse of q_min = Y^0.077 (times a log): the o(1) of the theorem is of order
    Y^(-0.077) log Y for this band. A band (Y^0.45, sqrt Y] would give q_min = Y^0.117 and faster convergence.

## 5. The measured averages: consecutive Y are frozen samples, dyadic random Y confirm the theorem   [the main finding]
For a fixed direction G moves by sqrt(n/Y) ~ Y^(-1/3) per unit step of Y: over 100-200 consecutive Y every indicator is
nearly constant. So h36's consecutive blocks are single effective samples and their sd (0.3 % at 1e9, 0.06 % at 1e10)
measures nothing about the average. Measured (verts_seq.py, strict hull):
| X (consecutive) | count | mean c' | sd/mean | prime vs composite |
| 1e7  | 201 | 0.675 | 4.2 % | - |
| 1e8  | 201 | 0.670 | 1.3 % | - |   (h36)
| 1e9  | 201 | 0.670 | 0.3 % | 0.6701 vs 0.6699 |   (h36)
| 1e10 | 100 | 0.7013 | 0.06 % | 0.7015 vs 0.7013 |
| 1e11 |  50 | 0.6887 | 0.06 % | 0.689 vs 0.6886 |
Non-monotone (P5 PASS: a fit c'_inf + beta Y^(-gamma) is meaningless on these). P1 PASS (0.7013 in [0.690, 0.712]);
P2 PASS (0.06 %); P3 PASS (|diff| <= 0.0003). P4 FAIL: the exact-direction model (0.699, 0.697, 0.695) misses the consecutive
means at 1e8 and 1e9 by 4 %: because those means are not averages (see above), not because the model is wrong.
Random Y uniform in [X, 2X) (random_y.py; the theorem's average):
| X | count | mean c' | se of mean | sd/mean | model, actual s (lam <= 60, + tail 0.0017) | model, s uniform (lam <= 200) |
| 1e8  | 300 | 0.6967 | 0.0007 | 1.9 % | -      | 0.6983-0.6991 |
| 1e9  | 200 | 0.6939 | 0.0006 | 1.2 % | 0.694  | 0.6957-0.6964 |
| 1e10 | 100 | 0.6917 | 0.0006 | 0.9 % | 0.693  | 0.6946-0.6948 |
P7 PASS (0.6939 in [0.686, 0.707]; sd 1.2 % in [0.8, 3]); P8 PASS (0.6917 in [0.684, 0.705]); P9 PASS (0.670 is 2.1 sd below
at 1e8 and 2.8 sd below at 1e9). Registered 8/9 (PREDICTION.txt sha 9bd059fa, 12:28:46; PREDICTION2.txt sha 88bcaf9f, 12:31:17,
both before their runs). The dyadic means agree with the per-direction-s prediction within 0.1-0.2 % (1-2 se) and sit
0.3-0.4 % (3-5 se) below the s-uniform value: the finite-size term is the small-q shift structure of section 4(ii).
The sd across Y (1.9, 1.2, 0.9 %) matches the Bernoulli scale sqrt(V p(1-p))/V (1.9, 1.3, 0.9 % with p ~ 0.25).

## 6. Referee's gap list
1. [needs work] Statement: the proof yields c'(X) = 2^(1/3)(2/pi^2) * (1/#dirs-weighted) sum of P^{(s)}, whose limit is I; the
   rate is O(Y^(-0.077) log Y) for the band exponent 0.41 (section 4). Either state the theorem with P^{(s)} and the limit
   separately, or choose the band so that q_min grows faster. Verified numerically to 0.1-0.2 %.
2. [needs work] The consecutive-Y evidence in h36 section 5 must be withdrawn as evidence about the average (frozen phases);
   replace it by the dyadic random-Y means above. The "flag" (0.670 vs 0.692) is a 2-3 sd fluctuation of one effective sample.
3. [needs work] Tail in lam: P_edge(lam) is 0.0065 at 20.6, 0.0013 at 44.6, 0.0003 at 96 (table); an explicit bound
   (e.g. exp(-c sqrt lam) from the first non-empty line having W >= 1 w.h.p.) is needed for the integral to be a theorem.
4. [needs work] Band ends: edges crossing the band boundary and the "+1"; O(1) per Y, needs one lemma; the direction set
   depends on Y through the band (slope range [1, Y^0.18]).
5. [cosmetic] Threshold perturbations O(1/n) (section 1): verified exact on 3350 directions; the probabilistic bound is trivial.
6. [cosmetic] Primitive-direction count: Moebius error O(N^(1/2+e)) is below the small-q effect already accounted in 1.
7. [scope] Nothing here covers the disc or general curves: the disc's tangent value jumps by ~R^(1/3) per unit radius, so
   the r-average needs Weyl sums (Balog-Deshouillers' territory); the hyperbola's Y-average is the easy case because G'(Y) << 1.
   The general-curve law (section 56) remains a conjecture; the hyperbola average is the provable piece.
8. [none] Prime vs composite Y: no difference (<= 0.0003 in c').

## 7. Verdict
The average theorem for the hyperbola is SOUND in outline: the direction criterion is exact (no model), every Y-dependence
of a fixed direction passes through one slowly varying G, and the Y-average is a Riemann sum. The constant is confirmed
to 0.1-0.2 % by dyadic random-Y means at 1e9 and 1e10 against the exact per-direction prediction; the s-uniform constant
0.692 is the limit, approached from above at a slow rate set by the smallest hull-edge denominators q ~ Y^0.077.
Not fatal anywhere. For a publishable proof: the Riemann-sum lemma with explicit discrepancy, the Weil step with explicit
ranges (or the P^{(s)} statement), the lam-tail bound, the band-end lemma, and the error term made explicit.

Files: PREDICTION.txt/.sha, PREDICTION2.txt/.sha, scaling.py + scaling_out.txt, pedge_tab.py + pedge_tab.json + pedge_out.txt,
model_dirs.py + model_dirs_out.txt + model_mid.txt, model_s.py + model_s_1e9.txt + model_s_1e10.txt, verts_seq.py (copy) +
seq_1e7.txt, seq_1e10.txt, seq_1e11.txt + seq_*.json, random_y.py + rand_1e8.txt, rand_1e9.txt, rand_1e10.txt + rand_*.json.
