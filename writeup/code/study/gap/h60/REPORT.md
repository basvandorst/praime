# gapH60: referee of h59 (integer-Y lemma, Theorem L_hyp, Theorem P); registered hull test

Verdict: publishable after routine fixes. No error found; no step needs a new argument beyond the already-labelled "routine assembly" of the real theorems.

## Step check
- Integer-Y Lemma 1: sound. Mesh delta_v ~ Y^(-1/3) < 1, floor(G) constant inside unit intervals, period q <= sqrt(n) << h_v, drift H/T = o(1) iff H = o(T): consistent with H = o(R^(1/3)).
- Lemma 2 (Kusmin-Landau): sound. |f'| = |c|/sqrt(Y) <= 8QT/R <= 1/2 iff Q <= T^2/16 (R = T^3); monotone; bound R/|c|, divided by H_Y = 2RH gives 1/(H|c|), the window-integral bound. For tiny c the min(1, .) cap is used, as for the integral.
- Theorem L_hyp: sound. Step 0: each (a, m) in N is a divisor pair of m' = am, so |N| <= sum d(m') <= Delta D(Y) <= Y^(1/3). Steps 1-2: gained edges have an endpoint in N (else the line supports P' with >= 2 of its points); lost edge normal realised by a vertex of P outside P', hence in N. Step 3: chord >= 2t on a lattice line of primitive direction holds >= 2 points (spacing t), giving d_u <= (lambda/2 + 1)/t. Step 4: parabola comparison gives alpha^2 <= 2 kappa (Delta_perp + d'_u)(1+o(1)); locality s/x_u << Y^0.26/Y^0.41. Affine bookkeeping: Delta_perp/kappa^(1/3) ~ Delta/Y^(1/3) <= 1 uses Delta <= Y^(1/3); alpha U_z^2 is a constant. Step 5-6 fine.
  Normalisation: the bound is eps_0 Y^(1/3) ln Y with V = 0.09 c' Y^(1/3) ln Y, i.e. relative 16 eps_0. The three range terms: C eta^(4/3) and 0.13 Lambda^(-1/3) (times Y^(1/3) ln Y, independent of Delta) plus (M_0 + 2) Y^(1/3) with M_0 = M_0(eps_0): the bound does not improve as Delta/Y^(1/3) -> 0 and is purely asymptotic. The constants are astronomically weak: for 5 % relative (eps_0 = 0.003) one needs Lambda ~ 6.5e5, M_0 ~ 4e7, ln Y >~ 3e10. The lossy step is the large-lambda range (all edges of P' with lambda > Lambda, perimeter bound) where the truth is P_edge ~ 8/(3 lambda^2). Not an error; worth a remark.
- Theorem P: sound. (a) a bad prime makes its block bad at level delta/2 (L_hyp within a block, mu moves by o(mu)); (b) Chebyshev at level delta/4 after centring by Theorem 1a; bad blocks <= bad integers/Delta since bad blocks are fully bad; (c) Brun-Titchmarsh with Delta = Y^(1/4): 8 Delta/ln Y; (d) Huxley for theta > 7/12. No equidistribution of primes in blocks is needed. Shifted set p + h: same. No circularity.

## Registered test (PREDICTION.txt, sha e2e40d1d..., 16:26:05 UTC, before the run)
Own code hull_test.py (monotone chain on (a, floor(Y/a)+1), a in (Y^0.41, sqrt Y]), Y_0 = 2e9, mu = 1682.
| sample | mean V | sd |
|---|---|---|
| 200 random reals in [Y_0, Y_0 + 1.2e5] | 1685.2 | 22.1 |
| 200 primes >= Y_0 (span 4300) | 1676.7 | 22.0 |
| 50 consecutive integers from Y_0 | 1637.5 | 3.2 |
C1 ratio 0.9950 in [0.99, 1.01]: PASS. C2 fraction off 5 %: 0 (max deviation 3.0 %): PASS. C3 int sd / real sd = 0.146 < 1/3: PASS.
Caveat on C1 (also for h59's own table): 200 consecutive primes span ~4300 integers = 3.4 Y^(1/3), i.e. 2-4 decorrelation lengths (h57: full decorrelation at 2 Y^(1/3)); the 0.5 % offset is at the block-to-block scatter (1.3 %), not a 3.8-sigma effect. A prime test with independent blocks should sample primes spread over the whole window.

## Routine fixes
1. State in Theorem L_hyp that the bound is asymptotic with eps_0-dependent threshold Y_0(eps_0) and does not depend on Delta; add the remark on the constants.
2. Lemma 2: state the min(1, .) for |c| < 1/H explicitly.
3. In Theorem P (a) write the level bookkeeping: bad prime at delta => block integers at delta/2 - o(1) >= delta/4.
4. In the numerics, sample primes across the window (independent blocks), or state the effective sample size.
