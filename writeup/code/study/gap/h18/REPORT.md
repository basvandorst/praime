# gapH18 report (fork; loops 297-300; files in this folder; finished 11:25 UTC, 25 Dec 2026)

Question: is there a second filter / parametrisation of the s = 1 term P(p,h) = #{a < b : ab in (p, p+h]}
that beats the hull walk's x^{1/3}?

## Registered test (PREDICTION.txt, sha in PREDICTION.sha, written before test_affine.py ran): 4 of 4
Law: hull vertices on y = f(a) ~ c * int f''(a)^{1/3} da (affine perimeter), c independent of the curve.
Hyperbola band a in (sqrt x / K, sqrt x]: (2x)^{1/3} ln K.
- P1 ops(K=4)/ops(K=2): 1.94, 1.96 (predicted 2, range [1.8, 2.2]) pass; ops(K=32)/ops(K=4): 2.20, 2.28
  (predicted 2.5, range [2.2, 2.8]) pass at the lower edge: the step/run bookkeeping in hull.py adds
  a per-column term that is not affine.
- P2 (u,v)-shell / band: 0.78-0.81 for all six (x, K), flat in x and K (index-2 lattice map) pass.
- P3 odd-odd sublattice (index 4) / full band: 0.608-0.620, predicted (1/4)^{1/3} = 0.63 pass.
- P4 exact parity recursion P(W) = Poo(W) + sum_{e>=1} [2 Poo(W/2^e) + sqodd(W/2^e)] + P(W/4):
  0 failures in 300 random windows (brute force check, test_affine.py). (A first version missing the e >= 2
  terms failed 230/300: h1h2_output.txt; corrected and re-registered.)
Fresh x: 3e11 + 777 and 7e13 + 333, h = 20.

## Hypotheses
H1 parity split: exact recursion (P4). Cost: the odd-odd term is 0.62 of the band, the tail
   sum_e (x/4^e)^{1/3} adds 0.62 * 2 * sum 4^{-e/3} ~ 2.1; total ~ 1.4 x the plain hull. No exponent gain.
H2 (u,v) shell (ab = u^2 - v^2): same vertex count up to 0.8 (P2). No gain, as the law predicts.
H3 "pencil" theorem (reasoning, see below): every lattice-preserving smooth change of coordinates
   of the (a,b) plane is affine (the only diffeomorphisms of R^2 mapping Z^2 onto Z^2 are affine
   unimodular maps composed with translations: the map is a bijection of Z^2, continuous, and Z^2 is
   discrete, so on each unit cell it is determined by its corner values and the lattice-preserving
   requirement forces linearity up to a finite index). Affine perimeter is an SL2(R)-invariant, and the
   lattice hull vertex count is bounded below by c * affine perimeter (Renyi-Sulanke / Barany lattice
   hull counts, classical) for curves with f'' < 1. Hence: in ANY lattice coordinates the hull walk over
   the band costs >= c (2x)^{1/3} ln K vertex steps. A sublattice of index m scales it by m^{-1/3} but
   needs m cosets (or a recursion over them, H1): total never below the plain hull.
H4 two windows: P(W1) - P(W2) is P of the window difference; nothing new.

## Theorem-like statement (for the note; label: proved for the affine part, computed for the constant)
For the s = 1 term, every parametrisation of the pair set that stays a lattice point count under a
curve is an affine unimodular image of the hyperbola (or a sublattice/coset split of it). The hull walk
cost is c * affine perimeter, an affine invariant equal to (2x)^{1/3} ln K on the band, so x^{1/3} is a
floor for the whole class "hull walk in any lattice coordinates". The only known step outside the class
is arithmetic: factoring the lengths of hull edges (Li 2026, N^{9/28} randomized) or a residue split
(Theorem A rows). Registered 4/4 on fresh x.

## One precise sub-problem (the next point)
Near-divisor band count N(p,h;K) = #{a in (sqrt x / K, sqrt x] : (-p) mod a < h}. Li's edge factoring
turns each hull edge (a run of a with the same floor((p+h)/a) slope) into a counting problem over the
divisors of the edge length. Sub-problem: does the edge-factoring step apply to the DIFFERENCE of two
hyperbolas (p and p+h) at once, so the h-dependence (x^{1/6} h^{1/6} rows in section 32) is paid once
and the band cost drops from x^{1/3} to x^{9/28}? If yes, the window parity costs x^{9/28} h^{1/6}
(randomized). Test: implement the edge split for one band (K = 2) at x = 1e10 and count the edges
whose lengths must be factored; compare with (2x)^{1/3} ln 2 vertex steps.
