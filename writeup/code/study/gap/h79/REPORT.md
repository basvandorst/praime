# gapH79: referee of LOCATOR_THEOREMS_25DEC.md (loops 600-603)

Scripts: check_thm1.py (Theorem 1, own code, no hull), check_next.py (compiled winpar `next` vs sympy; window property),
consts.py (s_31, F(h), zeta constants, ln(A/z), Lemma 3.3 recomputed from the (lambda, phi) model with mpmath dps 30).

## Findings (severity: wrong / unproved-as-proved / unclear / fine)

1. WRONG (text of the route of Theorem 1, section 1). "tau(m) = 2 D_half(m) + floor(sqrt m) summed over m <= Y splits off the
   square term, which cancels between the two endpoints up to perfect squares in the window (handled separately in the code)."
   The square term is sum_d mu(d) floor(sqrt(Y)/d) = sum_{n <= sqrt Y} sum_{d | n} mu(d) = 1 for EVERY Y, so it cancels exactly
   in the difference of the two endpoints; nothing is handled separately in the code (window_parity in winpar.c has no square
   term). Replacement: "...splits off the square term sum_d mu(d) floor(sqrt(Y)/d) = sum_{n <= sqrt Y} sum_{d|n} mu(d) = 1,
   the same at both endpoints, so it cancels exactly in the difference." Theorem 1 itself: recomputed on 300 random (p, h),
   p in [1e6, 1e9], h <= 1000 (PP by sympy.factorint, D_half by the numpy hyperbola sum, all squarefree rows with differing
   floors, mean 26 rows) and exhaustively for p < 400, h < 40: 0 mismatches.

2. WRONG (Corollary G, operation count). "ln(A/z) = 8-9 there" and "430-490 h^(1/6) p^(1/3)". In the program's band
   z = 2(2N)^(1/3) + 1, A = sqrt N: ln(A/z) = 3.68, 4.45, 5.22 at N = 1e12, 1e14, 1e16 (theory band N^0.41: 2.49, 2.90, 3.32).
   Replacement: "with ln(A/z) = 3.7 to 5.2 in the program's band at 1e12 to 1e16 this is 200 to 280 h^(1/6) p^(1/3)".
   Consistency: measured ops per query at 1e12 = 7.7e6/3.86 = 2.0e6; 54 x 6.5^(1/6) x 1e4 x 3.68 = 2.7e6 (F_p = 1.9 instead of
   F(6.5) = 2.22 brings it to 2.3e6). With 8-9 the formula would give 6e6, contradicting the data. Same error in h67 DERIVATION line 61.

3. UNPROVED-AS-PROVED (Corollary G, proof of the vertex form, rows s >= 2). Two gaps.
   (a) "for each fixed s" is fine but needs one sentence: the bad integers Y' at scale p/s^2 come in blocks of Delta' =
   (Y_0/s^2)^(1/4) by L_hyp at that scale; each block pulls back to s^2 Delta' consecutive p; Brun-Titchmarsh gives
   <= 8 s^2 Delta'/ln Y_0 primes per block; total <= 8 beta H/ln Y_0 as before (Theorem 1b needs H/s^2 >> sqrt(Y_0)/s, true for fixed s).
   (b) "the rows beyond any fixed S contribute O(S^(-1/3)) of the total by Theorem 2.2" is a MEAN statement over uniformly
   placed windows, not a statement at almost every prime, and the exponent is wrong: the tail of F beyond S >= sqrt h is
   (6/pi^2)(3/5) h S^(-5/3), relative size O((sqrt h/S)^(5/3)); for S < sqrt h it is not small at all (the windows here have
   h <= j(31#) = 58, recalled, so S must exceed 8). At a given prime the surviving rows s > S are the square divisors s^2 | n
   of the n in the window, whose number is not bounded (tau(n) = p^(o(1))). What is needed and true: (i) a deterministic
   bound V(N), B(N) << N^(1/3) ln N for every hull (state and label; Andrews/Barany-Larman type, or the perimeter bound of
   L_hyp), (ii) the mean over primes p of the window of #{s > S : s^2 | n, n in W} weighted by s^(-2/3): Brun-Titchmarsh in
   progressions mod s^2 for s^2 <= H^(1-eps) gives << h/(S^(5/3) ln Y) relative... i.e. O(S^(-5/3)) of the prime count; for
   s^2 > H^(1-eps) the integer count H/s^2 + 1 summed to sqrt(2Y) gives h(H^((1+eps)/2) + sqrt Y) = o(H/ln Y) since theta > 1/2;
   then Markov: for all but o(1) of the primes the tail rows cost O(S^(-2/3)) of mu after letting S -> infinity slowly.
   Replacement label until written: "vertex form proved modulo routine assembly for the rows s <= S, any fixed S; the tail
   s > S needs the deterministic hull bound and a Brun-Titchmarsh count of square divisors in the window (sketched, not written)".

4. UNCLEAR (Theorem 2.2 text). "the asymptotic form is within 0.2 % from h = 100": recomputed F(6.5) = 2.221441,
   F(10) = 2.486514, F(20) = 2.862318, F(100) = 4.019925, F(1000) = 6.246774 (sum to 2e6 plus the analytic tail);
   asymptotic 2.18854 h^(1/6) - 0.679706 is off by 4.0 %, 1.9 %, 2.2 %, 0.38 %, -0.09 %. Replace "0.2 %" by "0.4 % at h = 100
   and 0.1 % at h = 1000". Constants confirmed: (6/pi^2)(18/5) = 2.188538 (sum (18/pi^2) S^(1/3) plus tail (6/pi^2)(3/5) h S^(-5/3)
   at S = sqrt h: (6/pi^2)(3 + 3/5)), zeta(2/3) = -2.447581, zeta(4/3) = 3.600938, ratio -0.679706; sign and derivation right.

5. FINE (Lemma 3.3). Recomputed from the model formulas E(lambda, phi), P_edge(lambda, phi) by nested mpmath quadrature with
   the substitution lambda = u^6 and splits at all kinks: int_0^8 lambda^(-1/3) E = 11.22891837943257834, int_0^8 lambda^(-1/3)
   P_edge = 2.58376502408928011, Delta = 8.64515335534329824 (all digits of the manuscript); 10.8 + G-piece and the [0, 2]
   closed form 1.904881262361839 also reproduced. I_B = 11.357673, C_B = 2.301546, c'_B = 2.899766, B/V = 4.187130, c' = 0.692543.
   Item 2 of the lemma (lambda > 8) is correct but terse: the first non-empty line is either an earlier line with W < 1 (then
   N = 1) or the first line m1 with W >= 1, where W_{m1}^2 = W_{m1-1}^2 + 8/lambda < 1 + 8/lambda < 2; and m1 = 0 is impossible
   for lambda > 8 since W_0^2 <= 8/lambda < 1. Suggest adding this sentence.

6. FINE (Theorem P constants). Chebyshev at level delta/4 gives beta = 16 Var/(delta^2 mu^2); Brun-Titchmarsh 2 Delta/ln Delta
   = 8 Delta/ln Y_0 at Delta = Y_0^(1/4); primes in bad blocks 8 beta H/ln Y_0; divided by H/ln Y_0: 8 beta = 128 delta^(-2) Var/mu^2.
   Var/mu^2 << T^(-1/252) with T = Y^(1/6) gives Y^(-1/1512). Delta = Y^(1/4) <= Y^(1/3)/D(Y). All consistent with h59.

7. FINE (procedure and query law). winpar `next p` on 200 random p in [1e12, 1e12 + 1e8]: 200/200 equal sympy.nextprime;
   mean queries 3.81, 0.1637 per unit gap. 134 windows at p ~ 1e6-1e9 enumerated: exactly one 31-rough integer each, parity of
   the cleaned prime-power count equals [p + d_i is a prime power], 0 violations; the code's perfect_power test then removes
   proper prime powers. s_31 = 13271040/86822723 = 0.1528522, 1/s_31 = 6.5423. Telescoping statement is right.
   Minor: the clause band is [0.14, 0.165] in h67 PREDICTION.txt, not "0.153 +- 0.013"; 0.1662 misses by 0.0012.

8. FINE (registered table). All 30 entries agree with h67 REPORT/DERIVATION; clause summary 15/21 agrees.

9. UNCLEAR (labels). Status table row "Floor x^(1/3) in the hull class: proved (affine invariance)": section 38 is a
   registered 4/4 statement plus the vertex law; "proved" should read "proved within the hull-walk class as defined in section 38,
   given [VT]". Row "Theorem 1: 0 mismatches to 1e20" fine. The "8675 primes to 1e14" count and "registered 33/33, 5/5 (sections 18, 46)"
   were not re-checked.

10. Citations (recalled, my confidence): Polymath 4 arXiv 1009.3956 / Math. Comp. 81 (2012) [high]; Montgomery-Vaughan,
   Mathematika 20 (1973), 2y/ln y [high]; Huxley, Invent. Math. 15 (1972) 7/12 [high]; Baker-Harman-Pintz, Proc. LMS 83 (2001)
   0.525 [high]; van der Corput, Math. Ann. 89 (1923) exponent < 2/3 [high]; Huxley 2003 131/208 [high]; Bombieri-Iwaniec,
   Ann. Sc. Norm. Pisa 13 (1986) [high]; Duke-Friedlander-Iwaniec, Invent. Math. 115 (1994) [high for existence, medium for the
   range quoted]; Harvey, Math. Comp. 90 (2021) x^(1/5) [high]; Barany, Bull. AMS 45 (2008) [high]; Balog-Deshouillers 1999 [medium];
   Filaseta-Trifonov [high for method]. Jacobsthal j(31#) = 58 [medium].
