# Candidates from EXPERIMENTS.md (10-18 Dec 2026)

Paths are relative to writeup/code/study/prereg/.

## (a) FINDINGS.txt candidates

1. HL twin irreducibles at fixed q = 2 hold to 0.1-0.3 % at degree 26-29, for 7 shifts. (RESULTS.md, E1)
2. Over F_q[t], the total HL twin error over all shifts is q/(q-1)*base, not 0: two truncations (h = 0, degree cut). The full Euler product is identically 1. (ronde4/RESULTS.md section 6)
3. F2 twin error variance: kappa(n) = 4 - (20+16*Sigma)/n + O(1/n^2), Sigma = sum_{N>=2} phi(N)/(2^N-2) = 1.2290890. A one-parameter fit read 8.1-8.8 instead of 9.92. (ronde4/RESULTS.md section 12)
4. The fluctuating part of kappa (kappa_sr = 2 + F(n)) is fixed by L-function zeros of moduli of degree <= 12; out of sample n = 28: 1.95840 predicted, 1.95735 measured. (ronde5/k_zeros/REPORT.md)
5. Odd q: kappa_inf = 1/2, c(q) = 3/2 + 1/(q-1) + sigma(q); unordered pairs have variance half the mean in every characteristic. (ronde5/g_cq/REPORT.md)
6. The "3/N per four-tuple" over F2[t] is six pairs times the mean pair excess 1/(2N), from sum_{g!=0} S(g) = N - n/4 - 1/2. (nacht/x31_fastloop/RESULTS_x31.md)
7. All-orders truncated-sieve model (HLc) predicts consecutive-prime residue biases blind at 1e18-1e19 within sampling noise, 53-1004x closer than pair-level LOS. Honest measure vs pair tail to infinity: 18-409x. (nacht/x25_paper_v2/PAPER_consec_v2.md)
8. HLc at z = 2003 also predicts the joint law of consecutive gaps blind to 1.5e19 (lag-1 corr -0.012233 vs -0.012200); z = 113 is too small for gaps. (nacht/x30_gaps/RESULTS_x30.md)
9. Over Z the four-point per-tuple excess c is not a constant: 3.4 at small h/x, 1.9 at large; total 3.00 -> 2.71 from 4e6 to 2e8; c = 3 rejected chi2 30.6 > 16.8. (nacht/x29_cbands/SUMMARY_x29_by_main.md, x23_crace/RESULTS_x23.md)
10. A residual energy deficit of 1.0-1.4 % of the diagonal lives only in windows near the origin (intact to y = x/4, gone from y = 2x); a random-sieve null control through the same pipeline gives -0.008 +- 0.035 %. (nacht/x36_distributie/RESULTS_x36.md, x35_null/RESULTS_x35.md)
11. Primes are 15-20x more rigid than random sieves in the bilinear energy: a sieve realisation decorrelates within two octaves, the primes keep their value over 14. (nacht/x35_null/RESULTS_x35.md)
12. Möbius energy: kappa -> 1 with |kappa-1| <= 25/sqrt(x); no c analogue because W1 = 0. (nacht/x19_chowla/RESULTS_x19.md)
13. Method: fake 3.8 % excess from summing (1-2/Q)/(1-1/Q)^2 in floating point near Q = 2^53; use log1p. (RESULTS.md E1)
14. Method: exact-rationality hits come in PGL2(F2) orbits of 6; count clusters, register a quad-precision second stage. (ronde5/hd/RESULTS.md, nacht/NIGHT.md lessons)
15. Method: a null control on synthetic sets where the theory is exact separates pipeline bias from a property of the primes. (nacht/x35_null/RESULTS_x35.md)

## (b) FACTS.md candidates

1. Sum rule over F_q[t]: sum_{deg h<n} [A(n,h) - S(h) I^2/q^n] = (q/(q-1)) I^2/q^n + O(q^(n/2)). Status: computed (q = 2,3,5,7,11); "essentially a theorem", maybe folklore.
2. sum_{g!=0, deg g<n} S(g) = q^n - n - q/(q-1) (odd q). Status: computed (14 fresh (q,n), dev <= 1.3e-4).
3. kappa(n) = 4 - (20+16 Sigma)/n + O(1/n^2), Sigma = 1.2290890286918814. Status: derived, assuming four-point HL over F2 (conjecture); checked on exact data.
4. C3 * C-hat = 1/16 and S0^2 Y(1) = 1 over F2[t], from sum_d [sum_k I(d) 2^(-dk)/k - 1/d] = 0. Status: proved (identity from zeta of F2[t]).
5. Odd q: kappa_inf = 1/2, c(q) = 3/2 + 1/(q-1) + sum_{N>=2} phi(N)/(q^(N-1)-1); c(3) = 2.896597974081. Status: derived; measured q = 3 to +-0.22.
6. Composition parity law, q = 2^r, L' = A^2: lambda(F(L)) = lambda(F)^d chi(k b0 + b1 s(F) + l(F'/F mod R^2/rad R)). Status: proved (referee-checked, 6,440 L, 0 failures); novelty pending Kim-Koepf 2010.
7. AL_q: L = b + sum a_i x^(2^i), e >= 3: lambda(F(L)) = +1 for all monic F, all even q. Status: proved.
8. Law R: mu(h^4 + a^2 + t b^2) = (-1)^m s_c(h mod b) under 4m + 4 deg b >= 3 deg c - 1. Status: proved under condition; special case of Conrad-Conrad-Gross 2008.
9. Golden law for t^4+t+1: |pi(n;chi)|^2 n^2/2^n -> 4, golden^2, golden^-2 by n mod 5. Status: proved exactly (a^2 = (2 + zeta5^e + zeta5^-e) b in Z[zeta15]).
10. d1 = (3/4) c1 = (3/8)(1 - phi(q)[a=b]) in the second-order consecutive-prime bias; R_3(h) ~ (9/4) h log^2 h. Status: d1 heuristic; R_3 literature (De la Bretèche arXiv 2410.02480 Thm 1.1).

## (c) Contradictions between files

1. Dutch artifact Bf1MEZ1KHa2Pebr8xWgBkp swaps W4b: "voorspeld 2,70152, gemeten 2,70307"; NIGHT.md and w4b_fourpoint/verdicts.txt: predicted 2.70307, measured 2.70152.
2. Round 3 has ronde3/PREREG.md but no results anywhere.
3. ronde5/PREREG.md lists H, I, J; no verdict files exist for them (only g_cq, k_zeros, n_galois, hd reports).
4. ronde4 C5 / sections 5, 7: kappa_F3 -> 0.67, F2/F3 ratio = square of the doubling. ronde5 G: limit 1/2, one factor 2 (sampling artefact).
5. ronde4 section 10 "c cannot be derived" -> corrected in 10b; section 11 b = 5/4 -> section 12 b = 1.2493381; section 13 kappa_sr precision (0.34) -> 3.4e-4 after H.
6. HLc ratios: main session said "60-80x"; corrected 19-25 (round 1) and 53-66 (round 2) for q = 7; overall 19-78 / 53-1004 vs LOS1; honest PAIRinf 9-31 / 18-409.
7. X24's "new constant 3/8" was already proved (De la Bretèche 2024).
8. Origin value of eps: 1.38 % (X34), 1.20 % (exact sum L^2), 0.96 % (realised diagonal); X34 headline 1.3-1.5 %.
9. X1 attributed the excess to prime powers ~6.5/sqrt(x); REVIEW_ANGLES measured the prime-power term flat at 0.185-0.196 W1.
10. W5a census torsion zeros (orders 619-2875) were limit_denominator false positives (W7b correction).
11. X27 "5.1 sigma" vs honest 3.1-4.1 sigma; X28 then removed the K common-mode basis (K_th 1.771 vs frozen 1.825).
