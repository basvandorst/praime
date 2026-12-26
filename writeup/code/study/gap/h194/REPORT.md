# Referee report on GAP_25DEC.md sections 232-234 (h194, 26 Dec 2026)

Sources checked: references/BourgainWatt_1709.04340v1.txt Section 5 (equations (5.1)-(5.15)), references/LiYang_2308.14859.txt (3.1)-(3.2), writeup/code/study/gap/uprof/ (PREDICTION.txt, uprof.py, hprof.py), writeup/code/study/gap/h185/NOTE.md Section 5, writeup/code/study/gap/h191/NOTE.md Lemma P. Own scripts: ref_fft.py, ref_fft2.py, ref_fft3.py (outputs ref_fft*.json), grids 2^20-2^22, gamma = 1e-4 and 1e-6.

## Section 232 (frame): correct, one exponent typo

- Labels I(a/q) are intervals of the single function F, assigned by the arcs J_k of F', minor arcs R <= q <= 3H: matches BW text before (5.6). Correct.
- Both summation indices of the inner sum are on the frequency side: BW (5.8) gives L/K of size H/N, so l is the harmonic (size H) and k the Poisson dual (size N). The vector y(k,l) = (l, lk, l sqrt k, l/sqrt k, l/sqrt k^3) is as quoted. Correct.
- Coefficients: BW's D carries beta_{a/q} (|beta| < 1) on the label side and alpha_{k,l} on the frequency side; the first spacing norm A_p of (5.13)-(5.14) is taken with specific {0,1}-valued tilde-alpha, but Li-Yang (3.1) bounds G_q for arbitrary |a_kl| <= 1, so arbitrary bounded frequency coefficients are admitted. Correct.
- Second spacing count B(A,Q;V): label pairs with |x_j - x'_j| E_j < 1 for j = 1..4, E = (2L, 4LKV, 3L sqrt K, 2L/sqrt K, ...). Correct.
- TYPO: 232 writes the weighted bound as (sum|beta|^2)^{1/2} |C|^{1/2-1/p} (...)^{1/p}. BW (5.12) reads D << |C|^{1-2/p} (R^{-8} H^4 N^2 Q^2 V B A_p)^{1/p}; with Cauchy-Schwarz over labels the |C|^{1/2} of |C|^{1-2/p} = |C|^{1/2} |C|^{1/2-2/p} becomes (sum|beta|^2)^{1/2}, so the exponent is 1/2 - 2/p, not 1/2 - 1/p. At p = 4 the two agree, which is why nothing downstream depends on it.
- Lemma P: the objection is right. In BW's D the p-th power is of the (l,k) double sum per label I(a/q); h191's chain takes the fourth power of single-h sums over labels (h,r,I), which is Huxley's chain for a different (worse) exponent. In BW's frame the merged weights become G_h(k mod h, gamma_j), a product of a frequency factor and a label factor only on the small-R part R^2 <= h/gamma. Forms (a)-(c) are stated correctly; (a) is not available with h inside (beta_j would depend on the frequency index h). Agreed.

## Section 233: refuted by 234, agreed; nothing to add

## Section 234 (registered test and the wall): conclusion right, four numbers wrong

1. R = 0 term. hprof.py and uprof.py use |FFT(e(-ha))(R)|/(2 pi h) for all R. The true coefficient is w(h,R) = (2 pi i h)^{-1} (delta_{R,0} - FFT(e(-ha))(R)); at R = 0 this is (2 pi h)^{-1} |1 - int e(-ha)| = 0.032 (h = 1, gamma = 1e-4), 0.007 (gamma = 1e-6), not 1/(2 pi h) = 0.159. Every per-h mass in 234 carries a spurious + 1/(2 pi h). Corrected per-h l^1 masses (gamma = 1e-6, grid 2^22, converged to 4 digits between 2^20 and 2^22):

   h        1      3      10     30     64     114    200    300
   234      0.43   0.32   -      -      -      -      0.14   -
   true     0.277  0.277  0.278  0.276  0.245  0.186  0.141  0.114
   (gamma = 1e-4: 0.329 0.329 0.304 0.186 0.124 0.087 0.060 0.046)

   So the mass is flat to h = K0/4 (K0 = 114.5) at 0.277, even flatter than 234 says; "the same at both gamma" is true to 16 % (0.329 vs 0.277), not exactly. The box total changes by sum_{h<=N} 1/(2 pi h) = 0.86, i.e. 0.70 K0 becomes 0.67 K0: unchanged in substance.
2. "sum_R w(h,R) = Phi_h(0) = 0 exactly": Phi_h(0) = (e(-h gamma) - 1)/(2 pi i h), modulus 1.0048e-4 = gamma at gamma = 1e-4 (measured, all h). Negligible, not zero.
3. Pointwise bound: |Phi_h| = |2 sin(pi h delta)|/(2 pi h) <= delta <= max delta = 1.43/K0 (measured 1.428/K0 at gamma = 1e-4, sup|Phi_1| = 1.42/K0). 234's "<= 2 delta" is loose by 2 but true; the trivial bound per harmonic with the sharp constant is 1.43 X/K0 = 1.25 Y^{1/3}, 234's 0.88 Y^{1/3} uses 1/K0. Mean delta = 0.79/K0 (both gamma): one hit per 1.3 K0 points, so "one point in three" per window of length K0/3 should read "one in four" (K0/3 x 0.79/K0 = 0.26).
4. Small-R share (R^2 <= h/gamma) of the per-h mass, 234: "2/3 at h = 1 to 0.9 at h = 64". True (gamma = 1e-6): 0.29 (h=1), 0.42 (3), 0.59 (10), 0.72 (30), 0.77 (64), 0.74 (114), 0.67 (200); gamma = 1e-4: 0.53, 0.66, 0.78, 0.73, 0.60, 0.46, 0.35. At h = 1 the small-R mass scales as 0.86/sqrt(K0) (0.175 at K0 = 24.7, 0.080 at K0 = 114.5), i.e. it DEcreases with K0, against 233's gamma^{-1/12} growth. The sawtooth-normalised cost h x m_small(h) nevertheless rises to its maximum 0.19 K0 at h between K0 and 2 K0 (0.177 K0 at h = 300, gamma = 1e-6; 0.193 K0 at h = 64, gamma = 1e-4), because the window sqrt(h/gamma) reaches K0^2 there and swallows the cell structure. So 234's conclusion stands with 0.2 K0 in place of 0.3 K0: the small-R part of the frequency-side route costs a constant times K0 and the withdrawal of 233 (i) is right.
5. Windows count 3X/K0 = 2.62 Y^{1/3} per block of length X at the top: correct.

Verdict: 232 holds (fix the exponent 1/2 - 2/p); 233 withdrawn as 234 says; 234's identification of the wall (triangle inequality in the R direction, l^1 0.28-0.33 against sup 1.43/K0, ratio 0.2-0.23 K0) holds with the corrected numbers.
