# W8b Linnik in F2[t]: LAWS_1 (registered 2026-12-17, before any D >= 13 observation exists)

Training: all prime moduli D = 8..12 (30/56/99/186/335 moduli) + 60 random composites per D (train/).
Test: all prime moduli of degree D = 13, 14, 15, 16 (630, 1161, 2182, 4080), primes listed to degree 27;
composites: `linnik 27 D comp 60 D` (60 random reducible m, seed D). Nothing with D >= 13 has been observed;
pred/model_*.txt are model-only runs (`linnik 27 D model`: no prime is ever reduced mod m in that mode,
verified identical model columns vs the full run at D = 12).

Code fixed at registration (sha256):
- linnik.c 7e74bf554ebaf9e236d80d0bd32f632dab35ac92830aecceb3b9474ee4ca071b
- analyze.py 1628fa0faa86b18aca56e2904745fd1ced8ee94627f191539ed75cf81eb81a4d
- checktrain.py 2674c1cafdcee5b300fa12ea623b74420e26b93ce7c0a88a2840a31c7db47877
- predict.py 04821da0ed496b9842315fb15e7764d085e2a63ace9bf323ecfd2e30fa298213

Notation: P(m,a) least degree of a monic irreducible == a mod m; M(m) = max_a P(m,a) (Linnik degree);
E_n(m) = number of unit classes with no prime of degree <= n; j = n - D. G = classes a == 1 mod t(t+1).
I'(k) = number of degree-k irreducibles not dividing m (Moebius). Phi = 2^D - 1 for prime m.

Models (all use the exact class assignment of primes of degree < D, which are their own residues):
- U: each class gets 2^j candidates of degree D+j, each prime with probability I'(k)/(Phi 2^j), independent.
- S1 / S3: local sieve. Candidates a + m q (q monic, deg j) coprime to Q1 = t(t+1) / Q3 = product of all
  irreducibles of degree <= 3; each survivor prime with one probability per degree normalised to I'(k).
- KT: uniform, but the class count T_n(a) = sum_{k=D..n} N_k(a) has the variance predicted by Hardy-Littlewood
  with exact F2[t] singular-series sums: Var N_k = mu_k (1 - A_j/k), Cov(N_k, N_k') = -mu_k delta_j'/k' (k < k'),
  A_j = 2^j - sum_{0 != h, deg h < j} S(h) = 1, 2, 4, 4.6685, 6.0055, 7.0136, 7.9195, 9.0173, 9.9913, 11.0063
  (about j + 2 for j >= 4), delta_j = A_{j+1} - A_j; P(T = 0) from a binomial matched to mean and variance.
- ST (main model): S3 class means + KT total variance (within-class dispersion set so the class average of the
  total variance equals the KT value).

I expect ST to win. Training (D = 9..12): ST has the smallest absolute error of all five models at every
j = 2..6, but ST overestimates the deep tail: obs/ST at j = 3: .975 .982 .987 .991, j = 4: .903 .905 .926 .952,
j = 5: .51 .59 .80 .83 (rising with D).

## L1 (exact; proofs: P + P' for two primes of equal degree in one class is divisible by t(t+1) m)
(a) For prime m, no G class contains a prime of degree D or D+1 (0 hits in every test modulus).
(b) Every class contains at most one prime of degree D, D+1, D+2, so the class variance ratio
    VR_k = Var_a N_k(a) / mean equals 1 - I'(k)/Phi exactly at j = 0, 1, 2 (|diff| < 2e-5 in every modulus,
    output has 5 decimals).
(c) sigma: t -> t+1: least-degree histograms of m and sigma(m) identical in 100 percent of pairs.
(d) Reciprocal law (exact, proof: P* = t^k P(1/t) and t -> 1/t is an isomorphism F2[t]/m -> F2[t]/m*):
    N_k(m, a) = N_k(m*, t^k iota(a)), iota(a) = a(1/t) in F2[t]/(m*). Checked for 10 prime m of degree 13,
    k = 13..17, all classes: 0 exceptions.

## L2 (variance law, Hardy-Littlewood with exact singular series; the Keating-Rudnick (D-1)/k form is wrong at q = 2)
For j = 3..6 (each k <= M where the engine measures it), the mean over prime moduli of VR_{D+j} equals
1 - I'(k)/Phi + (I(k)/2^k)(2^j - A_j) within +-0.003. Predicted values (pred/predictions.txt):
D=13: .70930 .64663 .61098 .58277; D=14: .72536 .66703 .63076 .60422; D=15: .74119 .68390 .64962 .62281;
D=16: .75428 .70001 .66602 .64015 (j = 3, 4, 5, 6). Training |diff| <= 0.0026 for D >= 10.
Also (D-1)/k (Keating-Rudnick rank) misses by more than 0.02 at j = 3 for every D.

## L3 (empty classes, mean over prime moduli of degree D)
Predicted means (ST; U S1 S3 KT for comparison), from pred/predictions.txt:
D=13: n=16 ST 2050.46 (U 2692.66, S3 2082.86), n=17 563.55, n=18 48.40, n=19 0.381
D=14: n=17 4589.12, n=18 1398.25, n=19 143.51, n=20 1.624
D=15: n=18 10111.36, n=19 3348.75, n=20 402.74, n=21 6.169
D=16: n=19 21948.09, n=20 7832.78, n=21 1077.19, n=22 21.557
(a) ST has the smallest absolute error among U, S1, S3, KT, ST at every j = 2..6 with ST mean >= 0.05, each D.
(b) obs < ST at every j = 3..6 with ST mean >= 0.05, each D.
(c) obs/ST in [0.985, 1.000] at j = 3; [0.93, 1.000] at j = 4; [0.75, 1.000] at j = 5; [0.30, 1.000] at j = 6
    (j = 6 only where ST mean >= 1).
(d) at fixed j = 4 and j = 5, obs/ST is nondecreasing in D over D = 13..16 (allowance 0.005 for noise).
Counting error: sd of the mean of obs is below 1 percent of ST at j <= 5 for all D (var(obs - ST) <= ST in
training, N/2 independent moduli since sigma pairs are identical).

## L4 (Linnik degree M(m), prime moduli)
ST distribution (expected number of moduli): D=13: 19: 430.2, 20: 199.8; D=14: 20: 228.8, 21: 931.8, 22: 0.3;
D=15: 21: 4.6, 22: 2173.3, 23: 4.1; D=16: 23: 4036.1, 24: 44.0.
(a) Modal M: D=13: 19, D=14: 21, D=15: 22, D=16: 23 (so M = D+6 or D+7 for the bulk; far below 2D).
(b) mean M in [ST mean - 0.30, ST mean + 0.05]: ST means 19.3172, 20.8032, 21.9998, 23.0108.
(c) max over moduli: no modulus with M >= D + 9 for any D; for D = 16 between 1 and 60 moduli have M = 24 = D+8.
(d) mean M under ST closer to obs than under U and S3 for each D.

## L5 (composition of the last classes)
Share of G among classes empty after degree D+3 and D+4 is within +-0.01 of ST:
D=13 .2245 .2225; D=14 .2287 .2272; D=15 .2325 .2315; D=16 .2352 .2344.

## L6 (Frobenius link a -> a^2, exploratory, training ratio 1.003 .007 .0125 .0076)
Number of classes with P(m,a) = P(m,a^2), summed over prime moduli, divided by the ST expectation (same model,
per-class least-degree distributions, independent across a and a^2): in [1.000, 1.020] for each D = 13..16.
ST expectations: 842691.3, 3114847.2, 11704959.9, 43856678.4.

## L7 (reciprocal pairs) Least-degree histograms of m and m* (m != m*) are identical in < 3 percent of pairs.

## L8 (composites, 60 random reducible m per D, exploratory)
(a) S3 closer to obs than U and S1 in the sample mean of E_n at every n = D+1..D+4.
(b) mean M over the composite sample < mean M over prime moduli of the same degree.
