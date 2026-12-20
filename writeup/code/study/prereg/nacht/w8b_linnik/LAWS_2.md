# W8b Linnik in F2[t]: LAWS_2 (registered 2026-12-17, before any D = 17 or D = 18 observation exists)

Round-2 training: everything in LAWS_1 plus the D = 13..16 test data (now training) and train2/ (extended
engine linnik2.c on D = 12..16: cross-degree covariances, skewness). Test sets (do not exist yet):
- D = 17: all 7710 prime moduli: `linnik2 27 17 irr` -> test2/irr_17.txt
- D = 18: 400 random prime moduli: `linnik2 28 18 irrsample 400 18` -> test2/irr_18.txt (same moduli as the
  model-only run pred/model_18.txt, `linnik2 28 18 modelsample 400 18`).
Model-only predictions: pred/model_17.txt (`linnik 27 17 model`), pred/model_18.txt, summary pred/predictions2.txt.
Code: linnik2.c sha256 73ee33b035cc38c6ad059eb51c23dc84c515ec9909fa26ac0291dd7046071d5a (model and observation
columns byte-identical to registered linnik.c on D = 13..16; adds modes irrsample/modelsample, CV, SKEW);
permod.py 736f3282a325f4bddc8b24770b77c1be6c4a1cf86a03312d0b5c3c951edec1e3; cv.py 8e118f29...; predict2.py ce3904a8...

## M1 (cross-degree covariance law, new; Hardy-Littlewood with exact singular series)
For prime m of degree D and D <= k < k' (degrees of primes), over the unit classes a:
    Cov_a(N_k(a), N_k'(a)) = -mu_k delta_{k'-D} / k',  mu_k = I'(k)/Phi,
    delta_j = 2^j - sum_{h monic, deg h = j} S(h) = 1, 2, 0.6685, 1.3370, 1.0082, 0.9058, 1.0978, 0.9740 (j = 0..7)
(independent of k; delta_j -> 1 is the trivial zero u = 1 of every character, all characters being even at q = 2).
Clause: the mean over moduli of Cov * k'/mu_k equals -delta_{k'-D} within +-0.02 (D = 17) and +-0.04 (D = 18
sample) for every pair 0 <= k-D < k'-D <= 7 that the engine measures (k' <= M(m) in every modulus).
Training D = 16: max deviation 0.012 over 28 pairs.

## M2 (variance law, carried) mean VR_{D+j} = 1 - I'(k)/Phi + (I(k)/2^k)(2^j - A_j) within +-0.0015 for j = 3..7
(where measured in every modulus); exact (|diff| < 2e-5 per modulus) for j = 0, 1, 2.
Predictions D=17: j3 .76680 j4 .71404 j5 .68134 j6 .65565 j7 .62434; D=18: .77770 .72715 .69506 .67010 .63929.

## M3 (tail deficit of ST, extrapolated geometrically in D from D = 13..16)
Deficit d_j = 1 - (mean obs E_{D+j}) / (mean ST E_{D+j}).
D=17 bands: d3 in [0.0020, 0.0046], d4 in [0.0084, 0.0196], d5 in [0.0276, 0.0644], d6 in [0.065, 0.20].
D=18 bands: d3 in [0.0016, 0.0038], d4 in [0.0065, 0.0153], d5 in [0.022, 0.052], d6 in [0.057, 0.171].
ST means: D=17 n=20 47159.840, n=21 17932.323, n=22 2779.845, n=23 70.109; D=18 n=21 100390.174, n=22 40408.127,
n=23 6953.279, n=24 215.668. ST remains the best of U, S1, S3, KT, ST at every j = 2..6 (both D).

## M4 (Linnik degree)
D=17: modal M = 24 = D+7; number of moduli with M = 25 in [250, 430] (ST alone: 411.5); none with M >= 26.
D=18 (400 sampled): modal M = 25 = D+7; number with M = 26 in [45, 100] (ST alone: 88.2); none with M >= 27.

## M5 (per-modulus law: the modulus's own second moments decide its empty count)
Per sigma-orbit representative, corr over moduli between obs E_{D+j}(m) and the per-modulus second-moment
model (uniform mean, variance from that modulus's own measured VR_k(m) and Cov(k,k')(m), binomial-matched
P(T = 0); permod.py) lies in: j = 3 [0.70, 0.85], j = 4 [0.48, 0.68], j = 5 [0.15, 0.45] (D = 17).
And |corr(obs E_{D+j}, ST E_{D+j})| < 0.06 at j = 3, 4, 5 (local structure m mod Q3 does not tell moduli apart).
Training D = 12..16: 0.735-0.778, 0.507-0.594, 0.193-0.332; ST corr in [-0.046, 0.035] for D >= 13.

## M6 (Frobenius link, sharpened after D = 13..16 gave 1.0042, 1.0045, 1.0047, 1.0041)
Matches P(m,a) = P(m,a^2) over the ST expectation: in [1.002, 1.008] for D = 17 (expectation 165930898.5).

## M7 (exact laws carried) G classes get no prime of degree D, D+1; sigma pairs have identical histograms.
