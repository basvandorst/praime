# Round 3: three experiments in parallel. Pre-registered 2026-12-11, before any code ran.

S1  Primes in short intervals near 1e10. Non-overlapping windows (n, n+h] covering [1e10, 1.2e10),
    h = round(lambda * ln 1e10) for lambda = 1, 2, 4, 8. Measure mean and variance of the prime count per window.
    Poisson (Gallagher, Cramer) predicts variance/mean = 1.
    Montgomery-Soundararajan (under Hardy-Littlewood) predicts variance/mean = 1 - (ln h - B)/ln x,
    B = 1 - gamma - ln(2 pi) = -1.4151, x = 1.1e10 (window midpoint).
    PASS: for all four lambda, |observed - MS| <= 0.05 and observed <= 0.95.

S2  Three consecutive primes with the same last digit, primes > 5, up to x = 1e6 .. 1e10 (decades).
    Markov prediction from pairs: M3 = sum_a P(a,a)^2 / P(a), with P from the observed pair and single shares.
    Prediction: the observed share of triples (a,a,a) is below M3 at every decade (extra repulsion beyond pairs).
    PASS: 5 of 5 decades.

S3  Consecutive gaps (g1, g2) of primes up to 1e10.
    (a) Symmetry: N(a,b) and N(b,a) differ by < 1% for every pair a != b <= 30 with both counts >= 1e5
        (Hardy-Littlewood constants are reflection-symmetric).
    (b) Repulsion: N(6,6) is below the independence value N(6)^2 / N, and so is the diagonal sum
        sum_{g in 6,12,18,24,30} N(g,g) versus sum N(g)^2 / N.
    PASS: (a) and (b).
