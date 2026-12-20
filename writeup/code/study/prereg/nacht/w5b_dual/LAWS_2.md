# W5b dual primes: LAWS_2 (registered 2026-12-17, before computing mob.c at L >= 27)

New statistic: Moebius functions in both worlds. mu_Z(N) (integer Moebius), mu_F(f) (F2[t] Moebius: 0 if
gcd(f, f') != 1 or f' = 0, else (-1)^r with r = Berlekamp count of irreducible factors). Universe: odd N of length L.
Training: L = 12..26 (train/mob_21_26.txt and the L <= 20 screen). Test: L = 27, 28, 29, exhaustive, mob.c
(sha256 below), statistics by mob_ana.py (sha256 below).

B1 (F2-Moebius sign of f is blind to integer primality of N): z_A = (sum_{N prime} mu_F(f) - P * E_Zrough[mu_F]) /
   sqrt(#{N prime, f squarefree}), E_Zrough weighted by 1/ln N over N coprime to odd q <= 127. |z_A| <= 3 at L = 27, 28, 29.
B2 (integer Moebius of N is blind to F2 irreducibility of f): z_C = (sum_{f irr} mu_Z(N) - I * E_Frough[mu_Z]) /
   sqrt(#{f irr, N squarefree}). |z_C| <= 3 at each test L.
B3 (cross-world Chowla, no local bias expected because both Moebius sums vanish in every residue class to leading order):
   z_X = sum_all mu_Z(N) mu_F(f) / sqrt(#both squarefree). |z_X| <= 4 at each test L
   (training: z_X = -0.32, +0.97, -0.40, -3.34, -0.08, -1.74 at L = 21..26; the L = 24 value is the one outlier seen).
B4 (aggregate): sum of z_A^2 + z_C^2 + z_X^2 over L = 27, 28, 29 <= 27.88 (chi2_9, p = 0.001).
