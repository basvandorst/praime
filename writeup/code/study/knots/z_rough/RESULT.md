# z_rough: the smooth-rough cross term of the k ~ p Legendre column (24 Dec 2026, 21:50-22:35 UTC)

Setting: primes p = 1 mod 4 in a cell, moduli k = 1 mod 4 odd squarefree with k/x_c in [0.9, 1.1]; column S_k = sum_p (p/k) = sum over
shifts n = p - k of (core|n| / k); smooth = all prime factors of the core <= z (z = 7 unless stated), rough = the rest.
Cross term X = 2 E_k[S_sm S_ro]/P. Training A = [3e5, 4e5) (P = 3920, K = 14033), fresh B = [6e5, 7.5e5) (P = 5554, K = 27182).
Files: rough.py (columns, smooth parts, symbols (q/k), dual X(m) = Re sum_p e(mp/k)), check_gauss.py, analyze.py, intwin.py / intwinB.py
(sieved-integer window j = 1 mod 4 coprime to 210), cells.py, meanshift.py, ladder.py, predict_B.py; logs *_A.log, *_B.log;
PREDICTION.txt (+ sha) written 22:19:43 UTC before any Legendre symbol of a prime of B.

## 1. Gauss expansion (proved, checked)
S_k = (2/sqrt k) sum_{m=1}^{(k-1)/2} chi_k(m) Re sum_p e(mp/k) exactly (4 moduli, 1e-6; check_gauss.log).

## 2. The brief's hypothesis H (dual small-m terms = bias of the rough part along the small characters): REFUTED (A and B, registered R6)
The dual coefficients 2 E[X(m)]/sqrt k are 10.8, 5.3, 1.1, -0.2, ... (A): D_M is a small POSITIVE component in every sign cell
(E[D_7|e] = 4 to 17 on A, 2 to 23 on B), uncorrelated with S_ro (corr -0.01 to -0.04); its projection explains -0.14 to -0.17 of
X = -0.54 (A) and -0.14 to -0.15 of -0.43 (B); in the all-plus cell E[D_7] = +17/+23 while E[S_ro] = -102/-102.

## 3. What the cross term is (computed on A, registered and confirmed on B)
(a) Conditional means. With e = ((2/k),(3/k),(5/k),(7/k)), sum_e Pr(e) E[S_sm|e] E[S_ro|e] 2/P reproduces X on k coprime to 210
    (A: -0.834 vs -0.826; B: -0.674 vs -0.672). The all-plus cell (1,1,1,1) carries 92 % of it (A 0.916, B 0.922; R5 pass):
    there every smooth shift has symbol +1 (S_sm = 238 / 272) and the rough part is -102 / -102.
(b) Thinning law. Cell by cell, the prime conditional means are delta = P/J times the sieved-INTEGER conditional means (j = 1 mod 4,
    coprime to 210): smooth part within 1.7-4.9 % in the five large cells of B (R1 5/5 + shift 0.87 < 2); rough part of the dominant
    cell -102.1 vs delta*(-299.6) = -97.1 (R2 pass). So the primes act as a density-delta thinning of the sieved integers given the
    small symbols of k; the integer quantities are exact (no primes) and derivable by 10d's dual-square expansion.
(c) Column-mean shift. The only systematic departure is a constant shift of the rough part: Delta_ro = E[S_ro^p] - delta E[S_ro^int]
    = -6.36 +- 0.41 (A), -6.72 +- 0.36 (B; 18.7 s.e., R3 pass), the same in every cell; the smooth part shifts by +0.6/+0.9 only.
(d) Decomposition. X = delta * X^int + 2 Delta_ro E[S_sm]/P:
    A: -0.4237 - 0.1095 = -0.533 vs -0.536 measured (0.5 %); B: -0.3443 - 0.0933 = -0.438 vs -0.431 (1.4 %) (R4 pass; pure
    thinning -0.344 underestimates by 20 %, as registered).
(e) The mean shift is the last sieve step. Ladder of delta_z E[S^(z)] (integers coprime to primes <= z): A: 32.1, 32.7, 33.3, 34.8,
    36.7, 39.8 (z = 7..499) then 26.7 for the primes; B: 35.7, 36.4, 36.2, 38.1, 39.8, 41.7 then 30.4 (R7 pass, > 5 s.e.). The
    semiprimes with both factors above 499 (786 of 6340 survivors at B) have a column mean 4 times that of the primes (+0.022 vs
    +0.0055 per j); removing them lowers the mean by 11-13 and produces Delta. Not derived.

## 4. Registered tally (B): R1 6/6, R2 1/1, R3 3/3, R4 2/2, R5 1/1, R6 4/5 (the projection fraction at M = 3 is 35.5 % against the
35 % bound; M = 7, 13, 30 pass), R7 1/1: 18 of 19. Refutation clause not triggered.

## 5. Reading
The smooth-rough cross term is not a dual small-m effect and not local: it is the conditional mean of the rough part given the small
symbols of k, inherited from the sieved-integer window (where S_ro^int ~ -0.4 S_sm^int in the all-plus cell: the character's
periodicity makes the complete window sum small) by a symbol-blind thinning of density delta, plus one first-moment correction
(Delta_ro ~ -6, 20 % of the cross term) that arises in the last sieve step. With 10d (exact integer window) this closes the pair term
of the near field up to Delta_ro: V_1 = Goldbach + square shifts (10a) + local cross terms (10c) + delta * (integer smooth-rough cross)
+ 2 Delta_ro E[S_sm]/P, every piece either derived or exactly computable except Delta_ro.
Labels: 1 proved; 2 registered (refuted); 3a-d computed on A, registered on B; 3e computed; 5 reading.
