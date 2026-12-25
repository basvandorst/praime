# z_offset1: the class-1 +1 % offset of the 10l pair-sum model

Registered: PREDICTION.txt (sha in PREDICTION.sha, 03:51:52 UTC 25 Dec 2026, before any Legendre symbol of x_c = 640000).
Model: pairsum_sq.py (= z_ladderform/pairsum_final.py with argv NOSQ: drop family elements n = k + s c m^2 that are perfect squares, and
count them; windows a0.3, a1.0, L; level 31 + primes). Measurement: measure_cell.py (unchanged) -> meas_G.json. Verdict: verdict.py -> verdict.txt.

## 1. Candidates on the training/registered cells (integers, level 31)
(a) Zero-symbol elements (gcd(n, k) > 1): the model's k-averaged local factor 1 - 1/(q+1) for q | m, q unsieved, IS the probability that
    q does not divide k, so pairs with a zero element are already modelled as 0 (derived). Only the diagonal differs: the data computes
    S^2 - J_sm, and sum chi^2 = J_sm - Z, so data = pairs - Z. Z/J_sm = sum_{q > z} 1/(q(q+1)) = 0.0290, 0.0061, 0.0014 at z = 7, 31, 113;
    relative effect on own_sm = delta (J_sm/J)(Z/J_sm) ~ 4.5e-4, 9e-5, 2e-5. Negligible (computed). Same for the primes (p | k only if p is a
    prime factor of k in the window: at most one or two elements).
(d) Diagonal convention: apart from the Z term above, the data's -J_sm cancels sum chi^2 exactly; no mismatch (proved).
(c) Cross-core tail: own_sm is defined on the cores c | 210 in both model and data; there is no tail; the "small cross-core pairs" are inside
    the model. Not applicable.
(b) Perfect squares among the family elements: n = k + s c m^2 = t^2. The sieved reference EXCLUDES perfect squares and primes are not
    squares, but the model counted them as elements with symbol +-1 and generic local factors. Share of elements (pairsum_sq.py counts):
    cell F class 1: 0.39 %, 0.35 %, 0.31 % (a = 0.3, 1, L); class 3: 0.03 %, 0.02 %, 0.04 % (k = 3 mod 4 is not t^2 + m^2, and t^2 + c m^2
    with c even, m odd needs c = 2 mod 4). Cell G class 1: 0.30 %, 0.27 %, 0.32 %; class 3: 0.08-0.10 %.
    Effect on cell F (model - measured, level 31): class 1 +0.64 %, +0.74 %, +0.82 % with squares -> -0.03 %, +0.19 %, +0.36 % without;
    primes +0.85 %, +1.26 %, +1.08 % -> +0.17 %, +0.70 %, +0.59 %. Class 3 unchanged within 0.2 %. The square elements remove about
    0.6-0.7 points of the offset, i.e. about 2 x their share, as expected for pairs (sq, e') that the model counts and the data lacks.

## 2. Registered test, never-used cell x_c = 640000 (verdict.txt)
Clause I (level 31 within 0.5 %): class 1 3/3 (-0.15 %, +0.24 %, +0.22 %; with squares +0.50 %, +0.80 %, +0.78 %); class 3 1/3
(-0.52 %, -0.51 %, +0.08 %: the a <= 1 class-3 values now sit just outside, where the model with squares was within 0.15 %). Total 4/6.
Clause P (primes within max(0.5 %, 1 s.e.), s.e. ~2.4 % class 1, ~1.8 % class 3): 6/6; class-1 deviations +1.04 %, +1.13 %, +0.65 %
(with squares +1.70 %, +1.70 %, +1.25 %); class 3 +0.5..+0.8 % (with squares +0.9..+1.4 %).
Clause S (class-1 level-31 deviation smaller without squares): 3/3. Refutation trigger (two class-1 fails of sign +): not fired.

## 3. Status
The class-1 offset of 10l is, to about two thirds, the perfect-square family elements (derived, no constant): removing them brings the
class-1 integer values within 0.25 % on the fresh cell (0.36 % on F). Remaining: class-1 primes still +0.6..+1.1 % high (below 1 s.e. per
window, but the same sign in 6 of 6 windows over two cells); class 3 at a <= 1 moved from ~0 to -0.5 % at level 31 (the square share there
is 0.08-0.10 %, so a second, class-3-specific term of about +0.4 % is now exposed: candidate: the m odd / c even geometry of class 3, where
the (1 - b) factors for q | m have no even m). Labels: (a), (d) derived/proved negligible; (b) derived, registered 13/15 (I 4/6, P 6/6, S 3/3);
(c) not applicable. Written 04:05 UTC.
