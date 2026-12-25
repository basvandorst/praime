# z_ladderform: the sieve ladder of own_sm (the constant F_sm) in closed form

Registered: PREDICTION.txt (sha in PREDICTION.sha, written 01:28:35 UTC, 25 Dec 2026, before any Legendre symbol of the fresh cell
x_c = 560000 was computed). Model code: pairsum_final.py (= pairsum.py). Measurement: measure_cell.py -> meas_F.json. Comparison: compare_F.txt.
Training cell A (x_c = 350000): pairsum_A.json vs z_paircorr/ladder_A.json and z_zero/zero_A_meas.json. Diagnostics: fam.py, fam_prime.py,
analyze.py, diag.py, pairs_exact.py, pairdbg.py, primedbg.py, oe_int.py, k8.py, direct8.py, ladderform.py (the first, k-conditioned model).

## 1. Closed form (derived from the Hardy-Littlewood pair conjecture; no fitted constant, no prime symbol)
Smooth part = shift families (c, s), c | 210, elements n = k + s c m^2 in the window (m even in class 1; m odd, c even in class 3).
own_sm^(z) = (16 P / L_w^2) sum_{e != e'} w prod_q h_q^(z)(e, e')   (sieved integers at level z, uniform density),
own_sm^prime = (1/P) sum_{e != e'} w p_e p_e' prod_q f_q(e, e'),  p = 2/ln y.
Local factor at q for the PAIR (m, m'), k-averaged over squarefree k (P(q | k) = 1/(q+1)), normalised by (1 - 1/q)^2, with a = q/(q^2-1), b = 1/(q+1):
 q not | cc': generic (1-2a); q | m only (1-a-b); q | m and q | m' (1-b); q not | mm' and q | n-n' (1-a);  unsieved (q > z): 1, 1-b, 1-b, 1.
 q | c and q | c': (1-b) q^2/(q-1)^2;  q | c only: -sigma_q (1-b) q^2 chi_q(-s'c')/(q-1)^3 * 1[q not | m'].
Weights: class 1: 1 for cores of equal parity; odd-even pairs (rho_1 - rho_5) 1[m_odd = 0 mod 4] with rho_r = 2 P_r/(P_1+P_5) the mod-8 count
imbalance of the cell (for the sieved reference the removed squares, all = 1 mod 8); class 3: s s'.
The exact pair structure matters: the 10c k-conditioned product model (each family's count = n prod_q (1 - nu_q(k)/q)) equals this only when
(m, m') is uniform mod q; for q above the m-range the pair never has q | n - n', and the diagonal e = e' must be excluded. Measured per family
(fam_prime.py, pairs_exact.py, cell A): E[n^2 - n] agrees with the exact HL pair sum to 0.1-0.9 % for every family and window, while the
k-conditioned model is 1.5-4 % high and the residual variance of the family prime counts is 0.3-0.5 N (sub-Poisson): the "Poisson diagonal"
is wrong, the pair sum already contains it.

## 2. Training cell A (model vs measured own_sm)
Class 1: ratios 31/7, 113/7, prime/7 within 0.4 % at all six windows; absolute values +1.1..+2.0 % (model high) at every level and for the primes.
Class 3 (the 10c model was 30 % off at a = 0.1): within 2.1 % everywhere. The prime/level-7 ratio (this IS F_sm): model 1.035, 1.055, 1.058,
1.059, 1.038, 1.100 vs measured 1.036, 1.053, 1.057, 1.060, 1.035, 1.097 (a = 0.1 ... 2.0, L).

## 3. Fresh cell F (x_c = 560000), registered: 66/66 clauses, no refutation trigger
C1 ladder ratios (class 1, 31/7 and 113/7): 12/12 within 1 % (max 0.52 %).  C2 prime/7 ratios: 6/6 within 1 % (max 0.32 %).
C3 class-1 absolute values: 24/24 within 2.5 %; mean deviation +0.89 % (all positive: +0.5..+1.4 %).  C4 class 3: 24/24 within 3 % (|dev| <= 1.3 %).
Measured prime/7 ratios: 1.0314, 1.0449, 1.0571, 1.0604, 1.0389, 1.0988 vs predicted 1.0301, 1.0453, 1.0584, 1.0639, 1.0412, 1.0999.

## 4. Labels
Derived (HL pair conjecture + exact pair geometry): the ladder own_sm^(7) -> own_sm^(31) -> own_sm^(113) -> primes, i.e. F_sm, for both classes
and all six windows; registered 66/66 on a fresh cell. The mod-8 count imbalance of a cell (P_5 vs P_1, +2 % at a = 0.1 in cell A) enters
through the odd-even pairs; it is a cell-specific count input, not a universal constant.
Open: a persistent class-1 offset of about +1 % (model high, both cells, every level, every window; the prediction registered +1..+2 % as
"systematic" and < 0.7 % as "noise": +0.89 % sits between). Candidates: the many small cross-core pairs (exact -0.011 vs model +0.001 at L in
cell A), the n = 1 and zero-symbol exclusions. Not derived here: the ladder of own_ro and of the cross term X (rough families are infinite).
Written 01:37 UTC.
