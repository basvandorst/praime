# X30 registration: blind test of the all-orders Hardy-Littlewood (truncated-sieve model) prediction for the JOINT law of consecutive prime gaps

Agent X30, 2026-12-18. Written before any blind window below was sieved: no file data/blind_*.txt exists at registration time. Registration time = mtime of this file and of REGISTRATION_x30.sha256 (UTC). Novelty notes: data/novelty_x30.md (hashed below).

## 1. Statistic and why
Consecutive primes p_n < p_{n+1} < p_{n+2} with gaps g1 = p_{n+1} - p_n, g2 = p_{n+2} - p_{n+1}. The marginal gap law has an all-orders k-tuple treatment in print (Brent 1974, single gaps), but the joint law of consecutive gaps has only leading-order analytic work (Banks 2023, no numerics), mod-6 physics heuristics, and one informal Monte Carlo of the Granville model to 1e13 (grey literature, see novelty file). So the primary target is the dependence between consecutive gaps:
* D (PRIMARY): the dependence ratio R(g1,g2) = F(g1,g2) / (f(g1) f(g2)), tested by chi^2 of the observed joint counts against N_trip p_obs(g1) p_obs(g2) R_model(g1,g2) (p_obs = observed marginal gap frequencies), over the 700 admissible cells g1, g2 in {2,4,...,60} (cells with g1 = g2 mod 3, g1 not 0 mod 3 are excluded: zero by the mod-3 obstruction).
* J: chi^2 of the raw joint counts against N_trip F_model(g1,g2), same 700 cells.
* M: chi^2 of the marginal gap histogram against N_pairs f_model(g), cells g = 2,...,300 even plus one tail cell g > 300 (151 cells).
* corr: the lag-1 Pearson correlation of consecutive gaps over all triples in the window (no gap cut).
* eq: the share of triples with g1 = g2.

## 2. Frozen model (PRIMARY: HLc2003)
* SIEVE(z): the thinned truncated-sieve model (integers coprime to all primes <= z are prime independently with probability rho = 1/(L prod_{p<=z}(1 - 1/p)), L = log of the window midpoint). Its EXACT expectations (no Monte Carlo) are computed by src/gmodel.c / gmodel_big.c over a stretch of integers: given a coprime n as the middle prime, the left and right gaps are independent in the model, so E[#(g1,g2)] = sum_n rho L_n(g1) R_n(g2) with L_n(g) = rho (1-rho)^(m-1) for the m-th coprime to the left at distance g; the per-pattern counts are k-independent, so all heights use one sieve pass. Moments (corr) use exact geometric recursions, so the correlation has no gap cut.
* z = 2003. The stretch average of four disjoint 4e9 stretches starting at n0 = 1.7e19, 1.2e19, 1.3e19, 1.65e19 (data/model_z2003_avg4.txt; the stretches contain only small-prime sieve information and do not overlap the blind windows).
* Tail correction (as X21): HLc = SIEVE(z) + PAIR(S_inf) - PAIR(S_z), renormalised, where PAIR is the pair-truncated inclusion-exclusion for gaps (src/lib30.py pair2 for the marginal, pair3 for the joint: S(H) approximated by 1 + sum over pairs of S0, interior subsets resummed into (1 - 1/L)^(#interior)). At z = 2003 the correction is small (it moves corr by 1.7e-5).
* Why z = 2003 and not X21's z = 113 (all on seen windows, before any blind data):
  * z = 113 fails at full size: at [1e19, 1e19+1e11) HLc113 has chiM/dof 13.2, chiD/dof 2.41, corr off by 59 sigma (the model gap law is too wide and its lag-1 anticorrelation too weak; corr deficit 71: 2.0e-3, 113: 1.2e-3, 1009: 1.3e-4, 2003: 5.7e-5, 4001: 2.9e-5, i.e. about 1/z; the pair tail removes only about a third of it).
  * Larger z is limited by a sampling artefact I found: a stretch near n0 samples the coprime pattern faithfully only if u = log n0 / log z is large (Buchstab omega(u) vs e^-gamma). z = 10007 with n0 = 1e12 (u = 3) has coprime density 0.5% too high and fails (chiM/dof 486 at 1e19f), while the same z = 1009 at n0 = 1e12 and n0 = 1e18 agree. Hence z = 2003 with stretches at n0 >= 1.2e19 (u >= 5.8). z = 4001 (u = 5.35) is used only as the z-drift comparator.
  * Stretch sampling noise of a single 4e9 stretch is not negligible at blind size (chi^2 distance between two single stretches: J 163, D 142, M 26 at N = 2.3e9), hence the four-stretch average.
* Comparators (reported, and in R7):
  * NAIVE: full Hardy-Littlewood singular series times exponential, f(g) ~ S(g)(1-1/L)^(g-1), F ~ S(0,g1,g1+g2)(1-1/L)^(g1+g2-2), normalised (the "HL x Poisson" leading-order form, ORW/Brent leading term, exact 3-point S).
  * PAIRinf: pair-truncated inclusion-exclusion with the full singular series (LOS / Goldston-Ledoan level), normalised.
  * CRAMER: Cramer model with parity, independent gaps.
  * SIEVE2003 (no tail), HLc113 and SIEVE113 (X21's z): secondary, reported only.

## 3. Calibration (seen heights only: X20/X21 windows 1e13, 1e15, 1e17, 1e18, 1e19, length 1e10, and the full X21 window [1e19, 1e19+1e11))
chiM/dof / chiJ/dof / chiD/dof / z_corr / z_eq (z = (model - data)/sigma, sigma_corr = 1/sqrt(N), sigma_eq binomial):

| window | N pairs | HLc2003 (PRIMARY) | HLc4001 | HLc113 | NAIVE |
|---|---|---|---|---|---|
| 1e13 | 3.341e+08 | 0.923 / 1.057 / 0.974 / -0.01 / -0.99 | 0.918 / 1.071 / 0.992 / -0.75 / -1.03 | 3.347 / 2.117 / 1.222 / +22.92 / -1.51 | 11275.465 / 1561.481 / 302.861 / +248.92 / -83.12 |
| 1e15 | 2.895e+08 | 0.969 / 1.024 / 0.956 / +0.47 / +0.35 | 0.972 / 1.039 / 0.969 / -0.18 / +0.29 | 2.459 / 1.713 / 1.157 / +21.25 / -0.03 | 7664.516 / 997.585 / 170.195 / +196.12 / -65.67 |
| 1e17 | 2.555e+08 | 0.958 / 0.979 / 0.933 / +0.47 / -0.40 | 0.982 / 0.991 / 0.941 / -0.11 / -0.45 | 1.928 / 1.414 / 1.126 / +19.57 / -0.68 | 5481.821 / 684.953 / 101.140 / +159.52 / -54.91 |
| 1e18 | 2.413e+08 | 1.003 / 0.964 / 0.923 / +0.03 / +1.41 | 1.018 / 0.960 / 0.918 / -0.52 / +1.35 | 2.380 / 1.441 / 1.075 / +18.39 / +1.17 | 4699.534 / 574.306 / 80.763 / +144.83 / -48.55 |
| 1e19c | 2.286e+08 | 1.183 / 1.046 / 0.970 / +0.43 / +0.06 | 1.180 / 1.045 / 0.974 / -0.09 / +0.01 | 2.431 / 1.535 / 1.121 / +18.13 / -0.15 | 4054.426 / 484.637 / 63.105 / +133.00 / -45.90 |
| 1e19f | 2.286e+09 | 0.924 / 0.994 / 0.918 / +3.08 / -0.92 | 0.932 / 1.039 / 0.975 / +1.43 / -1.08 | 13.205 / 5.526 / 2.407 / +59.04 / -1.57 | 40530.578 / 4842.999 / 630.068 / +422.29 / -146.23 |

(chiD/dof sits below 1 because the observed marginals are used; the rules are one-sided.) Jackknife over the 47 segments of the full 1e19 window: SE_corr = 1.03 x 1/sqrt(N), SE_eq = 1.18 x binomial; frozen inflation factors 1.10 and 1.25.

## 4. Blind windows
[X, X + 1e11) for X = 2e17, 7e18, 1.5e19 (about 2.3-2.5e9 gaps each). None of these heights was used in this programme (checked by grep over x2*/REGISTRATION*, RESULTS* and x20 files). Counting: src/gcnt.c (X21's segmented sieve cnt.c with gap histogram, joint table to 100, and per-segment moment sums). Run order: src/blind.sh.

## 5. Gates
* pi(1e10) = 455052511 reproduced (gcnt gives 455052510 odd primes + the prime 2; data/gate_pi1e10.txt). PASSED.
* gcnt equals the Miller-Rabin counter src/mrg.c (12 bases, deterministic for 64 bit) on [1e18, 1e18+2e6) in all H and J entries. PASSED.
* Below each blind window, [X - 2e6, X - 1e6): gcnt = mrg in all H and J entries, X = 2e17, 7e18, 1.5e19 (data/gate_below_*). PASSED.
* After registration (in blind.sh): gcnt vs mrg on [X, X + 1e6) of each blind window; a mismatch voids that window.

## 6. Tolerances (frozen; PREDICTIONS_x30.json, built by src/calib30.py)
* chi^2 statistics X in {M, J, D}: tol_X = dof + 3 sqrt(2 dof) + 2 U_X, U_X = U_samp + U_z + kappa_X N, where (chi^2 distance at the expected blind N) U_samp = Delta(HLc2003 four-stretch, HLc2003 two-stretch half B) (= the variance of the four-stretch average), U_z = Delta(HLc2003, HLc4001 two-stretch average), kappa_X = max over the calibration windows of max(0, chi^2 - dof - 2 sqrt(2 dof))/N_cal (all three came out 0).
* Scalars s in {corr, eq}: tol_s = 3 sqrt(sigma_s^2 + u_s^2) + c_s, sigma_corr = 1.10/sqrt(N), sigma_eq = 1.25 sqrt(eq(1-eq)/N), u_s^2 = (HLc2003 - half B)^2 + (HLc2003 - HLc4001)^2, c_s = max over calibration windows of max(0, |model - data| - 2 x infl x sigma_cal) (c_corr = 1.85e-5, from the full 1e19 window; c_eq = 0).
* Evaluation recomputes sigma from the observed N for reporting only; the frozen tolerances are used.

| window | L | N expected | tol_M (dof 151) | tol_J (dof 700) | tol_D (dof 700) | corr HLc2003 | tol_corr | eq HLc2003 | tol_eq | corr NAIVE | corr HLc113 | eq NAIVE | eq CRAMER |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2e17 | 39.8371 | 2.510e+09 | 229.4 | 987.6 | 964.9 | -0.013672 | 1.46e-04 | 0.014058 | 8.90e-06 | -0.003919 | -0.012481 | 0.013664 | 0.025749 |
| 7e18 | 43.3924 | 2.305e+09 | 225.5 | 949.5 | 931.3 | -0.012437 | 1.44e-04 | 0.013022 | 8.94e-06 | -0.003587 | -0.011264 | 0.012674 | 0.023589 |
| 1.5e19 | 44.1546 | 2.265e+09 | 224.8 | 943.0 | 925.5 | -0.012200 | 1.44e-04 | 0.012820 | 8.94e-06 | -0.003523 | -0.011032 | 0.012481 | 0.023173 |

## 7. PASS/FAIL rules (per window; src/evaluate30.py, unchanged after registration)
* R1 (null rejected): CRAMER chiD/dof > 50 and |corr_data| > 50 sigma_corr, in 3/3 windows.
* R2 (PRIMARY): HLc2003 chiD <= tol_D in 3/3.
* R3: HLc2003 chiJ <= tol_J in 3/3.
* R4: HLc2003 chiM <= tol_M in 3/3.
* R5: |corr_HLc - corr_data| <= tol_corr in 3/3.
* R6: |eq_HLc - eq_data| <= tol_eq in 3/3.
* R7 (beats competitors): for X in {D, J}, chiX_HLc - dof < (chiX_comp - dof)/10 for comp in {NAIVE, PAIRinf, CRAMER}, and |corr_HLc - data| < |corr_NAIVE - data|/5; in 3/3.
* R8 (sharp, no model allowance): HLc2003 chiD <= dof + 3 sqrt(2 dof) = 812.2 in >= 2/3.
* Reported, no rule: SIEVE2003 (tail correction effect, not resolvable at this z), HLc113/SIEVE113 (expected to fail M and corr badly, as at 1e19f), HLc4001.

## 8. Expected separations (stated before data)
* corr: HLc2003 vs NAIVE about 8.7e-3 = 60 tol_corr; vs HLc113 about 1.17e-3 = 8 tol_corr; HLc2003 vs HLc4001 3.6e-5 = 0.25 tol_corr (not separable).
* eq: HLc vs NAIVE 3.4-3.9e-4 = 40 tol_eq; vs CRAMER 1.0-1.2e-2. eq is insensitive to z (HLc113 within 2e-6).
* D, J, M: NAIVE chiD/dof about 60-90 at this size, PAIRinf and CRAMER >> 1e3; HLc113 chiD/dof about 2.4 (fails R2-type tolerance), chiM/dof about 13.

## 9. Hashes (sha256 of registered code and inputs): data/registered_files.sha256 (its own hash is in REGISTRATION_x30.sha256 together with this file's).
