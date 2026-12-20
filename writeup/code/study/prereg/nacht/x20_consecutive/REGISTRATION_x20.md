# X20 registration: consecutive-prime residue biases, blind windows 1e13 to 1e17

Registered: 2026-12-18, before any blind window was sieved (only a 1e6-wide Miller-Rabin gate window just BELOW 1e15 and 1e17 was computed, see below; it is outside every blind window).

## Data to be measured (blind)
Windows W_k = [10^k, 10^k + 4e10), k = 13, 14, 15, 16, 17. Statistic: all pairs of consecutive primes (p_n, p_{n+1}) with both primes in W_k; triples (p_n, p_{n+1}, p_{n+2}) all in W_k. For q in {3, 4, 5, 7, 8} (q = 10 is identical to q = 5 after relabelling 1,3,7,9 -> 1,3,2,4) define for each reduced pair (a, b):
  delta(a,b) = phi(q)^2 * N(a,b) / N_total - 1   (N_total = pairs with both coprime to q),
and for triples (q = 3, 4, 5) delta(a,b,c) = phi(q)^3 * N(a,b,c)/N_total - 1.
Error metric of a prediction X: E_X = RMS over all phi(q)^2 cells (phi(q)^3 for triples) of (delta_X - delta_data).
sigma_cell = phi(q)/sqrt(N_pairs) (multinomial standard error of one delta cell).

## Predictions (no constant fitted to prime data in any of them)
All evaluated at the LOCAL height y = 10^k + 2e10, L = log y (window form: the heuristic of LOS section 2 is a local density; the cumulative-vs-local difference is O(loglog L / L^2) and part of the second-order effect being tested).
* NULL: delta = 0.
* LOS1 (paper, Lemke Oliver and Soundararajan 2016, Main Conjecture, local form): delta = c1 loglog y / log y + c2 / log y. c1 = (phi/2)(1/phi - [a=b]); c2 from their eq. (2.20) with S0^c(q,v) from their Proposition 2.1 (L(0,chi) L(1,chi) A_{q,chi}, product over primes to 1e7). Checked against every closed form printed in the paper (q = 3, 4, 8, 12 and the symmetric identity (1.2)); row sums of c2 vanish. Triples: their r = 3 formula for c1, c2.
* PAIRinf (paper's heuristic, my exact evaluation): their eq. (maineqn): D0 + D1 + D2 (all singular-series terms with |A|+|T| <= 2), geometric sums and the counts of coprime t evaluated exactly and the singular series S_q({0,h}) used exactly (not the asymptotic of their Proposition). Comparator only.
* HLc (MINE, primary): the full Hardy-Littlewood heuristic of LOS eq. (2.9)-(2.11) WITHOUT discarding the terms with |A|+|T| >= 3, i.e. to all orders in the inclusion-exclusion. Evaluated exactly as a sieve model: integers n coprime to all primes <= z (z = 23, period 4 * 223092870 traversed completely) are "prime" independently with probability rho = 1/(log y * prod_{p<=z}(1-1/p)); its k-point correlations are exactly S_z(H)/log^k y (HL truncated at z) for every k, and the consecutive-pair weights are summed exactly by a linear recursion over the period. The truncation at z is then corrected at the pair level: HLc = SIEVE(z=23) + PAIR(S_inf) - PAIR(S_z=23). Self-consistency without prime data: HLc changes by at most 1e-4 (q=3) to 7e-4 (q=7, one cell) between z = 13, 17, 19, 23 ("z-drift" column; the column below is RMS 19->23).
* SIEVE23 triples (MINE, secondary): same sieve model z = 23, triples, NO tail correction (triple tail correction not derived).

Full prediction tables (every cell, every window): PREDICTIONS_x20.json, sha256 ab10a1dc4a70281bcf242a5d1c5be349113748d6e8450be39f1495d147fa7ee7.

## Expected separations (from the tables)
| window | L | q | sigma_cell | mean diag delta HLc | LOS1 | PAIRinf | rms sep HLc-LOS1 | rms sep HLc-PAIRinf | z-drift(19->23) |
|---|---|---|---|---|---|---|---|---|---|
| 1e13 | 29.936 | 3 | 5.5e-05 | -0.07697 | -0.06912 | -0.07389 | 0.00785 | 0.00308 | 0.00006 |
| 1e13 | 29.936 | 4 | 5.5e-05 | -0.07185 | -0.06432 | -0.06890 | 0.00753 | 0.00294 | 0.00009 |
| 1e13 | 29.936 | 5 | 1.1e-04 | -0.20065 | -0.18176 | -0.18863 | 0.01332 | 0.00862 | 0.00014 |
| 1e13 | 29.936 | 7 | 1.6e-04 | -0.29230 | -0.27484 | -0.29239 | 0.06923 | 0.01154 | 0.00019 |
| 1e13 | 29.936 | 8 | 1.1e-04 | -0.18512 | -0.16979 | -0.18317 | 0.00960 | 0.00321 | 0.00013 |
| 1e14 | 32.236 | 3 | 5.7e-05 | -0.07231 | -0.06534 | -0.06952 | 0.00697 | 0.00278 | 0.00006 |
| 1e14 | 32.236 | 4 | 5.7e-05 | -0.06755 | -0.06087 | -0.06495 | 0.00668 | 0.00260 | 0.00009 |
| 1e14 | 32.236 | 5 | 1.1e-04 | -0.18891 | -0.17224 | -0.17822 | 0.01161 | 0.00759 | 0.00015 |
| 1e14 | 32.236 | 7 | 1.7e-04 | -0.27647 | -0.26097 | -0.27644 | 0.06406 | 0.00994 | 0.00018 |
| 1e14 | 32.236 | 8 | 1.1e-04 | -0.17465 | -0.16112 | -0.17290 | 0.00854 | 0.00286 | 0.00013 |
| 1e15 | 34.539 | 3 | 5.9e-05 | -0.06821 | -0.06198 | -0.06569 | 0.00624 | 0.00253 | 0.00006 |
| 1e15 | 34.539 | 4 | 5.9e-05 | -0.06378 | -0.05781 | -0.06146 | 0.00596 | 0.00232 | 0.00009 |
| 1e15 | 34.539 | 5 | 1.2e-04 | -0.17858 | -0.16375 | -0.16900 | 0.01022 | 0.00675 | 0.00015 |
| 1e15 | 34.539 | 7 | 1.8e-04 | -0.26243 | -0.24856 | -0.26230 | 0.05965 | 0.00867 | 0.00017 |
| 1e15 | 34.539 | 8 | 1.2e-04 | -0.16543 | -0.15337 | -0.16384 | 0.00766 | 0.00256 | 0.00012 |
| 1e16 | 36.841 | 3 | 6.1e-05 | -0.06459 | -0.05898 | -0.06229 | 0.00561 | 0.00230 | 0.00006 |
| 1e16 | 36.841 | 4 | 6.1e-05 | -0.06044 | -0.05508 | -0.05836 | 0.00536 | 0.00208 | 0.00009 |
| 1e16 | 36.841 | 5 | 1.2e-04 | -0.16943 | -0.15614 | -0.16078 | 0.00909 | 0.00605 | 0.00015 |
| 1e16 | 36.841 | 7 | 1.8e-04 | -0.24988 | -0.23741 | -0.24970 | 0.05584 | 0.00764 | 0.00016 |
| 1e16 | 36.841 | 8 | 1.2e-04 | -0.15725 | -0.14642 | -0.15579 | 0.00692 | 0.00230 | 0.00012 |
| 1e17 | 39.144 | 3 | 6.3e-05 | -0.06136 | -0.05629 | -0.05925 | 0.00507 | 0.00210 | 0.00006 |
| 1e17 | 39.144 | 4 | 6.3e-05 | -0.05746 | -0.05261 | -0.05559 | 0.00484 | 0.00187 | 0.00008 |
| 1e17 | 39.144 | 5 | 1.3e-04 | -0.16126 | -0.14928 | -0.15340 | 0.00814 | 0.00546 | 0.00015 |
| 1e17 | 39.144 | 7 | 1.9e-04 | -0.23860 | -0.22732 | -0.23837 | 0.05251 | 0.00679 | 0.00015 |
| 1e17 | 39.144 | 8 | 1.3e-04 | -0.14992 | -0.14013 | -0.14858 | 0.00630 | 0.00208 | 0.00011 |

Triples (RMS separation SIEVE23 vs LOS1): q=3: 0.0127 (1e13) to 0.0086 (1e17); q=4: 0.0122 to 0.0080; q=5: 0.031 to 0.019. Known-range raw SIEVE23 triple error 0.0013-0.0037.

## Known-range evidence used to set tolerances (NOT blind)
Windows [1e8,2e8], [5e8,6e8], [1e9,2e9], [5e9,6e9], [1e11,1.1e11], [1e12,1.01e12] (sieve gated: pi(1e9) = 50847534 and pi(1e10) = 455052511 reproduced; Miller-Rabin check of [1e15-2e6, 1e15-1e6) and [1e17-2e6, 1e17-1e6): prime counts 28832 and 25619 and all 16 last-digit pair classes identical). RMS errors:
* q=3: LOS1 0.0158 -> 0.0091, PAIRinf 0.0053 -> 0.0036, HLc 0.00006-0.00042.
* q=4: LOS1 0.0160 -> 0.0087, PAIRinf 0.0064 -> 0.0035, HLc 0.0001-0.0005.
* q=5: LOS1 0.032 -> 0.015, PAIRinf 0.021 -> 0.0099, HLc 0.0003-0.0015.
* q=7: LOS1 0.115 -> 0.075, PAIRinf 0.029 -> 0.013, HLc 0.0007-0.0026.
* q=8: LOS1 0.021 -> 0.011, PAIRinf 0.0067 -> 0.0038, HLc 0.0003-0.0016.
Observed tendency (stated now, not fitted): the data are slightly MORE biased on the diagonal than HLc (by about 2e-4 for q=3, 3e-4 for q=5, 1e-3 for q=7 at 1e11-1e12).

## PASS/FAIL rules (each evaluated over the 5 windows x 5 moduli = 25 cases unless stated)
R1 (bias exists; null rejected): in all 25 cases RMS(delta_data) > 50 sigma_cell. FAIL otherwise.
R2 (LOS sign pattern): every diagonal cell has delta_data < 0 in all cases, and sign(delta_data) = sign(delta_LOS1) in at least 90% of all 5*(4+4+16+36+16) = 380 cells. FAIL otherwise.
R3 (LOS1 is not accurate to its stated order at these heights; direction): mean diagonal delta_data - mean diagonal delta_LOS1 < 0 in all 25 cases (data more biased than first order). FAIL otherwise.
R4 (PRIMARY, HLc absolute accuracy): E_HLc <= max(3 sigma_cell, T_q) with T_3 = T_4 = 5e-4, T_5 = T_8 = 1e-3, T_7 = 2e-3. PASS if at least 23 of the 25 cases satisfy it and none exceeds 2 max(3 sigma_cell, T_q); FAIL otherwise.
R5 (HLc beats LOS1 by an order of magnitude): E_HLc < E_LOS1 / 10 in at least 23 of 25 cases. FAIL otherwise.
R6 (HLc beats the pair-truncated heuristic): E_HLc < E_PAIRinf / 4 in at least 23 of 25 cases. FAIL otherwise.
R7 (triples, secondary): for q = 3, 4, 5 in all 5 windows (15 cases): E_SIEVE23 < E_LOS1 / 2, and E_SIEVE23 <= 0.004 (q = 3, 4) or 0.005 (q = 5), in at least 14 of 15 cases. FAIL otherwise.
R8 (residual direction, exploratory, stated so it cannot be chosen afterwards): mean diagonal delta_data - mean diagonal delta_HLc < 0 for q = 7 in at least 4 of 5 windows. Reported as PASS/FAIL but carries no weight for the main claim.

Gating: if the sieve fails a self-check on a blind run (prime count of the window disagreeing with an independent Miller-Rabin count of a 1e6 sub-window at its start), that window is void, reported as void, not replaced.
