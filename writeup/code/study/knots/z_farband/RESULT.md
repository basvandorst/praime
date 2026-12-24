# z_farband: the far-band excess is the square-shift family at k ~ 5p (and k ~ 3p, 7p); registered 11/13

Fork hand-off, 24 Dec 2026, scratch only. Files: `PREDICTION.txt` (registered 20:22:55 UTC, sha in `PREDICTION.sha`, before any symbol computation), `heur.py/.log` (count heuristic), `colsums.py` (group sums + exact core decomposition, sanity check of the identity), `analyze.py`, `clauses.py/.log`, `clauses2.py/.log`, logs `A_b{3,4,5}_an.log` (cell A bands), `B_prof_profile.txt` (cell B, stride 20, r in [2.5, 10]), `B2_prof_profile.txt` (cell B, stride 7, r in [2.5, 6]), `B*_prof_an.log`. npz/npy intermediates deleted (quota).

## Exact facts (proved, elementary; checked by `colsums.py`: 0 mismatches over all symbols)
For p = 1 mod 4 and k not divisible by p: (p/k) = (k/p) = (n/p) with n = k - b p for any integer b, and (n/p) = (c/p) with c the squarefree core of |n| (since (-1/p) = 1). Core c = 1 gives (p/k) = +1 deterministically. Parity bookkeeping: b odd, n even; n = 4 m^2 (core 1) forces k = b mod 4, i.e. the core-1 family exists for k = 1 mod 4 when b = 1, 5, 9 and for k = 3 mod 4 when b = 3, 7. Decomposition per column: S_k = c1(k) + T2(k) + (rest), c1 = #{p: core(|k - bp|) = 1}, T2 = sum_{core 2} (2/p); V = E[S^2 - P]/P = Vdet + Vdet2 + cross + remainder, Vdet = E[c1^2 - c1]/P (exact; a count of primes in the quadratic sequences p = (k -+ 4m^2)/b).

## Cell A = [300000, 400000), N = 3920, 32-group prime bootstrap (16 per class mod 8), stride 2 in k
| band | k mod 4 | V | Vdet (core 1) | Vdet2 (core 2) | cross 2c1(S-c1)/P | mean c1 |
|---|---|---|---|---|---|---|
| b=5 [4.5,5.5] | 1 | +0.155 +- 0.014 | **+0.116 +- 0.001** | +0.058 +- 0.003 | -0.078 +- 0.008 | 15.9 |
| b=5 [4.5,5.5] | 3 | -0.049 +- 0.015 | 0 (exact) | +0.015 +- 0.002 | 0 | 0 |
| b=3 [2.7,3.4] | 3 | +0.116 +- 0.045 | **+0.142 +- 0.001** | +0.070 +- 0.003 | -0.020 +- 0.018 | 22.0 |
| b=3 [2.7,3.4] | 1 | -0.053 +- 0.018 | 0 (exact) | +0.045 +- 0.003 | 0 | 0 |
| b=4 [3.6,4.3] | 1 | -0.020 +- 0.019 | +0.043 +- 0.001 | 0 (n odd) | -0.016 +- 0.003 | 7.9 |
| b=4 [3.6,4.3] | 3 | -0.075 +- 0.020 | +0.059 +- 0.001 | 0 | -0.032 +- 0.005 | 9.3 |

(A1) PASS: at b = 5 the deterministic core-1 part is 75 % of V_1 (registered >= 15 %). (A2) PASS: Vdet_3 = 0 exactly. (A3) PASS: at b = 3 the core-1 part (0.142) exceeds the whole V_3 excess over the control (0.116 + 0.075 = 0.19 -> 74 %; registered >= 15 %); Vdet_1 = 0 exactly. (A4) FAIL on the size bound: Vdet in the b = 4 window is 0.04-0.06 (registered <= 0.03; the mean counts are twice the C = 1 heuristic, as in every window: the singular series is ~2); the second half (no visible feature in V) holds: the remainder V - Vdet - cross is -0.05 / -0.10 there and cancels the deterministic part. (B) PASS without power: X(b=5, k=3 mod 4) - X(control) = +0.031 - 0.019 = +0.012 +- 0.015 (registered >= +0.01). Side result (post hoc, elementary): for n = 8 m^2 the prime p = (k -+ 8m^2)/5 has p mod 8 fixed by k, so the core-2 family of k = 1 mod 4 is deterministic too (Vdet2 = +0.058), while for k = 3 mod 4 (n = +-2 m^2, m odd) the two signs fall in opposite classes mod 8 and partly cancel (+0.015). More generally (c/p) = (p/c) = (k b^{-1}/c) is fixed by k for every odd core c: every core family has a deterministic sign; the negative cross terms are the Hardy-Littlewood singular-series correlation between the counts N_c(k) and the characters (k b^{-1}/q). Not derived further here.

## Cell B = [450000, 540000) (fresh; aspect ratio 1.2, x1/x_c = 0.913, x2/x_c = 1.095), N = 3442; location clauses (`clauses2.log`, stride 7; `clauses.log` stride 20 agrees)
| clause | measured | registered | verdict |
|---|---|---|---|
| C1 V_1[4.6,5.45] - V_1[4.0,4.5] | +0.201 +- 0.040 (5 s.e.) | >= +0.06 | PASS |
| C2a V_3[2.75,3.25] - V_3[3.4,3.6] | +0.290 +- 0.072 | >= +0.05 | PASS |
| C2b V_3 - V_1 on [2.75,3.25] | +0.249 +- 0.070 | >= +0.08 | PASS |
| C3a V_3[6.45,7.6] - V_3[5.6,6.3] (b = 7, stride 20) | +0.116 +- 0.056 | >= +0.04 | PASS |
| C3b V_1 no feature at b = 7 | +0.033 +- 0.045 | < 0.04 + 2 s.e. | PASS |
| C4 V_1[8.3,9.8] - V_1[7.75,8.1] (b = 9) | -0.039 +- 0.076 | >= +0.03 | FAIL (Vdet = +0.027 is present, the background there is -0.07) |
| C5 H1 control: V_1[3.65,4.38] - V_1[4.6,5.45] | -0.220 +- 0.037 (6 s.e.) | <= -0.05 | PASS: the feature is at factor 5, not 4 |
Edges (stride 7): V_1 feature on from the first full bin above 5 x1/x_c = 4.56 (bin 4.69: +0.155 +- 0.058) to the last bin below 5 x2/x_c = 5.48 (bin 5.42: +0.160 +- 0.052), off at 5.58 (-0.017); V_3 feature from 2.79 (+0.185) to 3.22 (+0.249), off at 3.32/3.41 (+0.043 / -0.117): both features are tied to the prime-window edges times b, as H3 predicts. Cell-B deterministic shares: b = 5: Vdet 0.109 of V 0.181; b = 3: 0.139 of 0.194; b = 7: 0.055 of 0.070.
(D) H2 (conductor-4k alignment, V_3(r) vs V_1(4r)): refuted on the existing cell-A profiles (sign mismatch, as recorded in PREDICTION.txt).
H1 (Theorem 9 doubling image): refuted by location (C5); the exact relation H(N,2L) = 2sH(N,L) + (L/sqrt N)[O(N,L/2) - 2sO(N,L)] mixes in dual sums of the same length, so no pure image exists; not implemented numerically.

Tally: 13 registered clauses (A1-A4, B, C1-C5 with C2 and C3 counted as two each), 11 pass, 2 fail (A4 size bound, C4). Refutation clauses not triggered.

## Statement
The far-band excess of the column variance profile at r in [4.33, 5.77] x_c (cell A) is the k ~ 5p resonance: the primes with k - 5p = +-4 m^2 have (p/k) = +1 deterministically, this family exists only for k = 1 mod 4 (parity, proved), its count averages 16 per column, and its contribution E[c1^2 - c1]/N is 75 % of V_1 (computed); the same mechanism puts the k = 3 mod 4 excess at k ~ 3p (74 %) and k ~ 7p (79 %, fresh cell), and the features start and stop exactly at b x1 and b x2 (registered, 5-6 s.e.). The k mod 4 split is the congruence k = b mod 4 of the core-1 shifts, not a conductor effect. Open: the remainder (other cores, negative cross terms; it hides the b = 4 and b = 9 families), and the same decomposition at b = 1 (the near-field peak: shifts k - p = +-m^2 with (−1/k) sign, cf. the straddle result of loop 150).
Labels: identity and parity bookkeeping proved; shares computed; locations registered; heuristic counts off by the singular series (~2).
