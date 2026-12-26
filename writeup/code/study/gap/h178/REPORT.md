# h178: independent numerical referee of the crossing-window localisation (section 213, h176)

Fork h178, loops 1099–1102, 26 Dec 2026, 05:35–05:40 UTC. Own code from the definitions: `ref_local.py` (six blocks, k = 1 windows, Farey windows, bump law), `ref_cover.py` (coverage by denominator cutoff, share of squares); outputs `ref_local.json`, `ref_local.log`, `ref_cover.json`, `ref_cover.log`. Predictions registered in `PREDICTION.txt` (sha256 in `REGISTERED.sha256`, 05:35:45 UTC) before any run.

## 0. What h176 actually defined (read from `crossings.py`)

Windows only at the k = 1 crossings (where floor(Y/x^2) changes), half-width 3/sqrt(gamma) with gamma at the block centre; "all cells inside/outside windows" uses those same k = 1 windows; "cell 1 carries 82 %" is the share of sum_k A_k^2, not of sum_k |A_k|. Its three blocks at Y = 1e8 have 25, 63 and 10 crossings and k = 1 windows covering a large fraction of the block (not reported there).

## 1. Setting

Y in {1e9, 3e8}; X = floor(Y^e), e in {0.42, 0.46, 0.50}; whole block when X <= 12000 (four blocks), else the first 12000 points (Y = 1e9, e = 0.46 and 0.50; Y = 3e8, e = 0.50). Definitions as in the brief; t_x = -psi(Y/x - a_x). Crossings of denominator k at x* = sqrt(Y/(n + j/k)), gcd(j, k) = 1; window |x - x*| <= 3 gamma(x*)^(-1/2). K0 = floor(1.145 gamma_centre^(-1/3)).

| Y | e | X | points | K0 | C = sum t | sum |A_k| | A_1 | A_1 in k=1 windows | k=1 crossings | k=1 window cover |
|---|---|---|---|---|---|---|---|---|---|---|
| 1e9 | 0.42 | 6025 | 6025 | 10 | 55.70 | 76.73 | 38.46 | 38.46 | 21 | 0.487 |
| 1e9 | 0.46 | 13803 | 12000 | 23 | 34.01 | 90.56 | -14.96 | -14.96 | 4 | 0.150 |
| 1e9 | 0.50 | 31622 | 12000 | 54 | 21.44 | 88.20 | -13.77 | -12.53 | 1 | 0.044 |
| 3e8 | 0.42 | 3634 | 3634 | 9 | 33.15 | 44.59 | 10.45 | 10.45 | 17 | 0.561 |
| 3e8 | 0.46 | 7933 | 7933 | 20 | 42.45 | 84.36 | 31.09 | 31.09 | 3 | 0.138 |
| 3e8 | 0.50 | 17320 | 12000 | 44 | 30.22 | 107.99 | 26.60 | 27.34 | 1 | 0.033 |

Crossing counts by denominator follow phi(k) times the number of sweeps (Y = 1e9, e = 0.42: 21, 21, 41, 41, 82, 41, 123, 82, 124, 83 for k = 1..10; total 659 for k <= 10).

## 2. Verdicts on the registered predictions (computed)

**P1 (cell 1 lives in the k = 1 windows): holds, 6 of 6.** A_1 restricted to the windows equals A_1 exactly in four blocks (the difference is below 0.01) and within 1.24 and 0.74 in the two blocks with one crossing (tolerance 1.38 and 2.66). Caveat: at X = Y^0.42 the k = 1 windows cover 49 % and 56 % of the block, so there the statement is weak; at X >= Y^0.46 they cover 3–15 % and the localisation of cell 1 is genuine.

**P2 (bump rms in [0.15, 0.35] gamma^(-1/2)): holds, 5 of 6.** rms of bump times sqrt(gamma(x*)): 0.230 (21 crossings), 0.163 (4), 0.070 (1 crossing; fails), 0.179 (17), 0.337 (3), 0.208 (1). The predicted rms of F(c) = int psi(c + u^2) du is 0.1745 (computed from the Fourier series to m = 10^4 with Fejer smoothing; max |F| = 0.30), consistent with the blocks that have many crossings (0.23, 0.18).

**P3 (cell 1 carries 0.6–0.95 of sum |A_k|): fails, 6 of 6.** Shares 0.50, 0.17, 0.16, 0.23, 0.37, 0.25. The share of the squares, which is what h176 reported (82 %), is 0.84, 0.24, 0.37, 0.34, 0.71, 0.64: it does not generalise either. Cells k = 2..6 carry sums of the same size as cell 1 (Y = 1e9, e = 0.46: A_1 = -15.0, A_2 = 19.3, A_3 = 10.0, A_4 = 7.8, A_5 = 10.1; Y = 3e8, e = 0.42: A_1 = 10.5, A_3 = 11.0, A_6 = 6.1).

**P4 (sum outside all Farey windows k <= K0 at most 20 % of sum |A_k|): holds 6 of 6 but is VACUOUS.** The union of the windows over all j/k with k <= K0 covers 100.0 % of the points in every block (every x lies within 3 gamma^(-1/2) of some crossing of denominator <= K0, since the crossings of denominator k are spaced about 1/(2 k gamma) apart in x while the window has half-width 3 gamma^(-1/2), and 3 gamma^(-1/2) > 1/(2 k gamma) once k > gamma^(-1/2)/6, i.e. well below K0). So "80–95 % of the tilted sum sits in the windows" says nothing unless the denominators are cut off. Coverage and outside sum with a cutoff k <= kmax (ratio = |outside| / sum |A_k|):

| Y, e | kmax = 1 | kmax = 2 | kmax = 3 | kmax = 5 | kmax = 8 |
|---|---|---|---|---|---|
| 1e9, 0.42 | cover 0.49, ratio 0.23 | 0.86, 0.02 | 0.99, 0.01 | 1.00, 0.00 | 1.00, 0.00 |
| 1e9, 0.46 | 0.15, 0.56 | 0.26, 0.30 | 0.52, 0.04 | 0.86, 0.02 | 0.97, 0.02 |
| 1e9, 0.50 | 0.04, 0.37 | 0.04, 0.37 | 0.17, 0.35 | 0.50, 0.21 | 0.83, 0.04 |
| 3e8, 0.42 | 0.56, 0.36 | 0.91, 0.08 | 0.97, 0.05 | 1.00, 0.00 | 1.00, 0.00 |
| 3e8, 0.46 | 0.14, 0.12 | 0.33, 0.30 | 0.66, 0.11 | 0.96, 0.05 | 1.00, 0.00 |
| 3e8, 0.50 | 0.03, 0.04 | 0.14, 0.11 | 0.23, 0.16 | 0.59, 0.06 | 0.88, 0.01 |

Reading: the outside sum falls with the coverage roughly as a random remainder would; there is no cutoff at which a small set of windows holds most of the tilted sum while covering a small fraction of the block, except for cell 1 alone (P1).

## 3. The bump law gamma^(-1/2) F(c) (computed, not registered)

Per block, rms ratio of the measured k = 1 bump to -gamma^(-1/2) F(c) with c = {Y/x*} + gamma: 1.04 (21 crossings), 1.68 (4), 0.41 (1), 0.96 (17), 1.04 (3), 1.64 (1); correlation across crossings 0.53 (21), -0.62 (4), 0.45 (17), 0.999 (3). With c = {Y/x*} the numbers are identical to three decimals (gamma <= 1.4e-3 shifts c by less than the grid of F). So the law holds in rms where there are many crossings (ratio 0.96–1.04) but predicts the individual bump only weakly (correlation 0.45–0.53 over 17–21 crossings). The per-crossing bump is therefore not the full Fresnel integral with the phase {Y/x*}: the sign and size of a bump also depend on something the model omits (the 2 gamma |t| drift inside the window, the finite window, or the k >= 2 points excluded from the k_x = 1 sum). The predicted rms 0.1745 against measured 0.23 and 0.18 is within 30 %.

## 4. Verdict for section 213

- Localisation of cell 1 at the integer crossings: **holds** (P1, 6 of 6), with the caveat that at X = Y^0.42 the windows are half the block.
- Bump size of order gamma^(-1/2) with rms about 0.17–0.23 gamma^(-1/2): **holds** (P2, 5 of 6; the failure has one crossing).
- Cell 1 dominance (82 %): **does not generalise** (share of squares 0.24–0.84, share of absolute sums 0.16–0.50 over six blocks). The cells k >= 2 carry as much as cell 1.
- "80–95 % of the tilted sum sits in the windows": **vacuous** for the Farey windows (coverage 100 %); for the k = 1 windows alone the outside sum is 4–56 % of sum |A_k|.
- Consequence for the trivial bound of 213: the count must include the crossings of every denominator k <= K0 (phi(k) per sweep each), not only the integer crossings; the Y^(1/2) X^(-1/2) log K0 figure rests on cell 1 alone and is not supported by these blocks. Whether the k-th crossings have bumps that decay in k (the k-phase averaging the parent's h177 brief derives) is the question that decides the total; these data give the per-cell totals |A_k| above as the test bed (they do not decay visibly for k <= 6).

Labels: all numbers computed (six blocks, two values of Y); predictions P1, P2 registered and confirmed, P3 registered and refuted, P4 registered and found vacuous.
