# z_shiftprofile: the whole near-field class contrast from the deterministic square-shift families; registered 7/11

Fork hand-off, 24 Dec 2026 (21:3x-21:5x UTC), scratch only. Files: `counts.py` (phase det: exact counts of the core-1 and core-2 families over all odd b, each (k, p) pair once; phase sym: column sums), `analyze.py` (1/12- and 1/6-octave profiles per k mod 4, 32-group prime bootstrap, 300 resamples), `verdicts.py/.log`, `PREDICTION.txt` + `PREDICTION.sha` (registered before `B_sym.npz` existed), `A_*` training cell [300000, 400000), `B_*` fresh cell [600000, 750000). npz intermediates deleted.

## Construction (proved identities)
For p = 1 mod 4 and p not dividing k: (p/k) = (n/p) for every n = k - b p, and (n/p) = (core|n| / p). Core 1 (k = b p +- m^2, b odd, m even) gives +1; core 2 (k = b p +- 2 m^2) gives (2/p). Only odd b occur and k = b mod 4 is forced (parity), so the core-1 family lives at b = 1, 5, 9, ... for k = 1 mod 4 and at b = 3, 7, 11, ... for k = 3 mod 4. The deterministic model: Vdet(k) = ((c1 + T2)^2 - c1 - N2)/P with c1 = #core-1 primes, T2 = sum of (2/p) over core-2 primes, N2 their number; all b with |n| <= k; pairs (k, p) with two representations (0.1-0.2 %) counted once. Moduli: odd squarefree k in [0.25, 9] x_c, stride 5 below 3 x_c and 20 above.

## Training cell [3e5, 4e5) (N = 3920)
Per class the deterministic part overshoots everywhere: peak [0.89, 1.12): V_1 = +0.30, det1_1 = +0.41 (core 1 alone; 10a's b = 1 value 0.318 plus the b >= 3 families), det_1 (with core 2) = +0.58; on the flanks and in the dip [1.26, 2.0) V_1 = -0.06 to -0.13 while det_1 = +0.09 to +0.14; V_3 in the dip = -0.08 to -0.12 while det_3 = +0.07. So the dip is entirely the (negative) cross terms between core families; the deterministic part is a positive count variance everywhere. The class DIFFERENCE is what the model captures: WLS factor DV/Ddet1 = 0.75 (0.82 for r >= 0.7), DV/Ddet = 0.67; sign agreement 63 % (72 % for r >= 0.7); the bands [0.5, 0.71] have DV = -0.27, -0.48 against Ddet = +0.05 (wrong sign).

## Registered clauses at the fresh cell [6e5, 7.5e5) (N = 5700; `verdicts.log`)
| clause | result | verdict |
|---|---|---|
| (A) DV = 1.44 Ddet1 within 2 s.e. + 25 % in >= 75 % of bands (brief's factor) | 16/22 = 73 % | FAIL (narrow) |
| (A') DV = 0.75 Ddet1 (training-calibrated), same test | 17/22 = 77 % | PASS |
| (A') WLS factor on the fresh cell in [0.5, 1.1] | 0.70 | PASS |
| (B) sign agreement >= 80 % over bands with abs(Ddet) > 0.02 | 16/25 = 64 % | FAIL (as expected in PREDICTION.txt) |
| (B') same restricted to r >= 0.7 | 11/16 = 69 % | FAIL |
| (B'') DV < 0 on [0.5, 0.63) at >= 1.5 s.e. against Ddet > 0 | -0.343 +- 0.066 (5.2 s.e.), Ddet +0.038 | PASS |
| (C) V_3 feature at b = 7, excess >= 0.04 at 2 s.e. | +0.088 +- 0.034 (2.6 s.e.) | PASS |
| (C) V_1 no feature at b = 7 | +0.037 +- 0.033 | PASS |
| (C) V_1 at b = 9 in [-0.06, +0.10] | -0.077 +- 0.041 | FAIL (negative, as 10b's C4) |
| (C) V_1 no feature at b = 3 | +0.000 +- 0.032 | PASS |
| (D) b = 5 feature on [4.49, 5.34), off below 4.44 and above 5.56; excess >= 0.06 at 2 s.e. | +0.173 +- 0.057 (3.0 s.e.); bins: 4.24-4.49 -0.05, 4.49-4.76 +0.15, 4.76-5.04 +0.16, 5.04-5.34 +0.25, 5.34-5.66 +0.15 (2/3 inside), 5.66-5.99 -0.02 | PASS (the registered bin edges were misquoted as 4.45/4.71/5.29/5.61; the actual 1/12-octave edges are 4.49/4.76/5.34/5.66; onset 4.444 and end 5.556 fall inside the bins that read off and intermediate) |
Refutation (peak DV below 0.5 Ddet1 at 3 s.e., or b = 5 DV < 0): peak DV = +0.40 +- 0.10 vs 0.17; b = 5 DV = +0.20: not triggered. **7 of 11.**

Features at the fresh cell (excess over neighbours): V_1 at b = 1: +0.42 +- 0.09; V_3 at b = 3: +0.09 +- 0.04; V_1 at b = 5: +0.19 +- 0.04; V_3 at b = 7: +0.09 +- 0.03; V_1 at b = 9: -0.08 +- 0.04.

## Reading
The deterministic square-shift families predict the class contrast at every resonance b = 1, 3, 5, 7 (sign, location to the bin, size with one factor 0.70 common to all bands; pulls <= 1.4 at b = 1, 3, 5, 7), and the b = 7 feature was predicted before being seen on this cell. They do not predict (i) the per-class level (the det part overshoots by 1.3-2x; the cross terms between cores are negative and larger than the own terms off-resonance), (ii) the dip at [1.2, 2.0) in both classes (pure cross term), (iii) the contrast on [0.5, 0.71]: DV = -0.34 +- 0.07 at the fresh cell and -0.27/-0.48 at the training cell, against a deterministic +0.04: a transferring non-deterministic class feature (odd-b families have no core-1 shifts there; the k = 3 mod 4 columns are MORE correlated than the k = 1 mod 4 ones at k ~ 0.55-0.65 p, i.e. near k/p = 3/5 and 2/3). The factor 0.70 is the net of the HL singular-series cross terms (10a: own 0.318 + other cores 0.215 - cross 0.177 = 0.356); deriving it is the open point, together with the [0.5, 0.71] contrast.
Labels: identities proved; counts exact (computed); training factor fitted; fresh-cell clauses registered.
