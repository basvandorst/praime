# Mixed-scaling law (9rr): registered test. Verdict: REFUTED. Every feature of V(r), the k ~ p peak included, scales per pair.

Fork hand-off, 24 Dec 2026, scratch only (no git, no repo edits). Files: `PREDICTION.txt` (registered 18:20 UTC before any test column sum), `ref.py`/`ref.log` (reference profiles of cell8 and S8 on the 24-bin grid), `colsums.py` (column sums, outer loop over primes, 16 prime groups), `C1_8.log`, `B_8.log`, `C1_all.log` (runs), `analyze.py`, `C1_8_an.log`, `B_8_an.log`, `C1_all_an.log` (profiles, features, bootstrap, quarters). Large npz intermediates deleted.

Setup. V(r) = mean over odd squarefree k in a log-bin of (S_k^2 - P_k)/P_k, r = k/x_c, 9jj grid (24 bins 0.02..9). Features: peak = bin [0.911, 1.174); dip = bins [1.174, 1.954) pooled; far = bin [6.977, 9). Reference cell8 (p = 1 mod 8, [200000, 280000), (N-1)/x_c = 0.00674): peak +0.257 +- 0.026, dip -0.0855 +- 0.007, far -0.0237 +- 0.004. Hypotheses: H_V = per-column (N-independent); H_K = per-pair, V proportional to (N-1)/x_c; the registered MIXED law = peak H_V, dip and far H_K. Discriminator: N varied at fixed x_c by prime subsampling (quarters of C1 by prime index mod 4; a seeded 1/3 of the primes of B). Errors: 16-group prime bootstrap with the correct resample baselines; quarters: spread of the four.

| cell (p = 1 mod 8) | (N-1)/x_c | rho | feature | measured | H_V | H_K | mixed law | verdict |
|---|---|---|---|---|---|---|---|---|
| C1 = [500000, 700000), N = 3750 | 0.00634 | 0.940 | peak | +0.2499 +- 0.0221 | +0.257 | +0.242 | +0.257 | pass (no power) |
| | | | dip | -0.0752 +- 0.0068 | -0.0855 | -0.080 | -0.080 | pass |
| | | | far | -0.0202 +- 0.0020 | -0.0237 | -0.0223 | -0.0223 | pass |
| C1/4, N = 937 (mean of 4) | 0.00158 | 0.235 | peak | +0.0651 +- 0.0020 (quarters 0.064, 0.060, 0.069, 0.067) | +0.257 | +0.060 | +0.257 | **FAIL** (H_V 96 s.e.; H_K 2.5 s.e.) |
| | | | dip | -0.0212 +- 0.0014 | -0.0855 | -0.020 | -0.020 | pass (H_V 46 s.e. away) |
| B = [1500000, 2100000), 1/3 of primes, N = 3467 | 0.00195 | 0.290 | peak | +0.0856 +- 0.0077 | +0.257 | +0.075 | +0.257 | **FAIL** (H_V 22 s.e.; H_K 1.4 s.e.) |
| | | | dip | -0.0260 +- 0.0026 | -0.0855 | -0.025 | -0.025 | pass (H_V 23 s.e. away) |
| | | | far | -0.0074 +- 0.0012 | -0.0237 | -0.0069 | -0.0069 | pass (H_V 14 s.e. away) |
| B/4, N = 867 | 0.00049 | 0.0725 | peak | +0.0211 +- 0.0026 | +0.257 | +0.0186 | | H_K 1 s.e. |
| | | | dip | -0.0054 +- 0.0003 | -0.0855 | -0.0062 | | H_K |

Clauses: (A) peak: C1 pass, C1/4 fail, B fail. (B) dip: pass, pass, pass. (C) far: C1 pass, B pass (C1/4 far not formed: group sums stored to 3 x_c only). Refutation clause (any feature > 4 s.e. from the mixed law) TRIGGERED by the peak at C1/4 and B. **The mixed law is refuted; pure per-pair scaling (H_K) fits every feature at every N.**

Universal per-pair profile U(r) = V(r) x_c/(N-1) (kernel-unit form), from the five 1 mod 8 data sets: peak U = 38.1 (cell8), 39.4 (C1), 41.2 (C1/4), 43.9 +- 4 (B), 43 +- 5 (B/4); dip U = -12.7, -11.9, -13.4, -13.3, -11.1; far U = -3.5, -3.2, -, -3.8, -. Constant within errors over a factor 14 in (N-1)/x_c and a factor 7.5 in x_c. *(computed)*

Why 9rr saw a "mixed" scaling: its reference S8 ([16000, 32000)) is a factor-2 wide cell; r = k/x_c then varies by a factor 2 across the cell's primes, which smears the one-bin-wide peak (S8 peak +0.140 against +0.257 for the factor-1.4 cells at nearly equal (N-1)/x_c: 0.0172 vs 0.0067 would have predicted +0.66 under H_K; the blur, not the scaling, is the difference). The dip (three bins wide) is blurred less, so it looked per-pair. The present test keeps the relative width fixed (factor 1.4) and varies N alone. *(computed; explanation heuristic)*

Secondary, unregistered: all primes of C1 (N = 15005, (N-1)/x_c = 0.0254): peak +0.0545 +- 0.0074, dip -0.0400 +- 0.0047, far -0.0154 +- 0.0020, i.e. U = 2.1, -1.6, -0.6: class mixing cancels most of the per-pair signal (9qq: mixed classes give 0 where same classes give -2), so the all-primes profile is not the 1 mod 8 profile scaled.

Labels: registration and runs computed; mixed law refuted; H_K supported at 1-2.5 s.e. on all nine feature values; explanation of the S8 discrepancy heuristic.
