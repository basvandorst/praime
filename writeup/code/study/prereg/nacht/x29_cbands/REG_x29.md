# X29 registration: band-resolved c at fresh x (where does 3 - 2.66 live?)

Registered 2026-12-18 (time = mtime of REG_x29.sha256). Nothing below may be edited after registration; corrections
go in new dated files. Theory written and frozen first: THEORY_x29.md (THEORY_x29.sha256, 09:19:44 UTC).

## Status at registration

* Fresh x, fixed order: 220000000, 280000000, 130000000, 170000000, 460000000. A search of the whole programme tree
  (file names and md/log/sh/py/json contents) finds no data of any kind at these x. NO prime data (energy5, lin, sieve)
  exists at them. The only run started before registration: queue.sh, hl29 at 220000000 (theory only, started
  09:26:28). queue.sh waits for REG_x29.sha256 before writing any PRED and runs energy5/lin29 of an x only after its
  PRED is registered (sha256 + chmod a-w). One heavy process at a time (hl29, then energy5, then lin29, sequential).
* Engines: energy5.c byte copy of X23 (c2a1ccd2...). hl29.c = hl17.c (6ca9434e...) plus per-stratum output
  (gate: at 2^24 seed 424242 every non-band line is byte-identical to X17's val/hl17_16777216.txt; band sums reproduce
  d4cf_est to 2e-13, d4cf_se in quadrature to 5e-8, n3, sumS2W, sumS2W2 to 2e-13). lin29.c = lin.c plus per-bin output
  (gate: totals byte-identical to X15's lin_train/l4194304_2310.txt). energy5 gate kappa 0.262459914 at 4194304,
  identical to X15's gate file.
* Development / calibration (x <= 2^24 only, cal/): energy5, lin29, hl29 (K = 2048) at 9 x log-spaced 2^20..2^24;
  exact T4 and 20 seeds at 2^17, 2^18; exact pair diagonal per bin at 2^18, 2^20 (diagcheck.c); lin29 at 161 x
  log-spaced 2^20..2^24 (K shares).

## Definitions (per band b; THEORY_x29.md sect. 1)

Bands B1..B4 = h-bins [0,4), [4,9), [9,16), [16,32) of 32 (h/x in [0,.125), [.125,.281), [.281,.5), [.5,1)).

    c_raw(b)  = (E2_b/D - d_b - T3_b - T4_b) / w_b,   w_b = W1_b/D_th
    c_nl(b)   = c_raw(b) - V_b / w_b
    c_corr(b) = c_nl(b) + K_th s_b (x^2/D) / w_b,     K_th = 1.771 (X28 theory), s_b = K share

* d_b: smooth diagonal share (bands.py dshares). Checked against the exact pair diagonal: error <= 1.4e-4 at 2^20
  (falling about as x^-0.7), i.e. <= 0.003 in c at the fresh x.
* T4_b: hl29 band split of the cross-fitted GREG, C4p-corrected. Calibration against exact T4 (20 seeds, 2^17, 2^18):
  per-band mean z -0.29..+0.23 (unbiased), sd of z 0.83..1.52 (mean about 1.06). se scaled by 1.25 below.
* s_b (kshare.json): mean of V_b/x^2 over mean of V/x^2 on 161 x in 2^20..2^24: 0.1290, 0.1771, 0.2624, 0.4314
  (block se 0.002-0.004; per-x sd 0.015-0.020; K mean on the grid 1.782, theory 1.771). Systematic share uncertainty
  used: 0.01 per band. So c_lin(b) = 0.424, 0.547, 0.758, 1.328 (between the I = 2 shape and the flat family limit,
  close to I = 2).
* sigma of c(b) per x: sigma_kappa^2 = (1.25 se_T4,b)^2 + (5e-4)^2, sigma_c = sigma_kappa / w_b. The intrinsic term
  5e-4 is conservative: calibration scatter about a + b/log x per band, minus MC, gives 0 to 2.9e-4.
* Reference (small x, cal2.py, REGCONST_x29.json): c_ref(b) = mean over the 9 calibration x of c_corr(b):
  3.894 +- 0.054, 3.378 +- 0.026, 2.767 +- 0.031, 2.037 +- 0.018 (W1-weighted total 3.001); c_nl ref 3.470, 2.830,
  2.009, 0.708.

What the development data already show (x <= 2^24, stated now): c_corr(b) is far from flat (about 3.9 -> 2.0 over
B1 -> B4), and c_nl(b) even more so. So M1 in its plain form (flat c per band) is expected to FAIL at fresh x as well.
The open question for the fresh x is where the decline from about 3.0 (2^20..2^24) to about 2.64 (1e8..5e8) sits.

## Per-x theory registration (mkpred29.py, from fresh/hl{x}.txt only)

hl29 x 1024 seed (x mod 1000003) + 2929, ulimit -v 1300000, nice 10. PRED_{x}.json holds per band d_b, T3_b, T4_b,
se_T4,b, w_b, m0_b = d_b + T3_b + T4_b, c_lin(b), sigma_c(b), the 8-band theory numbers, and (no verdict weight) the
expected c_corr(b) under each drop shape with the drop set by M_ab2 at K_th. Written, hashed and made read-only
BEFORE energy5/lin29 at that x.

## Decision rules (verdict29.py, frozen; pooled over all completed fresh x, inverse-variance per band)

* GATE: sumR relerr < 1e-12 at every completed x.
* R1 (M1, F2-style flat c, the brief's question): chi2 of pooled c_corr(b) about its weighted mean, sigma^2 =
  sigma_pool^2 + (K-share systematic)^2. chi2 > 11.34 (99 percent, 3 dof): FAIL, M1 rejected. Expected: FAIL.
* R1b (M1 applied to the non-linear part only, c_nl flat): same test on c_nl. Expected: FAIL.
* R2 (main, K-free: c_lin(b) cancels): Delta_b = c_corr(b, fresh) - c_ref(b), sigma^2 = sigma_pool^2 + sem_ref^2. Fit
  Delta_b = A shape_b (one free amplitude) for each registered shape (W1-weighted mean 1):
    EVEN   1, 1, 1, 1                                (decline spread evenly in c)
    PROP   1.298, 1.126, 0.922, 0.679                (uniform amplitude loss of the whole excess, c_ref profile)
    PROPNL 1.555, 1.269, 0.901, 0.317                (amplitude loss of the non-linear excess, c_nl ref profile)
    UNIF   1.408, 1.199, 0.924, 0.500                (M2, X16 uniform relative return)
    WIN    1.368, 1.184, 0.911, 0.566                (M3, X18 window geometry)
    LARGE  0.533, 0.628, 0.821, 2.000                (M4, scale-free edge layer at large h)
    LIN    0.551, 0.711, 0.984, 1.726                (M8, decline located in the mean linear term profile)
    SMALL  4.267, 0, 0, 0                            (M5, small h)
  Families: EVEN {EVEN}, PROP {PROP}, SLOPE {PROPNL, UNIF, WIN}, LARGEH {LARGE, LIN}, SMALLH {SMALL}; family chi2 =
  best member. A shape is REJECTED if chi2 > 11.34. The best family is SUPPORTED if it beats every other family by
  dchi2 >= 4; otherwise UNDECIDED among those within 4. Families >= 4 above the best are "excluded relative to the
  best". If every family exceeds 11.34: "no registered shape fits".
* Secondary (no weight): per-x tables, 8-band profiles of c_corr and c_nl, total c_corr against M_ab2 at K_th.

## Expected separation (stated now; drop -0.36, sigma_Delta about 0.14, 0.12, 0.11, 0.11 for 5 x)

Noise-free chi2 of each shape (column) when the row shape is true:

| true \ fitted | EVEN | PROP | PROPNL | UNIF | WIN | LARGE | LIN | SMALL |
|---|---|---|---|---|---|---|---|---|
| EVEN | 0 | 1.8 | 6.8 | 3.9 | 3.1 | 8.7 | 5.6 | 29 |
| PROP | 1.8 | 0 | 1.8 | 0.4 | 0.2 | 15.7 | 12.3 | 24 |
| SLOPE (UNIF) | 4.0 | 0.5 | 0.5 | 0 | 0.1 | 20.4 | 16.7 | 23 |
| LARGE | 13.2 | 24.0 | 35.9 | 30.0 | 27.9 | 0 | 0.9 | 52 |
| SMALL | 97 | 82 | 70 | 77 | 78 | 115 | 114 | 0 |

So the data can tell large-h and small-h localisation from a spread decline, but EVEN vs PROP vs SLOPE are only
marginally separable (dchi2 about 2-7) with 5 x; with fewer x the separations shrink proportionally.

## Stopping rule (fixed now, in queue.sh)

hl29 of a further x starts only if UTC < 11:20; data of an x starts only if UTC < 11:45; any data run unfinished at
12:05 UTC is killed by PID and that x is "not computed". The verdict uses every x whose data completed.

## Hashes: REG_x29.sha256 (this file, queue.sh, mkpred29.py, verdict29.py, ana29.py, bands.py, tab15.py,
REGCONST_x29.json, kshare.json, cal2_out.json, energy5.c, hl29.c, lin29.c)
