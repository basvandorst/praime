# X29 results: where does 3 - 2.66 live? Band-resolved c at fresh x

Work dir /home/bas/tien-experimenten/nacht/x29_cbands. Written 2026-12-18 [[TIME]] UTC.

## 1. Outcome in five lines

[[OUTCOME]]

## 2. Registration timeline (UTC, 2026-12-18; mtimes, all files read-only)

| step | time |
|---|---|
| gates (energy5 kappa 0.262459914 at 2^22 identical to X15; lin29 totals identical to X15; hl29 non-band lines byte-identical to X17 at 2^24) | 09:14-09:15 |
| calibration queue, x <= 2^24 only (cal/) | 09:15-09:22 |
| THEORY_x29.md + .sha256 (mechanism profiles, written before any band-resolved data was opened) | 09:19:44 |
| hl29 at 2.2e8 started (theory only) | 09:26:28 |
| REG_x29.md + .sha256 (primary rules R1, R1b, R2; 5 fresh x) | 09:28:20 |
| REG_x29_2 (3 extra fresh x, secondary) | 09:37:52 |
| first fresh prime data (energy5 2.2e8 finished) | 09:43:52 |
| REG_x29_3 (data-suggested T3ZONE hypothesis, R3a/R3b, tested only on x without data) | 09:47:40 |
| REG_x29_4 (two-line structure alpha + beta g, R4a-R4d, same test set) | 09:49:37 |

[[PERX_TIMELINE]]

## 3. Method (exact band bookkeeping)

Every model term is a sum over even h, so it splits over h-bands exactly. Per band b (h/x in [0,.125), [.125,.281),
[.281,.5), [.5,1) = B1..B4; W1 shares 0.234, 0.249, 0.267, 0.250):

    c_raw(b)  = (E2_b/D - d_b - T3_b - T4_b) / w_b          w_b = W1_b/D
    c_nl(b)   = c_raw(b) - V_b / w_b                         (all realised Q0 = 2310 linear energy removed)
    c_corr(b) = c_nl(b) + K_th s_b (x^2/D) / w_b              (= X15/X23 correction restricted to the band; K_th = 1.771)

E2_b: energy5's 32 h-bins (unchanged engine). T3_b, W1_b, T4_b: hl29 = hl17 plus per-stratum output (strata = h-bins;
T4_b = avg-fold GREG coefficients times stratum totals plus the stratum's cross-fitted residual mean; validated
unbiased per band against exact T4 at 2^17, 2^18 with 20 seeds, se scaled 1.25). V_b: lin29 = lin.c plus per-bin
output. d_b: smooth diagonal share, checked against the exact pair diagonal (error <= 1.4e-4 at 2^20, <= 0.003 in c at
the fresh x). s_b: K shares from realised V on 161 x in 2^20..2^24: 0.129, 0.177, 0.262, 0.431 (grid mean K 1.782 vs
theory 1.771). W1-weighted mean of c_corr(b) = global c_corr exactly.

## 4. What the development data (x <= 2^24) showed before the fresh runs

[[DEV]]

## 5. Fresh-x results

[[TABLES]]

## 6. Verdicts

[[VERDICTS]]

## 7. Interpretation: which mechanism

[[INTERP]]

## 8. Rigorous vs heuristic

[[RIGOR]]

## 9. Files

[[FILES]]
