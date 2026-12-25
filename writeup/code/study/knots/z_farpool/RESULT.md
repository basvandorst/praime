# z_farpool: the class-3 far band [4.49, 6.35] on four more cells, pooled over eight (registered)

**Question.** KNOTS 10m/10n and the loop-177 addendum left one residual: class 3, r = k/x_c in [4.49, 6.35], measured about +0.021 +- 0.011 above the thinning rule pooled over four cells (2.0 s.e.). Structure or noise?

**Registration** (`PREDICTION.txt`, sha in `PREDICTION.sha`, written before any prime symbol of the cells). Cells never used before: [1800000, 2000000), [2200000, 2400000), [2700000, 2900000), [2900000, 3100000) (the brief's [1.7e6, 1.9e6) and [1.9e6, 2.1e6) overlap the used cells [1.6e6, 1.8e6) and [2.0e6, 2.2e6) and were shifted). Class 3 only, bins 25-27 of the 1/6-octave grid, 2500 odd squarefree moduli per bin, 16-group prime jackknife; `farpool.py` is `z_farfield/farfield.py` with the cell as argument. Predicted V_3 (wide band): -0.0179, -0.0255, -0.0251, -0.0167. Clause: pooled excess over all eight cells within +-0.014 -> noise; above +0.014 -> structure. Predicted: noise (HL b-family correction < 0.0005 in this band; the reference is the exact integer set of the window).

**Measurement** (`pool.log`, `pool.json`, `meas_*.json`):

| cell | V3 pred | V3 meas +- jk s.e. | excess |
|---|---|---|---|
| [1.8e6, 2.0e6) | -0.0179 | -0.0277 +- 0.0202 | -0.0098 |
| [2.2e6, 2.4e6) | -0.0255 | -0.0470 +- 0.0186 | -0.0214 |
| [2.7e6, 2.9e6) | -0.0251 | -0.0183 +- 0.0249 | +0.0068 |
| [2.9e6, 3.1e6) | -0.0167 | +0.0039 +- 0.0266 | +0.0207 |

Pooled new four: -0.0055 +- 0.0109. Pooled all eight (inverse-variance, with the loop-177 values +0.014 +- 0.023, +0.007 +- 0.024, +0.037 +- 0.019, +0.019 +- 0.011): **+0.0110 +- 0.0066 (1.7 s.e.)**. Clause: **NOISE, pass.** All 12 new bins within 2 s.e. of the rule (max pull 1.4).

**Verdict.** The class-3 far-band excess did not reproduce on independent cells (the new four average slightly below the rule). The whole-profile rule stands with no open residual in the far field at the 0.014 level; the per-cell far dip of class 3 (-0.02 to -0.05) is as thinning says. No diagnostic split (k mod 3, k mod 5) was needed. Labels: registered (clause), computed (pooling).
