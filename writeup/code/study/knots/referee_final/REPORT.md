# Independent referee on the untouched cell E = [1600000, 1800000) (24 Dec 2026 23:50 UTC)

Own code: `pred.py` (derivation, no symbol of a cell-E prime; log `pred150.log`), `measure.py` (exact Jacobi column sums for all 34446 odd squarefree k in [0.95, 1.05] x 1700000 at stride 2, 16-group prime jackknife; log `measure.log`, `measure_s2.json`). PREDICTION.txt registered 23:46:39 UTC (sha f858daa0...), measurement started after.

| quantity | derived (pred.py) | measured | clause |
|---|---|---|---|
| E[C_k]/P class 1 / 3 (HL Goldbach) | 0.0744 / 0.0735 | 0.0738 / 0.0741 | E4 PASS (0.8 %) |
| V_3 = -E[C]/P | -0.0735 +- 0.03 | -0.0746 +- 0.016 | E3 PASS |
| own_1 (square shifts, 10a full local) | 0.2813 | 0.2806 | E5 PASS (0.2 %) |
| V_1 = G_1 + R, R = DER^PNT(12,200) - complement | 0.435 (band [0.375, 0.495]) | 0.5173 +- 0.037 (boot) | E1 FAIL by 0.022 (0.6 s.e.) |
| V_1 - G_1 within 20 % of DER^PNT = 0.409 | [0.393, 0.557] | 0.451 | E2 PASS |
| signs V_1 > 0 > V_3 | | | E6 PASS |

Tally 5/6; refutation clause (V_1 outside [0.25, 0.65], V_3 outside [-0.15, 0]) not triggered. Also measured: V(k = 1 mod 8) = 1.084 +- 0.059, V(5 mod 8) = -0.048 +- 0.028, V(3 mod 8) = -0.079, V(7 mod 8) = -0.070 (consistent with 9yy's class-5 zero).

Judgement. The Hardy-Littlewood pieces (Goldbach term, square-shift own term, class-3 near field) predict the untouched cell to 1 % with no number taken from it. The data-free Farey/PNT block gives the even-class remainder to 10 % (R_E = 0.451 vs DER^PNT 0.409 +- 0.021), but the **sign of the minor-arc complement is not fixed**: on A, C, D the block overshot R by 0.02-0.06, on E it undershoots by 0.042 +- 0.043 (1 s.e.). The 10j statement "complement -0.02 to -0.06" should read "complement within +-0.06 of zero, sign not determined"; the E1 band, built on that sign, is the one failure. Not tested here: Delta_ro (computed -5.17, needs the rough-part column mean), R4 sign, F_q[t]. Labels: HL pieces derived; R block derived + computed (150 moduli, s.e. 0.021); V_1, V_3 registered.
