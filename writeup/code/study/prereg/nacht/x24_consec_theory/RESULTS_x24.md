# X24 results: second-order theory of HLc, the tail above z, and a bug in the q = 7 constants

Agent X24, 2026-12-18. Derivations: THEORY_x24.md. Code: src/ (soe.c, soez.c, u3sum.c, los_fixed.py, the analysis scripts). Outputs: out/. Only light computation on stored data and on explicit arithmetic sums; no new prime ranges were sieved.

## 1. Main findings
1. **The q = 7 first-order constants used by X20, X21 and X22 were wrong.** X20's character routine fails for the moduli 7 and 16. For q = 16 the S_0^c(16,v) are also wrong (by up to 0.18; the corrected values match direct sums at H = 2000 to 3e-3), but c2(16) is numerically unchanged. For q = 7, c2 is wrong by up to 3.94. Verified independently via direct singular-series sums.
   * With the corrected constants (out/los_constants_fixed.json), LOS1 has 0/36 wrong-sign cells for q = 7 in all eight stored windows (8/36 before) and is 5 times more accurate.
   * X20's failed rule R2 and X22's correction E2 (for q = 7) both stem from this bug.
   * Corrected pair-level share of the shift for q = 7: 0.55 to 0.58 (X22 said 0.88 to 0.91).
2. **Closed form of the (loglog y/log y)^2 coefficient** (heuristic, conditions in THEORY 4.2):
   delta(a,b) = c1 (LL/L)(1 + (3/4) LL/L) + c2/L + (d2 LL + d3)/L^2 + O((LL/L)^3),  with d1 = (3/4)c1 = (3/8)(1 - phi [a = b]).
   * The pair terms (LOS's retained terms, linear and as products) contribute exactly 0 to it. It comes entirely from connected 3-point singular-series terms.
   * Its input is a new constant: the 3-term singular-series sum satisfies R_3(h) ~ (3/8) h log^2 h, and more generally (3/8) theta_q^2 log^2 for the q-restricted series, theta_q = prod_{p|q}(1 - 1/p). This was identified numerically and then passed a registered test (section 4).
3. **What HLc is, to second order:** PAIRinf + WICK (products of two disjoint pair blocks) + T3 (one connected 3-point block). This truncation reproduces the stored exact model values with a residual that scales like (LL/L)^3: 1.5e-4 to 7e-4 at 1e19 (q = 4: 6e-7).
   * Corollary: no second-order formula can match HLc, and so the data, at 1e13 to 1e19 better than about (LL/L)^3 ≈ 7e-4. The all-orders model is needed there.
4. **The split "pair-level versus 3+-point" (PAPER section 6) depends on the formulation.** With parity in the baseline (q = 3 computed via Q = 6), PAIR misses HLc by 2.7e-4 instead of 2e-3. Only the asymptotic coefficients are canonical.
5. **Tail above z:** the next-order tail is Delta_z(PAIR + WICK + T3) with exact local factors (HLc2). It cuts the z-dependence 23 -> 113 by 3 to 11 times, including q = 7 (3.5e-4 -> 5e-5), where the pair-level tail did nothing. An explicit estimate of the three-coincidence error, about (4/3) gamma^3 e^{-2z/H}/(H^2 log z), gives 3e-6 at z = 113, 2e-5 at z = 71 and 3e-4 at z = 23.
6. **Not obtained:** closed forms for d2 (LL/L^2) and d3 (1/L^2). Their composition is given in THEORY 5. Numerical extraction is ill-conditioned (d3 ≈ -7.5 d2 degeneracy). Moreover the 1/L^2 term inherits a remainder of the smoothed pair sums that does not settle to a constant (natural boundary of the LOS Dirichlet series at Re s = -1).

## 2. Constants (local form; c1, c2 = LOS with corrected characters, d1 = this work)
c1 = (phi/2)(1/phi - [a = b]); d1 = (3/4) c1.

| q | phi | c1 diag / off | d1 diag / off |
|---|---|---|---|
| 3 | 2 | -0.5 / +0.5 | -0.375 / +0.375 |
| 4 | 2 | -0.5 / +0.5 | -0.375 / +0.375 |
| 5 | 4 | -1.5 / +0.5 | -1.125 / +0.375 |
| 7 | 6 | -2.5 / +0.5 | -1.875 / +0.375 |
| 8 | 4 | -1.5 / +0.5 | -1.125 / +0.375 |
| 10 | 4 | -1.5 / +0.5 | -1.125 / +0.375 |

c2 (unchanged from X20 except for q = 7):
* q = 3: diag -0.3696, off +0.3696.
* q = 4: diag -0.2258, off +0.2258.
* q = 5: (1,1) -0.3427, (1,2) +1.7606, (1,3) +2.2820, (1,4) -3.7000, (2,1) -1.5322, (2,3) -0.4072, (3,1) -2.0536, (3,2) +0.6357, (4,1) +3.9284; the rest by (a,b) -> (-b,-a) and diagonal -0.3427.
* q = 10: q = 5 relabelled (1,3,7,9 <-> 1,3,2,4).
* q = 8: diag +0.0158, (1,3) +0.2258, (1,5) -0.4674, (1,7) +0.2258 (cyclic pattern; full table in out/los_constants_fixed.json).
* **q = 7 corrected:**
  * diag +0.2701;
  * (1,2) -3.5203, (1,3) +3.1071, (1,4) -0.9304, (1,5) +2.2699, (1,6) -1.1964;
  * (2,1) +3.4123, (2,3) -5.5391, (2,4) +2.5359, (2,5) -2.9492, (2,6) +2.2699;
  * (3,1) -3.2151, (3,2) +5.4311, (3,4) -4.0915, (3,5) +2.5359, (3,6) -0.9304;
  * (4,1) +0.8224, (4,2) -2.6440, (4,3) +3.9835, (4,5) -5.5391, (4,6) +3.1071;
  * (5,1) -2.3780, (5,2) +2.8411, (5,3) -2.6440, (5,4) +5.4311, (5,6) -3.5203;
  * (6,1) +1.0884, (6,2) -2.3780, (6,3) +0.8224, (6,4) -3.2151, (6,5) +3.4123.
  * Corrected S_0^c(7,v), v = 1..6: -1.16778, +0.03380, -0.49499, +0.21700, -0.31179, +0.88979 (direct sums at H = 4000: -1.16746, +0.03317, -0.49531, +0.21673, -0.31135, +0.89005).

## 3. Checks against stored values (none of these are blind)
### 3.1 Against the exact model values HLc113 (X21's model files), RMS over cells
At L = 43.75 (1e19):

| q | LOS1 (fixed) | LOS1 + d1 term | PAIRinf | SOE (2nd-order truncation) |
|---|---|---|---|---|
| 3 | 4.3e-3 | 1.6e-3 | 1.9e-3 | 7.2e-4 |
| 4 | 4.1e-3 | 1.3e-3 | 1.7e-3 | 5.8e-7 |
| 5 | 6.7e-3 | 3.5e-3 | 4.6e-3 | 4.3e-4 |
| 7 | 7.5e-3 | 6.3e-3 | 5.4e-3 | 5.7e-4 |
| 8 | 5.4e-3 | 2.4e-3 | 1.8e-3 | 1.5e-4 |

* Adding the d1 term alone cuts the first-order error by 1.2 to 3 times. The rest of the second order (d2, d3) is of the same size and is not available in closed form.
* The SOE residual scales as (LL/L)^3 between L = 30 and 44.
* Full tables in THEORY 3.

### 3.2 Against the data (post hoc; z = 113 sieve also at 1e15 to 1e17)

| window | q | sigma | LOS1 fixed | PAIRinf | HLc113 | HLc2 (2nd-order tail) |
|---|---|---|---|---|---|---|
| 1e15 | 7 | 1.8e-4 | 1.14e-2 | 8.40e-3 | 1.76e-4 | 1.48e-4 |
| 1e17 | 7 | 1.9e-4 | 9.10e-3 | 6.63e-3 | 1.65e-4 | 1.59e-4 |
| 1e19 | 3 | 4.2e-5 | 4.35e-3 | 1.92e-3 | 4.7e-6 | 5.3e-6 |
| 1e19 | 5 | 8.4e-5 | 6.78e-3 | 4.66e-3 | 8.1e-5 | 6.8e-5 |
| 1e19 | 7 | 1.3e-4 | 7.50e-3 | 5.38e-3 | 1.18e-4 | 1.07e-4 |
| 1e19 | 8 | 8.4e-5 | 5.44e-3 | 1.81e-3 | 4.2e-5 | 5.3e-5 |

* HLc2 and HLc differ by 9e-6 to 6e-5, below the sampling noise. HLc2 is slightly better for q = 7 in all six windows. That is not significant, and it is post hoc.
* Corrected E_LOS1/E_HLc for q = 7: 60 to 80 (not 119 to 400).
* Full list: src/hlc2_data.py output; q = 7 sign counts: src/los7.py.

## 4. Registered prediction R-A (pure arithmetic, registered 03:02:59 UTC before the test)
Claim: the anchored 3-point singular-series sum U_{0,0}(H) has log^2 coefficient (3/8) theta_Q^2.

| rule | prediction | result | verdict |
|---|---|---|---|
| R-A1 | Q = 3: 0.16667 ± 4% | 0.17293 | PASS |
| R-A2 | Q = 5: 0.24 ± 4% | 0.23988 | PASS |
| R-A3 | Q = 6: 0.041667 ± 6% | 0.04331 | PASS |
| R-A4 (secondary) | off-class \|A\| < 0.35 A_00 for Q = 3, 5 | Q = 3 pass; Q = 5 up to 1.07 A_00 | FAIL |

* The claim passes.
* The secondary failure (Q = 5 off-class log^2 coefficients) is either fit instability at H <= 270 (residuals up to 2e-2) or a genuine off-class log^2. In the second case d1 for q = 5 would change off the diagonal.
* Cheap later test (no sieving): the same fit with N = 40000.
* Files: REGISTRATION_x24.md, REGISTRATION_x24.sha256 (read-only).

## 5. Status
* Rigorous: the block reorganisation of LOS (2.11), the exact pair representation, and the q = 7 bug and its correction.
* Heuristic: d1 = (3/4)c1 (under uniform HL, block power counting, A = (3/8) theta^2, and off-class vanishing), the R_3 constant 3/8 (numerical plus registered test), and the tail estimate.
* Open: d2, d3, and a proof of the 3/8.

## 6. Recommendations to the programme
* Regenerate every q = 7 LOS1 number in PAPER_consec.md (tables 5.1 and 5.2, the R2 discussion, the section 6 shares, E2) with out/los_constants_fixed.json. The q = 16 c2 are fine.
* Replace the pair-level tail by HLc2 (src/soez.c costs seconds), or state the tail error as 3e-6 (z = 113) from THEORY 7.
* Describe the PAIR/3+-point split as formulation-dependent, and give the canonical statement d1 = (3/4)c1 (pair terms contribute nothing to the (LL/L)^2 coefficient).
