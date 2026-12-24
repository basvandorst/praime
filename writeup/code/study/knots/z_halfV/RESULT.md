# The determined half of the column-variance profile: registered test on a fresh p = 1 mod 8 cell

Fork hand-off, 24 Dec 2026, scratch only (no git, no repo edits). Files: `geom.py`/`geom.log` (derived K_0), `poisson_chk.py` (one-pair Poisson check), `PREDICTION.txt` (registered 17:38:04 UTC, before any column sum), `colsums16.py`/`colsums16.log` (all n <= 3e7, 16 prime groups to 4.8e6), `analysis.py`, `analysis.log` (profile), `analysis_F.log` (closure), `profile.npy`, `F_rows.npy`.

Cell: primes p = 1 mod 8 in [200000, 280000): N = 1597, x_c = 236643, (N-1)/x_c = 0.00674 (S8 cell of 9oo: 0.0172).

## 1. The determined half (derived)
Window space: F(lambda) = K_0(lambda) + D(lambda) (Poisson + Moebius, 9ff/9oo). F_- := (F - D)/2 = K_0/2, F_+ := (F + D)/2 = F - K_0/2.
K_0 from the core-1 dual frequencies n = 2^e m^2 (m odd; class 1 mod 8 so chi_N(2) = 1) minus the m-side odd-square mean field, Moebius a <= 61: **K_0 = -2.00 kernel units, flat in lambda from 0.5 to 100** (-2.000 to -2.011). One-pair check of the Poisson identity (p = 22441, p' = 22697): LHS = RHS to 1e-4 relative; the core-1 dual part equals the m-side mean field to 3-5 %, the remainder being the kernel law. (A first version double-counted even m; found by that check.)
So **F_-(lambda) = -1.00 for every lambda**: the determined half is featureless, and in r-space V_-(r) = K_0 (N-1)/(2 x_c) = -0.0068, a constant (its Mellin transform is a point mass at u = 0, not on the critical line; the 9oo "phase fixed, modulus free" statement concerns the non-constant part, for which the determined half is zero). Every feature of the near field is in the free half. *(derived; checked)*

## 2. Fresh cell: closure and the free half (computed; `analysis_F.log`)
| lambda | F | s.e. (16-group block bootstrap) | D | kern(data) | F - D - K_0 | F_- | F_+ | a_max |
|---|---|---|---|---|---|---|---|---|
| 0.5 | +6.16 | 1.24 | +6.90 | -1.79 | +1.26 | -0.37 | +6.53 | 7 |
| 0.75 | -4.07 | 0.84 | -3.33 | -1.82 | +1.27 | -0.37 | -3.70 | 7 |
| 1 | -4.48 | 0.71 | -3.48 | -1.85 | +0.99 | -0.50 | -3.98 | 7 |
| 1.5 | -1.48 | 0.64 | +0.13 | -1.91 | +0.39 | -0.81 | -0.67 | 11 |
| 2 | -0.20 | 0.54 | +1.55 | -1.93 | +0.26 | -0.87 | +0.68 | 13 |
| 3 | -0.18 | | +1.45 | -1.96 | +0.37 | -0.82 | +0.63 | 17 |
| 4 | -1.07 | | +0.74 | -1.97 | +0.20 | -0.90 | -0.17 | 19 |
| 6 | -0.50 | | +1.38 | -1.98 | +0.12 | -0.94 | +0.44 | 23 |

The residual falls with a_max as the truncated Moebius tail (positive: saturation deficits enter with mu = -1), 0.99 -> 0.12 from a_max 7 to 23.

## 3. Profile V(r) on odd squarefree k (`analysis.log`; block-bootstrap s.e.)
peak [0.871, 1.102): **+0.276 +- 0.027**; [1.102, 1.395): 0.00; dip [1.395, 1.766): **-0.105 +- 0.013**; [1.766, 2.236): -0.080 +- 0.010; [2.831, 3.584): +0.057 +- 0.011; [3.584, 4.537): -0.056 +- 0.008; [4.537, 5.743): +0.032 +- 0.006; orthogonality side r < 0.1: -0.13 to -0.17 (+- 0.05 to 0.10); plateau r in [20, 120]: -0.012 +- 0.002 (bin values -0.001 to -0.021).

## 4. Verdict on the registered clauses
- (A) closure |F - D - K_0| <= 0.30 at lambda = 2, 3, 4, 6: 0.26, **0.37**, 0.20, 0.12: **fail at lambda = 3** (one of four), pass at the other three; lambda = 1: 0.99 vs 0.9 (**marginal fail**), lambda = 1.5: 0.39 pass. Refutation (> 1.5) not triggered. The misses are at the truncation-limited points and have the sign of the missing tail.
- (B) free half dominates: max |F_+| = 6.5 (4.0 without the noisy lambda = 0.5), spread 4.7 (> 2) while F_- = -1.00 flat: **pass**.
- (C) F(1): measured -4.48 +- 0.71; H_K (-3.3): 1.7 s.e., **pass**; H_V (-8.4): 5.5 s.e., **excluded**.
- (D) dip bin: -0.105 +- 0.013; H_K (-0.078 +- 0.02): 1.1 s.e., **pass**; H_V (-0.20): 7 s.e., **excluded**.
- (E) plateau: -0.012 +- 0.002 vs derived -0.0135: **pass** (H_V -0.033 excluded by 10 s.e.).
- (F) features: all in F_+ (F_- flat): dip at lambda ~ 1 (F_+ = -4.0), excess at lambda = 2-3 (+0.65), nothing in F_-. As registered.

**Scaling result (registered as competing hypotheses):** dip, plateau and the lambda = 1 pair term scale like kernel units (per-pair 1/sqrt(pp'), H_K), not like V-universality in V units; so the 9jj "V(r) universal" statement must be read in kernel units (its cells had similar N/x_c).

## 5. New, unregistered
The **peak at k ~ p does not follow H_K**: +0.276 +- 0.027 here against +0.118 on the S8 cell (H_K would give +0.046, 8 s.e. away) and +0.26 on the 9mm D2 cell (1 mod 4, N = 764): the k ~ p peak is universal in V units (~ +0.27 per column), i.e. it grows relative to the kernel-unit features as N/x_c falls. Mixed scaling: the resonance at k ~ p is a per-column O(1) effect (shift structure p - k, 9mm/resonance addendum), the dip and plateau are per-pair 1/sqrt(pp') effects. To be registered on a further cell before use.

## Labels
K_0 and F_- = K_0/2: derived (narrow cell, universality), checked by the one-pair Poisson identity. Closure, profile, F_+: computed. Clauses A-F: registered; A fails at one of four strict points and marginally at lambda = 1, B-F pass with H_K. Section 5: unregistered observation.
