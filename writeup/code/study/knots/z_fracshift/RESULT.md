# z_fracshift: fractional square-shift families and the saturation law vs the dip [1.2, 2] and the [0.5, 0.71] contrast; registered 2/4

Fork hand-off, 24 Dec 2026 (20:5x-21:2x UTC), scratch only. Files: `frac2.py` (phase det: all core-1 hits k/p ~ u/v, v <= 6, |n| = m^2 <= k, deterministic symbol (v/p); phase V: Legendre tables, column sums, identity check), `analyze2.py` (profiles per k mod 4 and cumulative level v <= L; combination 0.70*det_L + Vsat with the saturation law of z_sat2), `calib.py` (training on cell A against the dense measured profile of z_shiftprofile), `verdict.py/.log`, `PREDICTION.txt` + `.sha` (21:17:37 UTC, before any measured V of cell B was opened), `A_fam.txt`, `B_fam.txt` (per family: hits by k mod 4 and p mod 8), `A_prof6/12.txt`, `B_prof6/12.txt`, `*_unbounded.txt` (first run without the |n| <= k bound, see 3). Moduli: 1 in 50 of the z_shiftprofile grid (det statistics only; measured V taken from z_shiftprofile's dense grid).

## 1. The 2-adic bookkeeping of the fractional families (proved by the identity, checked on 928782 hits with 0 mismatches)
(p/k) = (v/p)(n/p) with n = v k - u p; for |n| = m^2 the symbol is (v/p), and the residue of p mod v is fixed by (u, v, sign n), so each family carries a deterministic sign per class.
Cell A hits: 3/2: both k classes; k = 1 mod 4 hits are exactly the primes 1 mod 8 (10576 = 10576), k = 3 mod 4 hits exactly the primes 5 mod 8: symbol (2/p) = +1 resp. -1 per class, as derived in the brief; 5/4: both k classes, only p = 1 mod 8, symbol +1; 1/3, 3/5, 5/3: k = 3 mod 4 only; 2/3: both (k1 6683, k3 3809); 4/3: both; 1/2: both, symbol (2/p) by p mod 8. Same pattern on cell B.

## 2. Fractional families added to the integer ones (computed)
Every family is a positive own term; the cumulative deterministic part grows with the level v <= L (cell A, class 1 / class 3):
- peak [0.89, 1.0]: det1 +0.36 / 0.00, det6 +1.82 / +0.04 (measured V +0.20 / +0.05 on the dense grid);
- dip [1.26, 2.0]: det1 +0.17 / +0.04, det6 +0.68 / +0.43, Vsat -0.018; measured V -0.100 +- 0.023 / -0.056 +- 0.027;
- band [0.5, 0.63]: Ddet (class 1 - class 3) = +0.03 (L = 1), +0.11 (L = 2), -0.05 (L = 3), -0.54 (L = 6); measured DV = -0.39 +- 0.09.
The 3/2 family adds +0.17 (class 1) and +0.06 (class 3) on [1.41, 1.59]: a positive bump where V is -0.15 / +0.05. So the dip is NOT a deterministic family of any order: all deterministic terms are positive there. Nor is it the saturation (one-level) law, which is -0.018 (A) and -0.0176 (B) on the band.
Class contrast on A (dense V): factor DV/Ddet1 = 0.35 +- 0.06, sign agreement 70 % (14/20); adding fractional levels lowers the factor (0.19, 0.13, 0.06) and does not raise the sign agreement (58, 61, 64 %). The level recipes 0.70*det_L + Vsat overshoot everywhere: mean residual -0.13 (L = 1) to -0.65 (L = 6), 13-64 s.e.

## 3. Unbounded shifts (computed, side result)
Without |n| <= k the identity still holds (2049323 hits, 0 mismatches) but the families with v <= 6 already cover ~200 of the 3920 primes per column with coherent signs (det6 ~ 5 at the peak against V = 0.3): the "deterministic" set is then not sparse and its excess must be cancelled by the other primes: the smooth-rough cross term of 10c again. The resonance regime of 10a/10b is |n| <= k.

## 4. Registered test on cell B [600000, 750000) (verdict.log): 2 of 4
- R1 dip: V_1 = -0.068 +- 0.017 (4.0 s.e.), V_3 = -0.038 +- 0.020 (2.0 s.e.), both negative while det1 = +0.13 / +0.03 and det6 = +0.52 / +0.37; but the pooled dip -0.0555 +- 0.0128 is only 0.2 s.e. below 3*Vsat = -0.053: the "saturation is 3x too small at 2 s.e." sub-clause FAILS (on B the dip is shallower, aspect 1.25; saturation explains ~1/3 of it there, ~1/5 on A). FAIL on the sub-clause; the sign clauses hold.
- R2 level recipes refuted with power: mean residual -0.085 +- 0.007 (-11.6 s.e.) and -0.089 (-11.2) for det1; -0.47 (-64) and -0.54 (-68) for det6. PASS.
- R3 class contrast: factor 0.28 +- 0.06 (in range), sign agreement 55 % (< 60): FAIL; level-6 factor 0.048 (< half) and sign agreement 64 % (<= 70): those parts hold.
- R4 no bump at 3/2: excess over neighbours +0.03 +- 0.04 (0.8 s.e.) and +0.04 +- 0.05 (0.9 s.e.): PASS (the +0.15 / +0.05 deterministic 3/2 term is not visible).
Refutation clause not triggered. [0.5, 0.63]: DV = -0.341 +- 0.070 (not registered, known from loop 156); the only deterministic candidate with the right sign is the level-6 Ddet = -0.54 driven by 3/5 (k = 3 mod 4 only) and 2/3, but the level-6 factor elsewhere is 0.05, so it is not a consistent explanation.

## 5. Reading
The fractional rationals u/v give exact deterministic families with the 2-adic/mod-v sign rules of the brief, but they only add positive own variance; they do not produce the dip (negative in both classes, confirmed at B at 4 and 2 s.e.), nor the [0.5, 0.71] contrast, nor improve the class-contrast prediction. The saturation law accounts for 1/5 (A) to 1/3 (B) of the dip. What remains for the dip and that band is the cross term between the square-shift families and the rest of the column (10c's smooth-rough term, the dual side), not any deterministic family.
Labels: identities proved (checked 0 mismatches); det values computed; A-calibration fitted; B clauses registered (2/4).
