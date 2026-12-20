# X17 results: audit of hl7's T4 and a 3x faster T4 estimator

Work dir /home/bas/tien-experimenten/nacht/x17_exactT4. Registration: REG_x17_1.md (frozen 2026-12-18 00:02:12 UTC,
sha256 a9295095068ef96cc25febe7d25eac9ae1a89c74a72f63547b2563b5032a2e56 in REG_x17_1.sha256, read-only), written before
any production run (first production run started 00:04:25 UTC). Frozen files (read-only): hl17.c
(6ca9434e3e27415ad6d5ec671c943eb7a419f5b36deaf65edc70aaa217087b87), prod_queue.sh (85bb3b11...), ana17.py (2e3c38dc...).

## 1. Audit of hl7 (goal 1)

| check | method | result |
|---|---|---|
| C4p | quad precision via prime zeta (c4check.c): 0.307494878758893163972 | hl7 relative error -2.2e-8 (2^16) ... -9.6e-12 (2^24) ... -1.9e-12 (2^29); effect on T4 -2.2e-5 (2^16), -4.3e-6 (2^29) kappa units: negligible |
| TWO_C2 | same | correct to 1e-24 |
| normalisation C4p x tables vs TWO_C2^2 S(h)^2 (THEORY_x5 s.1) | rowcheck.c: independent long double row = S^2 (4 sum_k prod_p rho_p(2k)(Y-2k) - Y^2), with prod_{p>=5}(1-4/(p-2)^2) = 0.396880363836864021 in quad (no C4p, no A/B tables, no divisor expansion, no 3-adic passes) | 2^16: agrees to 2.2e-8 S^2Y^2 = exactly the C4p error. 2^26, 10 rows from j = 1 to 3.3e7: hl7 - check = -3.725e-12 S^2Y^2 = the C4p error (-3.724e-12) to within 1e-15 S^2Y^2 (val/rowcompare_67108864.txt). Rows are 1.4e-6..3.6e-5 of S^2Y^2, so the row code is exact to ~1e-9 of the signal |
| precision of tables / accumulation | same comparison | no float-type effect left: residual 1e-15 of S^2Y^2, times leverage sumS2W2/D (1e3 at 2^16, 2.3e6 at 2^29) = at most 2e-9 kappa |
| exact T4 vs sampled | all rows at 2^16..2^19 (hl17x exact mode) | old files z = +1.50, +1.04, -0.80, -0.08 |
| estimator bias | 40 independent seeds per x, K = 1024, vs exact | hl7 estimator: mean offset +0.0004, +0.0010, -0.0005, +0.0007 (each +- 0.0007..0.0009); se calibrated (true sd / mean se 0.92-1.05) |

## 2. Faster T4 (goal 2): hl17

Exact T4 costs about x^2/8 table products (2^19: 3.5 min; 5.4e8: about 3.6e16, out of reach), and the
Ramanujan/Fejer expansion does not converge usefully (each odd squarefree q contributes a bounded periodic Fejer term
of size about 4^omega(q) S(h)^2, and the -Y log Y deficit is a collective effect of all q up to Y), so no exact shortcut
was found. The gain came from variance reduction, found on the exact populations 2^16..2^19:

* The per-row residual of hl7's model is not noise. It is dominated by [3|j] and [5|j] times smooth functions of Y/x
  (autocorrelation of the residual in j: -0.27 at lag 1, 0.60 at lag 3, 0.84 at lag 15, 0.89 at lag 105; the [3|j]
  shift changes sign across the j range, so a constant [3|j] feature cannot absorb it). Reading: Fejer terms of large
  moduli q = 3q', 5q' have periods in Y comparable to x.
* hl7 fits y = r/v unweighted, although the estimator error is in r = v y units, so the fit is dominated by the cheap,
  irrelevant small-Y rows. Fitting in r units (weights v^2) alone gives 2.5x; adding [p|j] x Legendre(Y/x)
  interactions for p = 3, 5, 7 gives 3.8-4.0x on the exact populations. More features (degree 8, primes to 13) add 1-2%.
* hl17 keeps hl7's rows and stratification and replaces the estimator by an 8-fold cross-fitted weighted GREG with 24
  features (exactly design-unbiased: the coefficients used for a sample never see it). Seeding by splitmix64.

Validation (all before registration except where stated):

| x | K | estimator | mean offset from exact (kappa) | true sd | mean reported se | true sd / se |
|---|---|---|---|---|---|---|
| 65536 | 1024 | hl7 GREG | +0.00036 +- 0.00085 | 0.00539 | 0.00518 | 1.04 |
| 65536 | 1024 | hl17 full-sample | +0.00018 +- 0.00020 | 0.00129 | 0.00136 | 0.94 |
| 65536 | 1024 | hl17 cross-fit (primary) | -0.00003 +- 0.00021 | 0.00135 | 0.00147 | 0.92 |
| 131072 | 1024 | hl7 GREG | +0.00099 +- 0.00081 | 0.00514 | 0.00505 | 1.02 |
| 131072 | 1024 | hl17 full-sample | +0.00063 +- 0.00024 | 0.00154 | 0.00134 | 1.16 |
| 131072 | 1024 | hl17 cross-fit (primary) | +0.00034 +- 0.00024 | 0.00151 | 0.00145 | 1.04 |
| 262144 | 1024 | hl7 GREG | -0.00047 +- 0.00069 | 0.00439 | 0.00480 | 0.92 |
| 262144 | 1024 | hl17 full-sample | +0.00018 +- 0.00020 | 0.00129 | 0.00132 | 0.97 |
| 262144 | 1024 | hl17 cross-fit (primary) | -0.00004 +- 0.00020 | 0.00127 | 0.00145 | 0.88 |
| 524288 | 1024 | hl7 GREG | +0.00066 +- 0.00078 | 0.00493 | 0.00471 | 1.05 |
| 524288 | 1024 | hl17 full-sample | +0.00027 +- 0.00026 | 0.00164 | 0.00129 | 1.27 |
| 524288 | 1024 | hl17 cross-fit (primary) | +0.00003 +- 0.00027 | 0.00172 | 0.00143 | 1.21 |

Same-sample se ratio (hl7 estimator / hl17 cf, K = 1024): 3.5 (2^16), 3.5 (2^17), 3.3 (2^18), 3.3 (2^19), 3.05 (2^24),
2.85 (2^26), and the production runs below. In true-sd terms at 2^16..2^19: 4.0, 3.4, 3.5, 2.9.

## 3. T4_new table (kappa units, T4 = d4/D, D the exact diagonal of the prime-data file)

T4_new = hl17 d4cf (8-fold cross-fitted weighted GREG), K = 1024, registered seeds, C4p-corrected (corrections
+2.4e-6..+4.3e-6, below the last digit shown). Old = the hl7 file in x5/x14/x15/x16 hl/ (K = 2048 or 4096).
X16 interpolated = PRED16.json (degree-3 fit in 1/log x over 17 hl7 files), where it exists.

| x | run | T4_new | se_new | T4_old (hl7 file) | se_old | old - new (z) | X16 interpolated T4 | same-sample se ratio hl7/hl17 |
|---|---|---|---|---|---|---|---|---|
| 536870912 | registered | -0.78763 | 0.00124 | -0.78713 | 0.00231 | +0.00050 (+0.19) |  | 2.88 |
| 480000000 | registered | -0.79009 | 0.00109 | none |  |  | -0.78976 +- 0.00135 | 2.93 |
| 430000000 | registered | -0.79326 | 0.00113 | -0.79636 | 0.00269 | -0.00310 (-1.06) |  | 3.25 |
| 380000000 | registered | -0.79397 | 0.00121 | none |  |  | -0.79354 +- 0.00109 | 3.09 |
| 340000000 | registered | -0.79692 | 0.00134 | -0.79495 | 0.00252 | +0.00196 (+0.69) |  | 2.62 |
| 300000000 | registered | -0.79724 | 0.00123 | -0.79412 | 0.00262 | +0.00312 (+1.08) | -0.79749 +- 0.00091 | 3.01 |
| 268435456 | registered | -0.79801 | 0.00123 | -0.79929 | 0.00252 | -0.00128 (-0.46) |  | 2.86 |
| 67108864 | pre-registration validation | -0.82632 | 0.00130 | -0.82774 | 0.00208 | -0.00142 (-0.58) |  | 2.85 |
| 16777216 | pre-registration validation | -0.85789 | 0.00131 | -0.86150 | 0.00266 | -0.00361 (-1.22) |  | 3.05 |

ana17.py output (registered analysis; c uses the raw kappa of the e-files, T3 = n3x2_hl/D, W1 = 2 sumS2W):
```
x            T4_new(cf)    se_new   T4_w       se_w     T4_old      se_old   old-new   z     c_new   +-     c_old   C4p_corr_old
 268435456  -0.79801  0.00123  -0.79794  0.00115  -0.79929  0.00252  -0.00128  -0.46  2.469  0.091  2.563  +2.4e-06
 300000000  -0.79724  0.00123  -0.79687  0.00113  -0.79412  0.00262  +0.00312  +1.08  2.396  0.091  2.164  +2.7e-06
 340000000  -0.79692  0.00134  -0.79672  0.00118  -0.79495  0.00252  +0.00196  +0.69  3.331  0.101  3.183  +2.9e-06
 380000000  -0.79397  0.00121  -0.79382  0.00114  +nan  nan  +nan  +nan  2.630  0.092  nan  +nan
 430000000  -0.79326  0.00113  -0.79316  0.00107  -0.79636  0.00269  -0.00310  -1.06  2.697  0.087  2.937  +3.6e-06
 480000000  -0.79009  0.00109  -0.78997  0.00102  +nan  nan  +nan  +nan  2.602  0.085  nan  +nan
 536870912  -0.78763  0.00124  -0.78746  0.00113  -0.78713  0.00231  +0.00050  +0.19  2.420  0.098  2.380  +4.3e-06
pooled old-new (all 5 x): +0.00025 +- 0.00126  z=+0.20
pooled relative (old-new)/|T4|: +0.032% +- 0.158%
H16 (T4 shift explains c_th=3.3125): mean needed shift -0.00878; pooled (new-old)-needed +0.00865 +- 0.00126 z=+6.87
```

## 4. Verdicts under the registered rules (REG_x17_1.md)

* **R1, bias of the old T4: no bias detected.** Pooled over the 5 registered x with an old value (2^28, 3e8, 3.4e8,
  4.3e8, 2^29, all >= 1e8, so both R1 groups coincide): old - new = +0.00025 +- 0.00126 (z = +0.20); relative
  +0.03% +- 0.16% of T4. 95% bound: |bias of old T4| < 0.0027 in kappa units (< 0.34% of T4). Per x the differences
  are -1.06 .. +1.08 sigma. The pre-registration validation runs agree (2^24: -1.22 sigma, 2^26: -0.58 sigma), and at
  2^16..2^19 the old values sit within 1.5 sigma of the exact T4, with the estimator unbiased over 40 seeds per x.
  The audit found no defect: constants, normalisation, table precision, accumulation and truncation are all good
  to 1e-9 of the signal or better (section 1); the only systematic error, C4p's finite-prime tail, moves T4 by at most
  2.2e-5 (2^16) and 4.3e-6 (2^29).
* **R2, X16's T4-bias hypothesis: excluded.** The shift that would make c = 3.3125 at each x (raw kappa) averages
  -0.0088 in kappa units (about 1.1% of T4, T4 more negative). Measured new - old minus needed: +0.0087 +- 0.0013,
  z = +6.9. X16's own stated size, 0.6% of T4 (-0.0048), is excluded at z = 3.6 too: measured new - old is
  -0.0003 +- 0.0013. So T4 is not what makes measured/derived drop to about 0.78 at 3e8..5.4e8.
* **R3, error target 0.0008: FAIL (as predicted in the registration).** Median se_new over x >= 3e8 is 0.00122
  (range 0.00109-0.00134), against 0.0023-0.0027 for the old files. hl17 gives 2.6-3.3x lower se than the hl7
  estimator on the same sample at K = 1024 (about 8-11x in run time at fixed se). 0.0008 at 5.4e8 needs K of about
  2500 (about 65 min here).
* **R4.** Registered and done: 2^29, 4.8e8, 4.3e8, 3.8e8, 3.4e8, 3e8, 2^28 (the seven largest x). Not done: 2.3e8 (started 02:18:28, killed by the queue at the 02:22 stop), and 2e8, 1.6e8, 2^27, 1.2e8, 1e8, 2^26, 2^25, 3e7, 2e7, 2^24, 1e7, 2^23 .. 2^16 (never started).

## 5. Honest caveats

* Only the x listed as registered were run with the frozen method; the queue (descending x, K = 1024) reached
  the seven largest x (2^28 .. 2^29) by the 02:22 UTC stop; 2.3e8 was killed at the stop and the 19 smaller x were never
  started (each costs 0.5-11 min; a later agent can fill them with the same command). The 2^24 and 2^26 rows are pre-registration
  validation runs (seed 424242), labelled as such; they are honest draws of the same method but were not covered by
  the registration.
* The comparison old vs new has only 5 x with an old value (3.8e8 and 4.8e8 had no hl7 run; X16 interpolated
  them). The pooled se of old - new (0.0013) is dominated by the old se.
* hl17's error target 0.0008 is not met at K = 1024 (se 0.0011-0.0013 at 3.4e8-5.4e8). The measured same-sample gain is
  2.6-3.3x in se at large x (about 7-11x in run time at fixed se); se 0.0008 at 5.4e8 needs K of about 2500, i.e. about
  65 min on this box.
* The bias tests are design-based: they show the old sampling estimator is unbiased for the HL quantity that hl7's
  row() defines. Row exactness itself was checked independently at 2^16 and 2^26 (to 1e-15 of S^2Y^2 beyond the known
  C4p error). Not checked: rows at x >= 2^27 against the independent code (memory would have competed with the
  production run). Nothing x-dependent is left in that comparison except table length and C4p, whose error was
  computed exactly at every x.
* c values in the table use the raw kappa of the e-files (no zeta-zero denoising), so they differ from X15's denoised
  c; only differences between old and new T4 are what this agent measured. Any c-model comparison using T4_new on
  these known kappa values is post hoc.
* REG_x17_1 item 5 contained a wrong claim about correlated xorshift seeds; withdrawn in CORR_x17_1_20261218.md
  (sha256 caac353c...), method and rules unchanged.

## 6. For the blind racer

`cd /home/bas/tien-experimenten/nacht/x17_exactT4; gcc -O2 -march=native -o hl17 hl17.c -lm;`
`ulimit -v 1300000; nice -n 10 ./hl17 <x> 1024 $((x % 1000003 + 1717)) > out.txt` (needs 2.13 bytes per unit x, so
x up to about 5.4e8; about 22-27 min at 4.3e8-5.4e8 with the other core busy). Use d4cf_est, d4cf_se and the C4p
correction of ana17.py; T4 = (d4cf_est + eps (d4cf_est + sumS2W2)) / D, eps = 0.307494878758893164 / C4p - 1.
For se <= 0.0008 at 5e8 use K = 2560 (K must be a multiple of 256 so that the 8 folds are balanced in each of the 32 strata).
