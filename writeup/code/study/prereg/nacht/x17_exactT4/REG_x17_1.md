# X17 registration 1: frozen T4 method and reporting rules

Written 2026-12-18 00:02:12 UTC, before any production run of the new estimator (prod/ is empty;
the only new-estimator values seen so far are the small-x calibration runs and one validation run at 2^24, listed below).

## Facts established before freezing (validation, not targets)

1. Constants. C4p recomputed in quad precision from prime-zeta values (c4check.c): 0.307494878758893163971500. hl7's
   C4p (finite prime sum + E1 tail) has relative error -2.2e-8 at 2^16, -9.6e-12 at 2^24, -1.9e-12 at 2^29. Effect on
   T4 = eps * sumS2W2 / D: -2.2e-5 (2^16), -4.3e-6 (2^29) in kappa units. TWO_C2 confirmed to 1e-24. Not a bias source.
2. Row normalisation. rowcheck.c computes a row independently as S(h)^2 (4 sum_k prod_p rho_p(2k)(Y-2k) - Y^2) with
   long double factors from THEORY_x5 section 1 and the quad constant prod_{p>=5}(1-4/(p-2)^2) = 0.396880363836864021
   (no C4p, no A/B tables, no divisor expansion). At 2^16 it agrees with hl7 rows to 2.2e-8 * S^2 Y^2, exactly the C4p
   error of item 1.
3. Exact T4 (all rows, hl7 row code) vs the old sampled hl7 files: 2^16 -2.375551e11 (old z = +1.50), 2^17 -1.042632e12
   (+1.04), 2^18 -4.556293e12 (-0.80), 2^19 -1.983277e13 (-0.08).
4. Variance structure (exact populations 2^16..2^19): the GREG residual is dominated by [3|j] and [5|j] times smooth
   functions of Y/x (residual autocorrelation 0.84 at lag 15, 0.89 at lag 105). hl7 fits r/v unweighted, which
   wastes most of the available reduction; fitting in r units (weights v^2) with [3|j],[5|j],[7|j] x Legendre(Y/x)
   interactions cuts the population residual sd 3.8-4.0x.
5. Calibration, 40 independent seeds each, K = 1024 (calib_seedsB.txt; bias and sd in kappa units):
```
  65536 K=1024 n=40 d4_est    bias/D=+0.000362+-0.000852 truesd/D=0.005389 meanse/D=0.005181 ratio=1.040 z_mean=+0.092 z_sd=1.055
  65536 K=1024 n=40 d4w_est   bias/D=+0.000183+-0.000204 truesd/D=0.001288 meanse/D=0.001364 ratio=0.944 z_mean=+0.132 z_sd=0.951
  65536 K=1024 n=40 d4cf_est  bias/D=-0.000035+-0.000213 truesd/D=0.001348 meanse/D=0.001470 ratio=0.917 z_mean=-0.027 z_sd=0.929
 131072 K=1024 n=40 d4_est    bias/D=+0.000991+-0.000812 truesd/D=0.005136 meanse/D=0.005049 ratio=1.017 z_mean=+0.241 z_sd=1.094
 131072 K=1024 n=40 d4w_est   bias/D=+0.000626+-0.000244 truesd/D=0.001541 meanse/D=0.001335 ratio=1.155 z_mean=+0.463 z_sd=1.159
 131072 K=1024 n=40 d4cf_est  bias/D=+0.000340+-0.000239 truesd/D=0.001509 meanse/D=0.001454 ratio=1.037 z_mean=+0.229 z_sd=1.064
 262144 K=1024 n=40 d4_est    bias/D=-0.000470+-0.000694 truesd/D=0.004388 meanse/D=0.004796 ratio=0.915 z_mean=-0.081 z_sd=0.934
 262144 K=1024 n=40 d4w_est   bias/D=+0.000181+-0.000203 truesd/D=0.001286 meanse/D=0.001319 ratio=0.975 z_mean=+0.121 z_sd=0.973
 262144 K=1024 n=40 d4cf_est  bias/D=-0.000039+-0.000201 truesd/D=0.001270 meanse/D=0.001447 ratio=0.878 z_mean=-0.038 z_sd=0.889
 524288 K=1024 n=40 d4_est    bias/D=+0.000663+-0.000780 truesd/D=0.004931 meanse/D=0.004712 ratio=1.047 z_mean=+0.162 z_sd=1.063
 524288 K=1024 n=40 d4w_est   bias/D=+0.000269+-0.000259 truesd/D=0.001640 meanse/D=0.001288 ratio=1.273 z_mean=+0.207 z_sd=1.271
 524288 K=1024 n=40 d4cf_est  bias/D=+0.000032+-0.000271 truesd/D=0.001716 meanse/D=0.001425 ratio=1.205 z_mean=+0.023 z_sd=1.217
```
   The full-sample weighted GREG (d4w) shows the expected O(p/n) small-sample bias (+0.0006 +- 0.00024 at 2^17), the
   8-fold cross-fit (d4cf) is unbiased by construction and in the data; its se is calibrated (true sd / mean se =
   0.92, 1.04, 0.88, 1.21). A first calibration with consecutive seeds (old hl7 seeding seed*2654435761+1, no warm-up)
   gave spuriously significant mean offsets: xorshift streams from nearby seeds are correlated, so hl7 runs with
   nearby seeds are not independent replicas (single runs are unaffected). hl17 seeds via splitmix64 + 64 discards.
6. One validation run at 2^24 (seed 424242, K = 1024): old estimator on the same sample se 1.38e14, d4cf se 4.52e13
   (3.05x); 31 s wall. 2^26 validation and a 2^26 row check are running and will be reported in a later note.

## Frozen method

* hl17.c, sha256 6ca9434e3e27415ad6d5ec671c943eb7a419f5b36deaf65edc70aaa217087b87, compiled with `gcc -O2 -march=native -o hl17 hl17.c -lm`
  (gcc 15.2.0). Row values: hl7's row() unchanged. Sampling: 32 equal strata in j, K/32 draws per stratum with
  replacement, splitmix64 seeding. It also prints hl7's estimator (d4_est, d4_se) on the same sample.
* PRIMARY estimator d4cf_est with d4cf_se: weighted GREG, model r_j ~ v_j g(j).beta, v = S(h)^2 (x-h), 24 features
  g = (log Y, log^2 Y, F, F log Y, P_0..P_4(2Y/x-1), [p|j] P_0..P_4 for p = 3, 5, 7), F = sum_{p|j} p log p/(p-1)^2,
  population totals of v g over all j; beta for the samples of fold f (i mod 8) fitted on the other 7 folds.
  SECONDARY: d4w_est/d4w_se (same model, beta from all samples, se with n/(n-24)).
* T4_new = (d4cf_est + eps (d4cf_est + sumS2W2)) / D, eps = 0.307494878758893164 / C4p_used - 1; D = diag from the
  prime-data e-file of that x.
* Production: prod_queue.sh, sha256 85bb3b110717a0b8bb2eb7631fd98376930189f9ccd24bcdb29f526797bb0445: K = 1024 at every x, seed =
  (x mod 1000003) + 1717, x in descending order 2^29, 4.8e8, 4.3e8, 3.8e8, 3.4e8, 3e8, 2^28, 2.3e8, 2e8, 1.6e8, 2^27,
  1.2e8, 1e8, 2^26, 2^25, 3e7, 2e7, 2^24, 1e7, 2^23 ... 2^16; no new run after 02:22 UTC, a running one is killed then.
* Analysis: ana17.py, sha256 2e3c38dc4e2abb30245ecb373c089237af9dccddb394404445a28f92bfcab0e9 (table, pooled tests). Old T4 = d4_est/D of the
  existing hl file (x5, x14, x15, x16 hl/); none exists at 3.8e8 and 4.8e8, those rows enter only the T4_new table.

## Reporting rules

* R1 (bias of the old T4). d = T4_old - T4_new per x, pooled with weights 1/(se_old^2 + se_new^2) over all completed x
  that have an old value, and separately over x >= 1e8. |z| >= 3: "old T4 biased" (size and sign reported); |z| < 2:
  "no bias detected", with the 95% bound on |d|; otherwise inconclusive. The pooled relative difference d/|T4| is
  reported alongside.
* R2 (X16's hypothesis that a T4 bias explains c_meas < c_th = 3.3125). Needed shift per x = (c_old - 3.3125) W1/D;
  pooled z of (T4_new - T4_old - needed). |z| >= 3: the needed shift is excluded (a T4 bias does not explain the
  shortfall); |z| < 2: consistent; else inconclusive.
* R3 (error target 0.0008). PASS if the median se_new over the completed x >= 3e8 is <= 0.0008. Expected FAIL at
  K = 1024 (projected about 0.0011); reported as measured.
* R4. Every completed x is reported; killed or unstarted x are listed as not done. Any race of c-models using T4_new on
  the known kappa values is post hoc and labelled so.
