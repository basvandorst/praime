# PRED_x35_1 (agent X35, null control of the sum_h E^2 pipeline). Written before any non-gate control number exists.

## Control
Random sieve: for every odd prime l <= z one uniform residue is removed (in k = (n-1)/2, equivalent to a uniform
a_l for n); odd n <= x; survivors carry the constant weight w = 2 prod_{3<=l<=z} l/(l-1) (mean 2 on odd n, as f).
z = z_main(x) = the z whose w is closest to ln x: 719, 1061, 1579, 2351, 5153 (7621) for x = 2^17, 2^18, 2^19,
2^20, 2^22 (2^23). Every k-point expectation is then exactly the z-truncated singular series, so the ensemble mean of
sum_h E^2 (E = R - S_z(h)(x-h)) is exactly D_z + T3_z + T4_z with D_z = w^2 sum_h S_z(h)(x-h).

## Pipeline under test (same code path as X29/X34)
* null35.c = energy5.c with the prime sieve replaced by the random sieve and S by S_z (FFT, bins, band split unchanged).
* hl29z.c = hl29.c with every product over primes cut at z (env ZT), T3 with the constant weight; exact mode (K = 0)
  for x <= 2^19, Monte Carlo/GREG mode (K = 2048, crossfit band estimates, as X29/X34 used) for x >= 2^20.
  With ZT unset it is byte-identical in output to X34's hl29 (gate).
* Estimator (X34's r and eps, absolute units): per band and in total
    c_null = (sum E^2 - D_z - T3_z - T4_z)/W1,  W1 = 2 sum S_z^2 (x-h),
    K_first_null = (sum L_2^2 - HL[sum L_2^2])/W1,  L_2(h) = 2[P(x-h) + P(x) - P(h)] (the W = 2 linear part),
    r_null = c_null - K_first_null,  eps_null = -100 r_null W1/D_z (percent of D; positive = energy deficit, the
    sign of the primes' 1.4 percent).
  HL[sum L_2^2] is exact for the control (two-point sums with S_z, prefix sums; gated by full enumeration).
  Deviation from X34, stated in advance: X34 subtracts the linear part at W = 2310 with a closed form that is specific
  to Lambda (log weights, constants gamma, log 2 pi). For a constant-weight random sieve only W = 2 has a deterministic
  f#, so the linear subtraction is done at W = 2 with its exact control value. In the control K_first_null and the
  cross term have ensemble mean zero for every W, so E[r_null] = E[c_null] = 0 exactly if the pipeline is unbiased.
  The Lambda-specific closed form of HL[sum L_W^2] is therefore NOT tested by this control.

## Data (fixed in advance; q1.sh, seeds 1..n; no reruns, no selection)
* EXACT regime: x = 2^17, 2^18, 2^19 with z_main, 1000 realisations each, exact T4.
* MC regime: x = 2^20 (1000 realisations), 2^22 (600 realisations) with z_main; T4 = mean of 8 engine runs
  (K = 2048, seeds x % 1000003 + 3500 + 7919 s, s = 1..8).
* Noise: for each x, se_x = realisation-to-realisation scatter/sqrt(n); in the MC regime the standard error of the
  mean of the 8 engine runs (seed scatter) is added in quadrature (common to all realisations of that x).
  Pooled value per regime = unweighted mean of the per-x means; sd = sqrt(sum of per-x variances)/number of x.

## Decision rule (per regime, on the pooled total eps_null and c_null; verdict1.py, frozen with this file)
* BIASED if |eps_null| > 2.58 sd and |eps_null| > 0.5 percent.
* UNBIASED if |eps_null| <= 0.35 percent and |eps_null| <= 2.58 sd and |c_null| < 0.2, and (my tightening, so that an
  underpowered run cannot pass) sd <= 0.25 percent.
* otherwise UNDECIDED.
My expectation: UNBIASED in both regimes (the gates leave little room: exact enumeration agrees to 1e-12).

## Registered secondary checks (reported, not part of the verdict)
* P2 (engine only, noise free on one side): T4 from the MC mode (8 runs, K = 2048) against T4 from the exact mode at
  x = 2^18, z = 1061. PASS if the difference is within 2.58 se and within 0.2 percent of D.
* Band profile of eps_null (B1..B4 = theta bins 0-4, 4-9, 9-16, 16-32), eps without the linear subtraction, eps in
  X29's ratio convention (data rescaled by D_z/D_realised), mean of the true cross term 2 sum L_2 Q_2/W1 (its control
  value is not zero at tiny x: -1.3 percent of sum E^2 at x = 1024, z = 7; I have no closed form for it).
* Optional extensions if time allows, same analysis: small z = 31 at x = 2^18 (exact) and 2^22 (MC), 300 realisations
  each; x = 2^23, z = 7621, 300 realisations, 8 engine runs. They do not enter the verdict of this cycle.

## Gates already passed (tiny x, small z; before this file)
* Full enumeration of all residue choices: x = 1024, z = 7 (105) and z = 11 (1155); x = 2048, z = 13 (15015):
  brute-force ensemble mean of sum_h E^2 = D_z + T3_z + T4_z from hl29z to 1e-11 relative, also per band; ensemble
  mean of sum L_2^2 = my HL[sum L_2^2] to 1e-11, per band.
* Random residues, direct sums: x = 4096, z = 31 (4000): difference +0.029 +- 0.041 percent of D.
  x = 4096, z = 101 (3000 direct, 2000 through null35 + verdict1.py): eps_null = +0.077 +- 0.062 percent.
* FFT path against direct sums for single residue choices: identical to 12 digits.
* Full product: hl29z (ZT unset) reproduces X34's c2/hl32768.txt byte for byte (exact mode) and X29's
  cal/hl1048576.txt (MC mode, seed 51502) to 1e-12 relative (last-digit differences from compiler flags; X34's own
  binary gives output identical to mine).
