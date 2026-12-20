## The control, and what it does and does not test
Random sieve: for every odd prime l <= z one uniformly random residue class is removed from the odd n <= x; the
survivors carry the constant weight w = 2 prod_{3<=l<=z} l/(l-1) (mean 2 on odd n, like f = Lambda). For independent
uniform residues every k-point expectation is exactly the z-truncated singular series, for every x and z, so
  E[sum_h E^2] = D_z + T3_z + T4_z,  E = R - S_z(h)(x-h),  D_z = w^2 sum_h S_z(h)(x-h),
with no zeros and no pinning. z = z_main(x): the z whose w is nearest to ln x (z = x^0.56: 719, 1061, 1579, 2351,
5153, 7621 for 2^17 .. 2^23), so the set has the density and the weight of the primes at that x.
Same code path as X29/X34:
* null35.c = X34's energy5.c with only the input changed (random sieve instead of primes, S_z instead of S): FFT
  autocorrelation, E(h), the 32 theta bins and the band split B1..B4 are untouched.
* hl29z.c = X34's hl29.c with every product over primes cut at z (one macro; with z unset it is the original code
  path): the exact mode (x <= 2^19) and the Monte Carlo/GREG mode with K = 2048 and the crossfit band estimates
  (x >= 2^20), exactly the two modes behind X34's numbers. T3 with the constant weight.
* Estimator: X34's c, K_first, r and eps in absolute units (and X29's ratio convention as a cross-check):
  c_null = (sum E^2 - D - T3 - T4)/W1, K_first_null = (sum L_2^2 - HL[sum L_2^2])/W1, r_null = c_null - K_first_null,
  eps_null = -r_null W1/D in percent.
Tested by the control: the energy FFT, the three- and four-point engines in both modes (including the GREG
regression and the stratification), the D and W1 normalisations, the band split, the arithmetic of the estimator.
NOT tested by this control, because they are specific to Lambda:
* the logarithmic weights (three-point term with log n on the doubled point, diagonal with log^2 weights, density
  1/log n): these got their own control in cycle 6, see below;
* the closed form of HL[sum L_W^2] at W = 2310 (constants gamma, log 2 pi; X34 checked it by brute force up to
  x = 8192 only). In the control the linear part is subtracted at W = 2 with its own exact value (two-point sums with
  S_z; gated by full enumeration). The ensemble mean of (true - HL)[sum L_W^2] is zero for every W by construction,
  so nothing is lost for the null question;
* the prime powers in Lambda, the C4p tail correction (2e-7 relative) and lin29.c/tr.c (the measured linear part at
  W = 2310 for the primes; my null35c.c does the same job for the sieves and is gated against direct sums).
