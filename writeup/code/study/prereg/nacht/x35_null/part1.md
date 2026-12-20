# RESULTS_x35: null control of the sum_h E^2 pipeline (agent X35, 2026-12-18)

## Answer in short
* The pipeline is UNBIASED in both regimes (registered rule, PRED_x35_1, 17:07:01 UTC; verdict 17:29:35 UTC).
  On a random sieve for which truncated Hardy-Littlewood holds exactly, the same code path as X29/X34 gives
      exact mode (x = 2^17, 2^18, 2^19; 3000 realisations):  eps_null = -0.008 +- 0.035 percent of D, c_null = -0.04 +- 0.04,
      MC/GREG mode (x = 2^20, 2^22; 1600 realisations):      eps_null = +0.041 +- 0.047 percent of D, c_null = -0.08 +- 0.07
  (with the covariance of shared seeds: +- 0.041 and +- 0.048). The primes' residual, 1.3 to 1.5 percent of D, is 30
  standard deviations away from what the measuring pipeline can produce. It is not an artefact of the energy FFT, of
  the three- and four-point engines (exact or Monte Carlo/GREG), of the D or W1 normalisation, of the band split or
  of the estimator. Band by band the control is also flat (table below); the primes have 2.0, 1.8, 1.2, 0.6.
