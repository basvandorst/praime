# gapH58: the 3-d Haar facet constant J to four digits (loops 502-506)

Model (section 76/82/84): J = int_0^inf mu^(-5/2) P_facet(mu) dmu, P_facet = Haar-average over
unimodular lattices L (measure (3/pi) dx dy/y^2 on the fundamental domain), uniform translation,
uniform glue, uniform depth phase, of "first non-empty disc (area 2 pi (j+phi) mu) holds >= 3
non-collinear coset points".  C_3 = J/(2 zeta(3)).

## Method
`qmc.py`: randomised (scrambled Sobol, 7 dimensions) quasi-Monte Carlo, vectorised in numpy,
banded in y (six dyadic bands up to y = 64, 1.5 % of samples with y >= 64 by a per-sample loop),
collinearity exact in integer lattice coordinates.  Grid: ln mu step 0.1 on [0.02, 30] (74 nodes,
2^19 samples per node per scramble) plus mu = 50, 100, 200, 400 (2^17).  `integrate.py`: Simpson
in ln mu, head [0, 0.02] from a fitted law, tail beyond 400 analytic.

Validation: fast path == per-sample slow path on 3 x 4096 samples (0 mismatches in facet flag,
count, plane index); per-sample agreement with h44's `mc.py` on 20000 identical samples (0
mismatches); Sobol vs plain Monte Carlo at mu = 1 (8 x 2^15 each): 0.42775 +- 0.0003 vs
0.42768 +- 0.0011.

## Result (two scrambles complete, seeds 1 and 2; seeds 3-4 stopped for the time budget)
- grid J (Simpson) 1.17770, trapezoid 1.17758; per seed 1.17707, 1.17834
- head [0, 0.02]: 0.00012 (exp law) to 0.00022 (power law); tail beyond 400: 0.00008
- **J = 1.1779 +- 0.0010** (quoted error: the two-scramble scatter 0.0006 widened for only two replicas, plus head/tail/discretisation 0.0001)
- **C_3 = J/(2 zeta(3)) = 0.4900 +- 0.0004**, 4 pi C_3 = 6.157 +- 0.005

Mass of the integrand: 1 % below mu = 0.083, 50 % below 0.675, 90 % below 2.75, 99 % below 14.4.

## Laws at the ends
- small mu: P falls faster than any fixed power: local exponent 3.2 on [0.02, 0.04] rising to 4.5
  with a second scramble; the fit ln P = a - b/mu gives b = 0.08-0.11 (an upper bound
  exp(-1.21^2/(4 pi mu)) = exp(-0.117/mu) follows from "three non-collinear points of a unimodular
  lattice span area >= 1/2, so their circumdisc has area >= 1.21"); the head below 0.02 is
  < 3e-4 either way.  P(0.02) = 2e-6, P(0.03) = 1.3e-5, P(0.04) = 5e-5, P(0.1) = 0.0018.
- large mu: 1 - P ~ mu^(-0.83) on [5, 400]; 1 - P(400) = 0.0050; the tail correction is < 1e-6.

## Checks against earlier values
- P(0.2154): 0.0211 (interpolated) vs h44 MC 0.0221 +- 0.0007 (1.4 sigma).
- P(1.0): 0.4282 (interpolated; direct 0.42775 +- 0.0003) vs h44 MC 0.4325 +- 0.0025 (1.7-2 sigma high) and h50 Haar reference 0.4273 +- 0.0025 (agrees).
- P(10): 0.8878 vs h44 0.8906 +- 0.002.
- vertices per facet (h44 sampler, 3000 samples each): 3.17 (mu 0.3), 3.91 (1), 5.13 (3), 7.29 (10), 10.3 (30); section 76's 3.90 at mu = 1 reproduced.
- h44's J = 1.1880 +- 0.0062 was 1.6 sigma high: its P values at mu = 1-10 were high by 1-2 sigma each.

## Comparison with the finite-r values (section 82)
exact-direction model: 0.4891 (r = 1000), 0.4901 (3000); fit a = 0.4911 +- 0.0014 (free rate),
0.4920 +- 0.0006 (rate 1/2 fixed); registered hulls 0.4894 +- 0.0008 at r in [1000, 1200].
Against C_3 = 0.4900 +- 0.0004: the r = 1000 model is 0.0009 below (2 sigma), r = 3000 is at the
limit, the registered hull mean is 0.7 sigma below, and the fitted asymptotes are 0.8 and 2.8
sigma above.  Verdict: the finite-r data are consistent with convergence to the Haar constant;
the remaining finite-size deficit at r = 1000 is 0.2 %, not 1 %, and the "0.494" of sections 76
and 82 was Monte Carlo noise, not a limit the data fall short of.  The old statement "real 0.484
is 2 % below Haar" at r = 60-120 stands (finite-size effect from normals |v| < 30), but the limit
is 0.4900.

Files: qmc.py, integrate.py, xcheck.py, cmp44.py, sobtest.py, seedtest.py, ek.py (+ek.json),
res{A,B,C}_{1,2}.json (+ partial resA_3), J_result_s12.json, s12/J_result.json, logs.
