# PRED_x36_3 (agent X36). The coin at scale sqrt x, model-free. Written before any number at x = 2^20 or 2^22 exists.

## Object and statistic (coin36.c)
Odd n <= x that are z-rough (no prime factor <= z; primes <= z excluded), z = x^c, c in {0.34, 0.37, 0.40, 0.45, 0.48}:
primes and products of two primes only. Label 1[n prime] (Liouville's lambda up to sign and shift).
rho: the share of primes among the rough numbers in a cell, cell = (geometric block of n: floor(4 log2(x/n)), i.e.
four blocks per octave) x (residue class of n mod 30). I use the local average, not Buchstab; geometric blocks because
rho falls quickly just above z^2. g(n) = 1[n prime] - rho(cell) on rough n, 0 elsewhere.
kappa_g = sum over even h < x of (sum_n g(n) g(n+h))^2 / sum_h sum_n g(n)^2 g(n+h)^2 (one packed FFT, exact).
Null: 200 permutations of the labels inside each cell (same rho per cell, same support): kappa_g of "a coin with this
mean". z = (true - null mean)/null sd. Bands of theta = h/x: B1 < 1/8, B2 < 9/32, B3 < 1/2, B4 the rest.
Secondary, my addition: the same on the "clean" lags only, those h with no prime factor in (z, x/z]. On the other
lags two products of two primes can share a prime factor (n = p q, n + h = p q'), which is arithmetic of the sieve by
the primes above z, not placement of the coin.

## Gates passed
* Liouville on all n <= 2^20 through the same energy routine: T = 5.476372e11, kappa = 0.9961472042; x19's fftmu:
  T_lam = 547637194712, kappa_lam = 0.996147204. (2^21: 0.9966840.)
* Null at x = 16384, c = 0.40 (300 permutations): 1.0213 +- 0.0336 (se 0.0019); clean lags 1.0264 +- 0.0387. So the
  null is 1 within its own scatter but NOT within its standard error at tiny x: with cells of about ten members the
  hypergeometric dependence inside a cell adds about 1/m. All comparisons are against the null mean, not against 1.
Seen before this registration (dry runs at tiny x, not in the data plan): x = 65536, c = 0.40, 20 permutations:
kappa_g = 1.423, null 1.00 +- 0.013, bands 1.50, 1.51, 1.35, 1.24. An EXCESS. I have not looked at x = 16384's true value.

## Data (q3.sh; no reruns): x = 2^20 and 2^22, the five c, 200 permutations each, seeds 3601 .. 3610.

## Hypothesis under test (the one I was asked to register): kappa_g = 1 at c = 0.34 and falling towards c = 0.48,
with a profile close to 1 - theta.
Rule (verdict3.py, frozen), per x, on all even lags (PRIMARY) and on the clean lags (SECONDARY):
* COIN (hypothesis holds): |z(0.34)| <= 2.58, z(0.48) <= -2.58, d(0.48) <= d(0.40) and d(0.45) <= d(0.37)
  (d = true - null mean).
* FAIR EVERYWHERE: |z| <= 2.58 at all five c ("the deficit is not in the placement of the coin but in the sieve").
* OTHER: anything else, printed with excess/deficit/fair per c.
The verdict needs the same outcome at both x; otherwise MIXED.
Profile: at the c with the largest |z|, d by band relative to B1 against (1, 0.85, 0.66, 0.36) +- 0.25 with d < 0.

## My own expectation (informed by the dry run above, which I disclose): the hypothesis FAILS on all lags, with an
excess (kappa_g > 1) that is largest at small c, because pairs of products sharing a prime factor sit on the lags
divisible by that prime. On the clean lags I have no derivation; my guess is |kappa - null| <= 0.03 at every c, i.e.
FAIR EVERYWHERE or a small deficit at c <= 0.40. No number registered for the clean lags beyond that guess.
