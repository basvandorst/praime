# Factoring off the beaten track (Dutch: Factoriseren buiten de paden)

Page of 14 December 2026. Kind: technical results page with tables and scaling charts. Factoring content: it is listed here, not developed as a recipe. Six factoring routes that are not the standard ones (rho, ECM, the number field sieve, Coppersmith, Shor) are each run on small inputs only, to see where and why each one meets a wall.

## What it shows

- Six routes, each implemented and run until it breaks on small numbers: simulated annealing (factoring as a spin-glass energy), Schnorr's 2021 lattice idea, the ROCA structural weakness (a published CVE in one vendor's key generator), a "localisation" view that turns out to be Pollard rho, continued fractions, and an approximate-common-divisor lattice for low-entropy keys.
- Each route gets a measured table on small factors and a verdict ("wall" or "broken").

## Claims and conclusions

- The structure-free routes all bottom out at the same scale: both rho and continued fractions land on $N^{1/4}$ through completely different mathematics, and annealing is outright exponential. The page reads this as: $N^{1/4}$ is universal for any method with no structural handle.
- The only genuine breaks exploit a weak key generator, not a smarter algorithm: the ROCA structure and a hidden near-common-divisor both fall in milliseconds, but only for keys from a broken generator, and both are detectable from the public modulus.
- A correctly generated key has none of this structure, so the wall stands.

## Insights stated

- "Thinking differently" produced no shortcut; it produced a sharp, measured picture of why the wall is a wall.
- The lesson is defensive: the same checks that break weak keys (close primes, shared factors, low entropy, leaked bits) are what a key should be tested against.

## Relation to the repo

Companion of the RSA-1024 page of 13 December; related study material is under `../../study/semiprime/`.
