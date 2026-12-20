## Cycle 2: half-pinned hybrids (registered 17:14:59)
Two exact remarks fix what a hybrid can show.
* Translation. By the Chinese remainder theorem a random sieve by the primes l <= z0 is the pinned sieve
  (a_l = 0) shifted by a uniform k0 mod P(z0). When P(z0) << x the window holds many periods, so pinned and random
  agree up to boundary terms: the null control already contains the deterministic small-prime structure for every
  modulus W << x. Pinning can only matter for P(z0) >> x, as "the window at the origin against a typical window".
* Hybrid A (the one asked for: true sieve up to z0, independent thinning with q = w0/ln x in place of the large
  primes). Its expectation is closed, E[sum_h E^2] = (1/q^2 - 1) D# + (1/q - 1) T3# + sum_h (M - S_z0 (x-h))^2
  (checked by simulation at x = 1024: 3.30996e7 +- 3.7e4 against 3.31149e7), and the pipeline value is the same
  expression averaged over translates. Hence the hybrid's residual is a deterministic number,
  eps_hyb = -100 q^2 [G_pinned - mean over translates of G]/D, G = sum E^2 - sum L_2^2 of the unthinned sieve:
  the thinning contributes exactly nothing, and what is left of the small primes is diluted by q^2 = 0.1 .. 0.3.
