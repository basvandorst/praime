# X5 theory log (2026-12-17, started 09:18 UTC)

## 1. Exact local structure of the four-point series (derived, checked numerically)

For even h and even d (d != 0, +-h), S4(h,d) = S({0,h,d,d+h}) factors as

    S4(h,d) = S(h)^2 * 2 * prod_{p odd} rho_p(d mod p)

* p not dividing h: nu = 2 if p | d, nu = 3 if d = +-h mod p, nu = 4 otherwise;
  rho_p = (1 - nu/p)/(1 - 2/p)^2, i.e. p/(p-2), p(p-3)/(p-2)^2, p(p-4)/(p-2)^2.
* p dividing h: rho_p = p/(p-1) if p | d, p(p-2)/(p-1)^2 otherwise.
* the 2-adic factor is 2 on even d (and d runs over even numbers only).

The mean of rho_p over d mod p is exactly 1 for every odd p (both cases), so the d-average of S4 is S(h)^2: the
four-point sum cancels sum S^2 (x-h)^2 at leading order, and T4 is a pure lower-order quantity (a Ramanujan/Fourier
expansion of prod rho_p gives mean-zero periodic pieces G_q, whose tent-weighted sums are Fejer kernels
sin^2(pi Y a/q)/sin^2(2 pi a/q): this is where the -Y log Y (Montgomery-Soundararajan) deficit that cancels the
diagonal comes from). No closed form for T4 was completed in the time box; T4 stays a numerical HL quantity.

## 2. Where a per-tuple constant can enter (expectation identity)

Suppose the true correlations are R(h) ~ S(h)(x-h) + b2 S(h) and four-point sums ~ S4 (x-h-|d|) + c4 S4 (constant
lower-order terms per pair / per tuple), with otherwise independent fluctuations. Then

    E[sum E^2] = D + 2N3 + Q4_HL - sum S^2 w^2 + c4 W1 - 2 b2 sum S^2 w = (Z model) + (c4 - b2) W1

since W1 = 2 sum S^2 w. So c_eff measures c4 - b2: a constant per four-point tuple that is NOT present per pair.

* Boundary at n = 1 (Lambda(1) = 0) and the constant -log(2 pi) in psi(t) - t: each removes the same amount per pair
  and per tuple (only the lowest element of a tuple is small), so it cancels in c4 - b2. Not the source.
* Top boundary: x is large, generic; the parity count is exact (x even, h, d even: exactly (x-h-|d|)/2 odd positions,
  no rounding), so no volume offset either.
* Cross term: tXres1 (S-weighted sum rule after removing the linear psi part) is -0.05 D at every x from 2^10 to 3e7,
  i.e. diagonal-like (constant in units of D), not proportional to W1/D (which falls from 0.13 to 0.017). The excess is
  therefore not carried by the S-weighted cross term X in any simple way.
* Prime powers: their effect on T3 is b/sqrt(x) (measured in X1); too fast to produce a 1/log^2 x excess.

Conclusion: no first-principles derivation of "3 per tuple" over Z was found. Over F_2[t] the 3/N is exact because
the group is finite and every tuple has the same N positions; over Z the only per-tuple constants available
(boundaries) cancel between c4 and b2. A per-tuple excess that is a lower-order term of RELATIVE size 1/log x in the
four-point density (as secondary terms of Lambda-correlations typically are) would give c = B/log x. Both readings are
open; the race decides.

## 3. Engine finding that changes the training values (theory side, no prime data)

* hl4.c (X1) had two defects: (a) the three-point series S3 was evaluated on j = h/2 without removing factors of 2,
  so for j = 2^a 3^b (smooth) the leftover m = 2^a gave a bogus factor (m-1)/(m-3) (= -1 for m = 2); T3_HL was low by
  0.0032 at 2^16, 0.0003 at 2^25 (checked against direct Python at x = 16384: 1.567295824495e9, hl4 gave 1.512e9).
  (b) The four-point tables were float: the float-vs-double difference measured on identical samples is
  +5.6e-4 in T4 at 2^22 and grows like x / log^2 x. (c) C4' tail truncation error 5e-10 relative (small).
* hl6.c: double tables compressed to integers coprime to 6 (hl7.c: coprime to 30, for 2^28), the gcd factor replaced
  by an exact divisor expansion over the primes >= 5 of h, the 3-adic factor by residue passes, and a regression
  (GREG) estimator on features (1, log Y, log^2 Y, Y/x, sum_{p|h} p log p/(p-1)^2, [3|h]) with population totals over
  all h; unbiased by design, its standard error from the residuals. Same samples: hl6 = hl5 with double tables to all
  digits; exact mode at x = 16384 equals the direct sum.
