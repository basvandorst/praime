* The same holds with logarithmic weights and a 1/log n density (cycle 6, registered 17:48:56, verdict 18:00:32):
  eps_null,log = +0.13 +- 0.17 percent of D at x = 2^18, and the engine's lgamma three-point term agrees with the
  exact one of the control to 1e-6 of D. UNBIASED.
* What no random control reaches: the closed form of HL[sum L_W^2] at W = 2310 beyond X34's brute-force range
  (x <= 8192), and the prime powers.
* Half-pinned hybrid (true sieve a_l = 0 up to z0, thinning in place of the large primes), registered 17:14:59:
  NOT FROM SMALL PRIMES. |eps_hyb| <= 0.007 percent of D in all seven cases with z0 <= x^(1/4) (x = 2^18 .. 2^22), and
  the control with its primes up to 31 pinned differs from unpinned by +0.06 +- 0.08 percent (NO-EFFECT).
* Unplanned finding, the one thing here that points at a mechanism: the WINDOW AT THE ORIGIN of a pinned sieve has
  less bilinear energy than a typical window. For the unthinned sieve with a_l = 0, sum_h (E - L_W)^2 at W = 210 and
  2310 is 0.81 to 0.88 of the average over random translates and below every single translate, in twelve cases out
  of twelve (z0 = 19 .. 101, x = 2^18 .. 2^22, z = -2.5 to -11.5). I had registered the opposite (cycle 5: my prediction
  failed); the follow-up prediction on four unseen cases passed. HL is the average over translates; the primes are
  the origin. The deficit has the sign of eps and the W-dependence of X34's r (hidden at W = 2, constant from
  W = 210); it grows towards the primes (0.03 percent of D at z0 = x^0.24, 0.8 to 1.1 percent at z0 = x^0.37; the primes,
  z0 = x^0.5, have 1.4); and it has the primes' profile in theta (registered test, cycle 8, passed): 1.33, 1.14, 0.90,
  0.50 percent of the band's D against the primes' 2.00, 1.79, 1.22, 0.60. It does NOT have the primes' class weight
  (registered test, failed): 3 not| h to 3 | h is 0.82 in the sieves and 1.6 for the primes.
* Not shown: that the primes' eps is this effect (the class weight speaks against a complete identification).
  Beyond z0 = x^0.4 the constant-weight sieve is no longer a clean probe (two registered predictions failed there,
  cycles 7 and 7b), and I have no derivation. Decisive test for the primes themselves: X34's measurement in a
  window [y, y + x] with y >> x, where neither end is at the origin.
* The HL reference is soft at this scale (cycle 3, deterministic): cutting every product at z = x^0.56 instead of
  using the full product moves the bilinear reference by +4.5 percent of D at W = 2 (2^17, 2^18; my registered window
  1 to 3 percent failed) and by +0.4 to +0.6 percent at W = 210, 2310 (x = 8192 only; registered bound 0.35 failed).
