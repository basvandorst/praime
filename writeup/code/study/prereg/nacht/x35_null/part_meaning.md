## What this means for the 1.4 percent residual of the primes
1. It is not the pipeline. On objects for which truncated HL is exact, the same engines, normalisations, band split
   and estimator return eps = 0 to +-0.04 percent in the exact regime and +-0.05 in the MC/GREG regime, and with
   logarithmic weights 0.13 +- 0.17. X34's -eps D stands as a property of the primes (or of the two Lambda-specific
   pieces no random control reaches: the closed form of HL[sum L_W^2] at W = 2310 beyond x = 8192, and the prime
   powers).
2. It is not a fluctuation. One random-sieve realisation scatters by 1.6 to 2 percent of D, but loses its value
   within two octaves; the primes hold theirs over fourteen.
3. It is not made by the small primes in the fundamental-lemma range in the sense of the hybrid that was asked for:
   with thinning in place of the large primes, the pinned sieve up to x^(1/4) holds less than 0.1 percent of D of
   bilinear energy in total (cycle 2), and pinning the primes up to 31 inside the control changes nothing (0.06 +- 0.08).
4. Candidate mechanism, found here (cycles 5, 5b; limits in 7, 7b): HL is an average over residues, that is over
   translates of the sieve. The primes are the window at the ORIGIN of a sieve that is symmetric under n -> -n.
   For every pinned sieve with z0 <= x^0.37 the origin window has 13 to 14 percent less bilinear energy
   sum (E - L_W)^2 (W = 210, 2310) than the average translate, and less than every single translate (14 cases,
   60 to 200 translates each). In percent of D the deficit grows as z0 approaches sqrt x: 0.03, 0.10, 0.36, 0.62,
   0.90 at 2^18 (u = 4.2 .. 2.7), 0.6 to 0.8, 1.10 and 0.73 at 2^20 (u = 3.0, 2.76, 2.59). It has the sign of eps, sits where
   X34's r sits
   (in the bilinear part from W = 210 on; at W = 2 it is hidden under the linear modes, as r(W = 2) = +0.06 against
   r(W >= 210) = -0.60 for the primes), and has reached 0.7 to 1.1 percent of D at u = 2.6 .. 2.8; the primes, u = 2,
   have 1.4.
   For the primes the HL bilinear energy is D(1+T3+T4) + 2.845 W1 = 0.21 D at 2^18 and 0.24 D at 2^20 (X34's and X29's
   numbers, not recomputed; my random sieve at u = 2 has 0.213 D and 0.235 D), so eps is 6 to 7 percent of it: the
   fraction would have to fall from 13.5 percent at u = 2.7 to half of that at u = 2.
   No derivation. A heuristic for sign and size: a pair pattern {n, n+h} reflected at the origin is again a pair
   pattern with the same h, so the boundary error at the left end of [1, x] in the count of a pattern class mod
   d1 d2 nearly cancels between (d1, d2) and (d2, d1) as long as h << d1 d2 <~ x, while at a random translate the two
   ends are independent. Moduli d1 d2 >> x have no boundary to cancel, and they carry most of the bilinear energy
   near u = 2, which would make the fraction fall there. The linear analogue is exact and visible in the data: the
   linear energy of the pinned sieve is one half of a translate's (rounding instead of flooring). The heuristic
   predicts a deficit strongest at small h, and that is what cycle 8 finds (registered test, passed): by band the
   sieve deficit is 1.33, 1.14, 0.90, 0.50 percent of the band's D, the primes' eps 2.00, 1.79, 1.22, 0.60: the same
   profile at two thirds of the size, from sieves that stop at z0 = x^0.37.
   Against it (registered test, failed): the class weight. The sieve deficit is nearly the same fraction of D for
   3 | h and 3 not| h (ratio 0.82); the primes' residual is 1.6 times larger for 3 not| h (my conversion of X34's
   class values r = -0.557, -0.431, -0.171, -0.139 to units of the class D). So either the origin effect is only part
   of eps, or its class weight changes between u = 2.7 and u = 2; I cannot tell which.
5. What is NOT shown: that the primes' eps IS this effect. Between u = 2.7 and u = 2 my constant-weight sieves fail
   as a probe (cycles 7, 7b: both registered predictions failed there): the density of z0-rough numbers is no
   longer flat across the window, and what that leaves in Q_W is an excess several times larger than the deficit.
   The primes with Lambda weights do not have that problem, but for them "the average translate" is only available
   as HL.
6. The reference itself is soft at the scale of eps (cycle 3): the formal HL value of the bilinear part is not the
   mean of any ensemble (its linear companion is negative), and it differs from a real sieve cut at x^0.56 by 4.5
   percent of D at W = 2 and by 0.4 to 0.6 percent at W = 210, 2310 (x = 8192 only). That shift has the wrong sign to
   explain eps, but it means "true minus HL" at the 1 percent level is a statement about a formal reference.
