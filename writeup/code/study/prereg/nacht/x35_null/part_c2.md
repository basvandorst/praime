### Cycle 2, hybrid A (registered 17:14:59, verdict 17:40:41): NOT FROM SMALL PRIMES
Rule: SMALL-PRIME ORIGIN if some case with u = ln x/ln z0 >= 4 has eps_hyb >= +0.5 percent with the pinned sieve
2.58 translate-sd below its translates; NOT FROM SMALL PRIMES if |eps_hyb| <= 0.35 percent in all seven cases with
u >= 4. Result: the seven values are +0.0007, +0.0073 (2^18: z0 = 13, 19), -0.0001, +0.0007, +0.0064 (2^20: 13, 19,
31), +0.0001, +0.0036 (2^22: 13, 31) percent of D: at most 0.007 percent, 200 times below the primes' residual.
The true sieve up to z0 with thinning in place of the large primes shows no eps as long as z0 stays in the
fundamental-lemma range.
The verdict is weaker than it sounds, and I did not see that when I registered the rule: in those seven cases the
WHOLE bilinear energy of the small-prime sieve is only 0.0003 to 0.11 percent of the hybrid's D (translate mean,
after dilution), so no pinning effect could have reached 0.35 percent. What the verdict establishes is a bound: the
primes up to x^(1/4) cannot make 1.4 percent of D whatever they do. The bilinear energy of the sieve reaches the
percent level only for z0 = 61 .. 101 (0.8 to 4 percent of D), and there the W = 2 statistic is no longer clean.
Below u = 4 (reported as registered, not in the verdict) the hybrid acquires a NEGATIVE eps, an energy excess that
grows quickly with z0: -0.5, -1.3, -1.4 percent at 2^18 (z0 = 47, 61, 101), -0.7, -8.7 at 2^20 (61, 101), -0.04, -4.8
at 2^22 (47, 101). It comes with a linear energy sum L_2^2 that is 50 to 700 times that of a translate: the pinned
sieve stops counting like a random one (density mismatch 2e-4 to 5e-3), and what the W = 2 subtraction leaves of
that first-order term is the excess. At z0 = 101 it has the size of the primes' whole excess c W1 (8 percent of D
at 2^20). This is K_first physics, with the sign of K_first, not of eps.

x     z0   u     q^2    eps_hyb (pct of D)   translate sd   sum (E-L_2)^2 pinned/mean, z, rank     sum L_2^2 pinned/mean
2^18  13   4.86  0.175   +0.0007 *            0.0012         0.887   -0.59    53 of 200             0.56
2^18  19   4.24  0.220   +0.0073 *            0.0054         0.871   -1.40     9 of 200             0.93
2^18  31   3.63  0.275   +0.0555              0.0176         0.833   -3.13     0 of 200             3.2
2^18  47   3.24  0.334   -0.5195              0.0577         1.490   +8.85   200 of 200             65
2^18  61   3.04  0.371   -1.2643              0.0933         1.692  +13.00   200 of 200             81
2^18  101  2.70  0.453   -1.4361              0.2156         1.409   +7.58   200 of 200             50
2^20  13   5.40  0.141   -0.0001 *            0.0003         1.096   +0.47   140 of 200             0.51
2^20  19   4.71  0.178   +0.0007 *            0.0014         0.944   -0.54    61 of 200             0.56
2^20  31   4.04  0.223   +0.0064 *            0.0045         0.941   -1.44     9 of 200             12
2^20  47   3.60  0.270   +0.0428              0.0166         0.900   -2.57     0 of 200             8.9
2^20  61   3.37  0.301   -0.7066              0.0276         1.905  +25.35   200 of 200             123
2^20  101  3.00  0.367   -8.7098              0.0763         5.173  +109.7   200 of 200             426
2^22  13   5.95  0.117   +0.0001 *            0.0000         0.766   -1.26     4 of 120             0.49
2^22  31   4.44  0.184   +0.0036 *            0.0014         0.892   -2.66     0 of 120             0.95
2^22  47   3.96  0.224   -0.0446              0.0051         1.269   +8.78   120 of 120             62
2^22  101  3.30  0.303   -4.8280              0.0295         5.784  +161.0   120 of 120             696
(* = in the registered verdict. eps_hyb with the registered G = sum E^2 - sum L_2^2; the three right-hand blocks are
post hoc: position of the pinned sieve among its translates.)

Two things in this table were not predicted and are post hoc:
* Where the density mismatch is negligible, the LINEAR energy of the pinned sieve is half that of a translate
  (0.49 to 0.56). That has a one-line reason: in k = (n-1)/2 the class removed by a_l = 0 is centred, so the count
  of a divisor class in a window that starts at the origin is a rounding (error variance 1/12), for a random
  residue a flooring (1/6).
* The BILINEAR energy at W = 2 of the pinned sieve is 6 to 23 percent below the translate mean in eight of the
  nine cases in which the linear energy is not blown up (the ninth, 2^20/13, is 10 percent above), and it is the
  lowest of all translates in three of them. Same sign as the primes' eps. Cycles 4 and 5 are about this.
