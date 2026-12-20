# PRED_x31_5 (angle A, odd q): exact pair superposition (Kirkwood) and its failure mode at q = 3

New statistic (fqk.c): with eps(d) = E(d)/(base S(d)) the relative pair excess at shift d,
  c_K = N [ sum over (g,g2) of HL4(g,g2) (2 eps(g) + 2 eps(g2) + eps(g+g2) + eps(g-g2)) ] / HL4
      = 2 lam_tw_ex + lam_diag     (exact weights H4(g) = sum_g2 HL4 and K(d) = sum_{g+g2=d} HL4),
  r_K = c_tot - c_K.
This is the F2 mechanism of cycle 1 (there r3 = 0) written for odd characteristic, where the six pairs of a tuple
(u, u+g, u+g2, u+g+g2) have differences g, g, g2, g2, g+g2, g-g2. Dev: q = 5, 7, 11, 13 (n <= 6, 5, 4, 4):
r_K = 0.04 -0.85 0.70 | 0.05 -0.22 0.86 | -0.14 -0.03 | 0.07 -0.26, while the Goldbach-form residual r is 5 to 10.
q = 3 (n = 5..9): r_K = -0.50 0.29 -0.80 -1.38 -1.62: a drift, linear fit r_K = -0.80 - 0.39 (n - 7), scatter 0.45.

Fresh: r_K was never computed at (3,10), (3,11), (5,7) (c_tot there is known from cycle 3); nothing four-point was
computed at (3,12), (5,8), (11,5), (13,5).

Rules (verdict5.py); gates |gateK|, |gateH| < 1e-9 (sum of K and of H4 reproduce HL4):
* P5a (pair superposition holds for q >= 5): at (5,7), (5,8), (11,5), (13,5): |r_K| < 1.5 and |r_K| < |r|/3.
* P5b (q = 3 drift continues; pure superposition r_K -> 0 is the alternative): r_K(3,10) in [-3.3, -0.6],
  r_K(3,11) in [-3.7, -1.0], r_K(3,12) in [-4.1, -1.4].
* P5c (coefficient at blind points): c_tot(11,5) and c_tot(13,5) in [6.0, 8.0] (6q/(q-1) = 6.6, 6.5);
  c_tot(5,8) in [7, 12]; c_tot(3,12) in [9.5, 14.0] (even n high).
Overall PASS = P5a, P5b, P5c. If (3,12) does not finish before the hard stop, the verdict is given on the points
that exist and (3,12) is reported as not run.
