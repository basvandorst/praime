# PRED_x31_3 (angle A, odd q): sum rules and the coefficient over F3, F5, F7, F11, F13. Frozen before the runs below.

Setting: all monic polynomials of degree n over F_q (q odd prime), N = q^n, I irreducibles, base = I^2/N,
A(g) = #{P : P, P+g irreducible} (deg g < n), S(g) the infinite-product pair singular series, E = A - base S.
S_G(s) the same series for sums s = P + P' (leading coefficient 2). Four-point: nd = sum_g A(g)^2 - (2I^2 - I) - 2 T3
(T3 = three-term progressions), HL4 = (I^4/N^3) sum over nondegenerate (g,g2) of S4; c_tot = N (nd - HL4)/HL4.
Code fq.c (HL4 exact by squarefree-e expansion; gate against brute force passed at (3,3),(3,4),(3,5),(5,3)).

Dev seen: F3 n = 3..9, F5 n = 3..6 (c_tot only for F3 n <= 9, F5 n <= 6). Nothing at the (q,n) below was computed.

Derived on dev, registered as predictions:
* Singular-series sum (arithmetic): sum_{g != 0, deg g < n} S(g) = q^n - n - q/(q-1) + o(1), and on the coset of
  sums sum_s S_G(s) = q^n - 1/(q-1) + o(1). (F_q[t] analogue of sum_{0<|d|<=h} S(d) = 2h - log h - (gamma + log 2pi):
  log h <-> n, gamma + log 2pi <-> q/(q-1).) With sum_{g != 0} A(g) = I(I-1) this makes the mean relative pair
  excess over HL exactly (n + q/(q-1) - N/I)/N -> (q/(q-1))/N.
* Top shift class: sum_{deg g = n-1} E(g) = base (zero count of even characters mod t^2 is 0; HL assumes -1/(q-1)).
* Coefficient: six pairs times the pair excess gives mean c_tot = 6 q/(q-1) relative to N = q^n (12 for q = 2, the
  known 3/N_u with N_u = 2^n/4; 9 for q = 3; 7.5 for q = 5), with parity noise (irreducibles only, no prime powers:
  real characters give a Chebyshev term at even n). Dev F3 n = 6..9: 10.40 7.80 12.13 6.81.

Rules:
* P3a (arithmetic identity, fresh q): |N - sum_{g!=0} S - n - q/(q-1)| < 3e-3 and |N - sum_s S_G - 1/(q-1)| < 3e-3
  at (q,n) = (7,4),(7,5),(7,6),(11,3),(11,4),(11,5),(13,3),(13,4), and at (3,10),(3,11),(3,12),(3,13),(5,7),(5,8).
  PASS = all 14 x 2.
* P3b (top class): sum_{deg g = n-1} E / base in [0.94, 1.06] at the same 14 (q,n). PASS = all 14.
* P3c (coefficient, F3, fresh n = 10, 11): (c_tot(10) + c_tot(11))/2 in [7.7, 10.3] (9 +- 1.3; excludes 3, 12 and
  20.25), and c_tot(10) > c_tot(11) (even n high). PASS = both.
* P3d (coefficient, F5, fresh n = 7): c_tot in [4.5, 10.5] (7.5 +- 3; dev 7.94 7.44 10.25). Weak by design.
* P3e (shift-degree profile, F3 n = 10, 11 and F5 n = 7): per shift class j, c_raw(j) = lam_own(j) + cq(j) with the
  class's own S-weighted pair sum rule lam_own carrying the structure: Vline/Vflat < 0.05, Vflat = sum_j w_j
  (c_raw(j) - 6q/(q-1))^2, Vline = sum_j w_j (cq(j) - mean cq)^2, w_j = HL4 share (dev 0.009 0.008 0.007 0.003;
  0.038 0.018 0.008). PASS = all three.
* Reported without verdict (not understood yet): r = c_tot - 2 lam_tw - lam_G (dev F3 2.99 2.30 2.63 2.72; F5 5.4
  6.9 8.9); second class sum (1/q at odd n?); ksr_tw, ksr_G.
Overall PASS = P3a..P3e. c_tot at F3 n = 12 and F5 n = 8 is NOT computed in this cycle (kept blind).
