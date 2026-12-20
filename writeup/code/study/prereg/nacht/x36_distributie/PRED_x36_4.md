# PRED_x36_4 (agent X36). Mirror in F_3[t] and F_5[t]. Written before any phi of an interval with N > n exists.

## Object (fqw.c = X33's fqj.c with the indicator replaced)
Interval f0 + {polynomials of degree < n}, f0 = t^N + a_{N-1} t^{N-1} + ... + a_n t^n monic of degree N. The interval
is a coset of the additive group F_q^n, so the pair counts A(g) = #{u in the interval: u, u + g irreducible}, g of
degree < n, have no boundary, and fqj's whole machinery (FFT over F_q^n, T3, the exact four-point sum, the Kirkwood
superposition) runs unchanged on the new indicator. The indicator is made by sieving the interval with every
irreducible P of degree <= N/2 (residue -f0 mod P, then all multiples). N = n is fqj itself.
Per interval (I = its own number of irreducibles; "N" below in formulas is q^n):
  base = I^2/q^n;  E(g) = A(g) - base S(g) with the full singular series S(g);
  HL4 = (I^4/q^(3n)) x C4 x (exact four-point singular sum of fqj), the same sum for every interval, scaled by I^4;
  nd = sum_g A(g)^2 - (2 I^2 - I) - 2 T3 with the interval's own T3 (3-term progressions inside the interval);
  c_tot = q^n (nd - HL4)/HL4;  c_K = exact pair superposition with the interval's own measured eps(g) = E/(base S)
  (fqj's 2 lam_tw_ex + lam_diag);  r_K = c_tot - c_K;  phi = -r_K HL4/(q^n I^2) = -(nd - HL4 - superposition)/I^2.
Note: for N > n the mean pair excess is negative (sum rule: sum_g E = -I (N - n - kappa)/N + ...), because the
diagonal needs N and the singular series supplies only n; this is inside c_K through the measured eps.

## Gates passed
* N = n: fqw reproduces X33's r_K: (3, 9): -1.623090 (X33 -1.623090), phi = 0.02849; (5, 6): +0.696790 (X33 +0.696790),
  phi = -0.02045. gateK, gateH as in X33 (1e-15).
* Window sieve (counts only, engine switched off): N = 10, q = 3: I = 1960, 1960, 1960 for the three intervals, sum 5880 =
  number of monic irreducibles of degree 10; N = 11: sum over the 9 intervals 16104 = (3^11 - 3)/11; q = 5, N = 7:
  2232 x 5 = 11160 = (5^7 - 5)/7. sum_g A(g) = I^2 exactly in each.

## Data (q4.sh, no reruns)
q = 3, n = 9: N = 10 (all 3 intervals), 11 (all 9), 13 (all 81); q = 5, n = 6: N = 7 (all 5), 8 (all 25).
DEVIATION from the brief (64 random f0): I take ALL intervals when there are at most 81; the mean is then exact for that
N and "scatter/sqrt(count)" only says how typical one interval is. At N = n + 1 with p not| N the q intervals are
images of each other under t -> t + c, so their phi are identical and the scatter is zero; as a tightening the se used
for N = n + 1 in the rule is the larger of its own and that of N = n + 2.

## Rule (verdict4.py, frozen; q = 3 only, reference 0.0268)
ORIGIN if phi(N = 10) <= 0.25 x 0.0268 = 0.0067 and phi(10) + 2.58 se <= 0.0268;
PINNED TOTAL if phi(10) >= 0.65 x 0.0268 = 0.01742 and phi(13) <= phi(10) - 2.58 sqrt(se10^2 + se13^2);
otherwise UNDECIDED.
q = 5 is reported without a verdict: X33 found no steady residual there (phi = -0.020 at (5, 6), jumping with n).

## Expectation
Registered in PRED_x36_1 before any data: phi(10) within 35 percent of 0.0268 (the count is still exactly pinned at
N = n + 1), i.e. not ORIGIN; form P' gives 0.0268, 0.0244, 0.0206 at N = 10, 11, 13. That stands as registered.
Now known to me (cycle 2): over Z the deficit is gone for y >= 2x. If F_3[t] behaves like Z I would now expect
phi(10) small. I do not know which of the two holds; F_q[t] has no boundary errors and the interval at N = n + 1 is
not obviously "shifted" in any sense in which [2x, 3x] is.
