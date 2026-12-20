# DESIGN_A (angle A, F2[t]); written 11:10 UTC by the second X31 instance from the first instance's code

Setting (as w4b): u-space of size N = 2^(n-2) (P = t^n+t+1+t(t+1)u), I irreducibles, A(g) = #{u: u, u+g irreducible},
base = I^2/N, S(g) the pair singular series with mean 1 on the u-space (S0' = 0.83288), E(g) = A(g) - base S(g).
Four-point count over planes {0,a,b,a+b}: sum_{g != 0} A(g)^2 = 2 I(I-1) + sum_nd T. HL4 = (I^4/N^3) sum_nd S4.
bias = sum_nd T - HL4, c_tot = N bias / HL4 (C1 of w4b: c_tot = 3).

A plane has three nonzero vectors: two of the same top degree j, one of lower degree k. Cell (j;k).
lin_d = 2 base sum_{deg g = d} S(g) E(g) (the S-weighted pair sum rule of degree class d); lin = sum_d lin_d,
clin_tot = N lin / HL4 (w4b: kappa_sr/2, measured about 1, not derived).

Two shapes for the cell profile r(j,k) = N (T_cell - HL4_cell)/HL4_cell:
* FLAT ("uniform 3 extra positions per tuple"): r(j,k) = 3 in every cell.
* PAIR LINES: the excess of a plane is the sum over its three pairings (= its three difference vectors g) of the
  pair excess of that vector: T_cell - HL4_cell = (2^j/N) lin_k + 2 (2^k/N) lin_j, i.e. r(j,k) = lam_k + 2 lam_j with
  lam_d = N lin_d / (HL4 share of class d). Mean of lam_d is 1 (if kappa_sr = 2), but lam_d carries the zero noise
  of its own degree class (large for small d). Summed: c_tot = 3 clin_tot exactly in this model.
  Equivalent statement: sum E^2 = sum E_lin^2 + HL remainder, since sum E_lin^2 = 2 lin (Parseval on major arcs).
  So "3" = 1 (cross term 2 base S E of the own pairing) + 2 (E_lin^2, the two other pairings).
Discriminators: r3_tot = c_tot - 3 clin_tot (PAIR LINES: 0; FLAT: 3 - 3 clin_tot, not distinguishable in the mean),
and per cell r3(j,k) = r(j,k) - (lam_k + 2 lam_j as linlow + 2 linhigh) against r(j,k) - 3.
Vline = mass-weighted mean of r3(j,k)^2, Vflat = mass-weighted mean of (r(j,k) - 3)^2.
Dev (n = 10..19, an3.py): r3_tot = 0.30 -0.29 0.36 -0.04 0.04 0.10 -0.07; Vline/Vflat = 0.36 .. 0.0044 (falling).
