# REPORT gapH51 (fork; Lemma (L), loops 468-472)

Theorem L (deterministic oscillation) is PROVED: see DERIVATION.md section 1. For every eps there is c = eps^4/(12 (4 pi)^4) with |f_0(r+D) - f_0(r)| <= 5 eps R^(2/3) for all r in [R, 2R], 0 < D <= c R^(-1/3). Input: lattice remainder o(R^(2/3)) (van der Corput 1923 for the disc). Steps: gained edges <= 2|N|; lost edges have support increase realised by a new vertex; depth bound d_u <= t^2/(2r) + 1/t; visibility arc alpha <= sqrt(2(D + d_u)/r); <= 2 alpha U^2 + 1 primitive normals per arc; split |u| < eta R^(1/3), middle, > M R^(1/3).

Consequence: the pointwise theorem for every real r now follows from (V) alone:
  Var_{[R1, R1+H]} f_0 <= delta(R) R/H for some H -> infinity, H = o(R^(1/3)).
Large sieve gives Var << R^(2/3) + R log R / H: short by exactly one log (disc: multiplicities sum r_2*(n)^2 ~ N log N; generic K: Poisson small gaps, sum 1/delta_v ~ T^3 log T).

Numerics (disc, osc.py, r uniform in [R, 2R]; D in units of R^(-1/3)):

R=3000 (2000 radii, f_0 mean 939): D=0.25: max|df|=168, sd 41, max|df|/f_0 = 0.165, entering 488, lost/entering mean 0.94 max 1.43
                                    D=0.05: max|df|=88, sd 19, max ratio 0.083, entering 97, lost/entering max 2.00
R=12000 (1000 radii, f_0 mean 2369): D=0.25: max|df|=216, sd 68, max ratio 0.094, entering 1243, lost/entering mean 0.93 max 1.15
                                      D=0.05: max|df|=112, sd 29, max ratio 0.045, entering 249, lost/entering max 1.42
Weyl sums over primitive |u| <= 3R^(1/3) (1740 / 4412 directions): |S_1| rms 2.4-2.6 sqrt(#u), max 7.1-7.3 sqrt(#u) (dihedral coherence sqrt 8 = 2.83); twisted |K_1| rms 1.9-2.0 sqrt(#u), max 5.5-5.6 sqrt(#u).
Lemma checks (lemma_check.py): 0 violations of the depth bound (ratio max 0.995), of the lost-edge arc bound (ratio max 0.91), of gained <= 2 new vertices; 17656 lost and 18144 gained edges examined.
