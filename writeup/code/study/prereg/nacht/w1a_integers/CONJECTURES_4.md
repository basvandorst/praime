# W1a conjecture 4 (2026-12-16 ~23:47 UTC): near-central zeros of complex characters make the finite-range prime races

DATA-PROMPTED (from the L-function side, not from primes): the zero search behind CONJECTURES_2 showed that many complex odd
characters of conductor <= 60 have a zero extremely close to s = 1/2 (gamma = 0.0064 for a character mod 53, 0.0069 mod 31,
0.019 mod 19, 0.048 mod 53, ...). Over x = 1e6..1e12 (u = ln x moves 13.8) such a term x^{i gamma}/rho barely rotates, so it acts
like a constant bias of size about 2/phi per class, an order of magnitude above Chebyshev's bias from the real characters. The class
bias vectors of the moduli below have never been computed in this directory (only the real-character means of theta were seen).

C4. The window-averaged class bias b_r(d) = < (N_r - pi_d/phi) ln x / sqrt x > over k = 0..600 is
  b_r = -(1/phi) [ sum_{real chi != chi0} chi(r) <c(x)> + sum_{chi != chi0} conj chi(r) sum_{|gamma| < 1} < x^{i gamma} g(rho ln x)/rho > ],
the second sum running over the zeros of L(s, chi*) with |gamma| < 1 (c4_zeros.json, from the Hurwitz-zeta Hardy function, all
229 characters with W >= 0.5), g(z) = 1 + 1/z + 2/z^2. The Rubinstein-Sarnak bias alone keeps only the first sum.
Code: c4_model.py.

Test set: the 14 moduli with a character zero |gamma| < 0.15: 19, 31, 37, 38, 41, 43, 44, 45, 47, 49, 53, 55, 57, 59.
* C4a: summed over these moduli and their classes, sum (b_meas - b_C4)^2 < (1/4) sum (b_meas - b_RS)^2.
* C4b: for at least 12 of the 14 moduli, C4 has the smaller squared error.
* C4c (no harm elsewhere): over the other 44 moduli, sum (b_meas - b_C4)^2 <= 1.1 sum (b_meas - b_RS)^2.
