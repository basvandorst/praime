# W1a, registration 3: correlations between moduli (derived from LI, zero-free)

Registered before any correlation between moduli was computed. Uses pred2.txt (frozen).

Claim: under GRH + LI the fluctuations of E_psi(d,x) over u = ln x for different moduli are carried only by the primitive
characters they share, i.e. the characters mod g = gcd(d1, d2):
  Cov(E_psi(d1), E_psi(d2)) = phi(g)^2 Var_psi(g) / (phi(d1) phi(d2))   (0 when g <= 2),
  rho_pred(d1,d2) = Cov / sqrt(Var_psi(d1) Var_psi(d2)).
Data: E_psi(d, x_k), k = 0..600 (x = 1e6..1e12; x > 1e11 never looked at before this file). Pairs 3 <= d1 < d2 <= 60, excluding
pairs with identical character sets (d2 = 2 d1, d1 odd), for which the correlation is 1 by construction.
Sampling error: n_eff ~ 30 independent stretches per window (from the variance-ratio sd 0.2-0.3 in sim500.txt, sd ~ sqrt(2/n_eff)),
so a single sample correlation has sd ~ 0.18.

* X1: pairs with g <= 2: mean sample correlation in [-0.06, 0.06] (pairs share moduli, so no 1/sqrt(#pairs) credit beyond a factor 3).
* X2: pairs with g >= 3: mean |sample - rho_pred| <= 0.12, and least-squares slope of sample on rho_pred in [0.8, 1.2].
