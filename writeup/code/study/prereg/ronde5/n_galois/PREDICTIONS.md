# Experiment N: exactly periodic parts of F(n) and Galois orbits of zeros (registered 2026-12-16, before any pair frequency was computed)

## Setup

From k_zeros: kappa_sr(n) = c(n) sum_d w_d [V(d) - V_HL(d)], V(d) = (1/Phi) sum_{chi != chi0} |pi(n;chi)|^2, and
n pi(n;chi) = -sum_j rho_j^n + O(2^(n/2) n) for the nontrivial zeros rho_j = sqrt 2 e^(i theta_j). So the
oscillating part of kappa_sr is, up to O(2^(-n/2)),

    F_osc(n) = C(n) sum_{d, chi} (w_d/Phi(d)) * 2 sum_{j<k} cos(2 pi n phi_jk),
    phi_jk = (theta_j - theta_k)/(2 pi),  C(n) = c(n) 2^n / n^2  (tends to a constant).

All terms are pure cosines with phase 0. A pair (j,k) is "rational" if phi_jk = p/N exactly (rho_j conj(rho_k)/2
is a root of unity): its term is exactly periodic in n. phi = 0 (a double zero) adds to the mean, not to
the oscillation. Galois: c_k(chi) lies in Z[zeta_N], N = ord chi, and sigma_a(c_k(chi)) = c_k(chi^a) for
gcd(a, N) = 1, so L(u, chi^a) = sigma_a L(u, chi) and the zeros of chi^a are the Galois conjugates of those of chi.

Seen before registering (k_zeros, roots_19.txt, 4 characters of t^4+t+1): two order-15 characters have
phi = 1/5 and 3/5 (to 4 decimals); one order-5 character had phi = 0.694 (not obviously rational).

## Method (fixed now)

Roots of L(u, chi) by Durand-Kerner plus Newton polish in long double from long-double coefficients; the
nontrivial ones are those with |u| near 1/sqrt 2. A pair is called rational when the best continued-fraction
approximation p/N with N <= 1000 satisfies |phi - p/N| < 1e-13. (False-positive rate: about 6e-8 per pair.)
Full analysis on all moduli of degree <= 9 (they carry 99.5 percent of var F in k_zeros); counts only for
degree 10..12. Coincident frequencies (conjugate characters, automorphic images of moduli) are summed
coherently: var = sum over distinct frequencies of A^2/2 (A^2 for phi = 1/2).

## Rules

* **N1 (existence):** rational pairs exist far beyond chance: at least 100 times the expected false-positive
  count over degree <= 12, and the accepted errors are separated from the rejected ones (no pair with
  error between 1e-13 and 1e-9). Both order-15 characters seen above are among them.
* **N2 (Galois closure, binding consistency check):** for every character, the number of rational pairs and
  the multiset of their denominators N is the same for all chi^a, gcd(a, ord chi) = 1. Must hold in 100 percent
  of orbits; a single failure means a bug or a wrong argument.
* **N3 (size):** the rational part P(n) carries at least 10 percent of var F_osc over degree <= 9 (prior about
  even odds), and its period L = lcm of the denominators involved is reported.
* **V1 (validation of the frequency model):** the cosine sum over degree <= 9 reproduces the oscillation
  (mean removed over n = 28..120) of k_zeros' per-degree columns 4..9 with correlation >= 0.99.

Reported without verdict: which characters have rational pairs (orders, conductor degrees), zeros with
rational angle themselves, double zeros and what they add to the mean.
