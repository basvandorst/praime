# W1a data-born conjecture 1 (2026-12-16 ~23:21 UTC): the distribution of the class excess is a zero-free Gamma law

DATA-BORN: found by looking at the training part (x <= 1e9, k <= 300) of E_psi(d,x)/D_psi(d); no theory predicted the shape.

C1. For each d, the log-x distribution of y = E_psi(d,x)/D_psi(d) is the Gamma law with mean 1 and shape a(d) = D_psi(d)^2/Var_psi(d)
(D_psi from pred.txt, Var_psi from pred2.txt, both zero-free; a ranges from 0.54 at d = 3 to 44.6 at d = 59).
(Motivation after the fact: a positively weighted sum of squared near-Gaussian character sums, two-moment Satterthwaite fit.)

Training check (all 58 moduli pooled, 301 checkpoints each, gam.py): fraction of PIT values u = F_Gamma(y) below
0.05/0.10/0.25/0.50/0.75/0.90/0.95 was 0.055/0.104/0.253/0.497/0.739/0.896/0.951 (max deviation 0.011). The Gaussian with the same
mean and variance gave 0.023/0.068/0.267/0.552/0.764/0.889/0.935 (sum of |deviations| 0.168 against 0.031 for Gamma).

Test (held out: k = 301..600, x = 1e9..1e12; x > 1e11 never inspected), pooled over the 58 moduli:
* C1a: at each of the 7 levels p, |fraction - p| <= 2 sqrt(p(1-p)/240) + 0.01 (240 = 16 independent prime-modulus character sets x
  about 15 independent stretches per 7-unit log window).
* C1b: Gamma beats the Gaussian: sum over the 7 levels of |fraction - p| for Gamma is below that for the Gaussian.
