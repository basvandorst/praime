# Experiment N, part 2 (registered 2026-12-16, before any degree 10-12 character was looked at)

Status: degree <= 9 analysed (N2, N3, V1 pass; N1 separation clause fails). A bug was found in kn.c: the
continued fraction overflowed long long when an exact rational left a remainder near 1e-20, so the C count
(1007) missed 325 exact pairs; the Python analysis (1332 rational pairs) was not affected. The first degree
<= 12 run used the buggy code; it was stopped and its partial output was not inspected (only its line count).

Post hoc observations on degree <= 9 (not verdicts):
* every rational pair has denominator dividing 2 * exp(G_d), G_d = (F2[t]/d)^*, exp = lcm of 2^deg P - 1
  (1332 of 1332). The narrower "divides 2 * ord chi" fails for 36 pairs (d = 659, G = C7 x C63).
* every one of the 336 characters whose only nontrivial component is a faithful (order 15) character of a
  quartic prime has its two zeros in ratio rho1/rho2 = zeta_5^(+-1); this gives kappa_sr an exact period-5
  pulse (+0.227 at 5 | n, -0.057 otherwise).

## Rules

* **N5 (prospective):** on degree 10, 11 and 12 (fixed kn.c, same tolerance 1e-13, N <= 1000), every
  rational pair has denominator dividing 2 * exp(G_d). One exception refutes it.
* **N6 (exact proof of the pulse):** for each of the three quartic primes and each of their 8 faithful
  characters, write L(u,chi) = (1-u)(1 + a u + b u^2) with a, b computed exactly in Z[zeta_15]. Then
  a^2 = (2 + zeta_5^e + zeta_5^-e) b holds exactly for e = 1 or e = 2 (equivalently rho1/rho2 = zeta_5^(+-e);
  note 2 + zeta_5 + zeta_5^-1 = golden ratio squared). Exact integer arithmetic modulo Phi_15; all 24 must hold.
* **N1 recount:** the fixed code counts rational pairs over degree <= 12; pass if at least 100 times the
  expected false-positive count (6e-8 per pair).
