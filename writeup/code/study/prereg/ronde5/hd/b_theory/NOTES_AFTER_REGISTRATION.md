# Agent B: notes written after registration (2026-12-16 ~22:22 UTC). Not part of the registered predictions.

PREDICTIONS.md (sha256 ecb39645...) stays the only binding registration. Everything below was found after it,
on degree <= 12 data only, and is recorded here before any degree 13-16 check.

## Mechanism found on degree <= 12 (exactly certified, see gausscert.py, klein.py, cert.py)

Gauss-type zeros. Let m be the character order, k' = ord_m(2), G = g(chi') the Gauss sum of the character chi'
of F_{2^k'}^* through which chi factors (chi = chi' o Norm). Call a zero rho of L(u, chi) Gauss-type if
rho^w = zeta * G / 2^c for a root of unity zeta (w, c fixed by |rho^w| = 2^(w/2)):
m = 7: rho = zeta G/2 (G = 2 eta, eta = (-1 + sqrt -7)/2, the Frobenius of the CM elliptic curve over F_2);
m = 15: rho^2 = zeta G/2 (Q(sqrt -15), class number 2: rho itself is never in Q(zeta_15), so +-rho both occur);
m = 21: rho^2 = zeta G/4.
For m in {7, 15, 21} (the lift orders whose decomposition field, the fixed field of <2> in Q(zeta_m), is
imaginary quadratic) on every prime of degree <= 12:  rational pair  <=>  at least two Gauss-type zeros.
(e, m) = (6,7): 9/9 primes have one (3 have two); (9,7): 20/56 have exactly one, none two, hence no pairs;
(12,7): 108 one, 39 two or three = the 39 pair primes; (8,15): 6 one, 6 with 2 or 4 = the 6 pair primes;
(12,15): 105 one, 41 two or three = the 41 pair primes; (12,21): 6 with two = the 6 pair primes;
(4,15), the golden law: both zeros are Gauss-type.
Denominators come from the zetas: the Q(zeta_m)-irreducible factor through a Gauss-type zero is 1 - c u^(wd),
so the ratios are w d-th roots of unity times zeta_m powers. This is where the (12,7) denominator 3 comes from
(zeta in mu_21, a cubic factor), the denominator that already breaks the 2 m (e/k) rule.

The m = 3, 5, 9 pairs (decomposition field Q) are not Gauss-type: (6,3) and (12,3) partly come from
Q(sqrt -15) Weil numbers (rho^2 = omega^2 (-1 +- sqrt -15)/2, exact), (8,3) from Q(sqrt -7), (10,3) and (12,5)
are full or partial evenness L(u)/(1-u) = T(u^2) with non-CM T. These classes are rare and fall with degree.

## Post-registration risk assessment (does not change the registration)

* (15,7): r = 5 is odd like (9,7), where a second Gauss-type zero never occurred; registered 0 still looks right,
  but a few primes with two Gauss-type zeros would refute the point value.
* (16,15): r = 4, Gauss-type mechanism active; registered interval [1 %, 12 %] looks right.
* HD3 is more at risk than I registered (65 %): a cubic factor (zeta in mu_45 or mu_90) on (16,15) would give
  denominator 9 or 45, and a degree-7 factor would give 7, neither divides 120. Rough estimate now: 50 %.
