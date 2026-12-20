# Corrections to NOTES_AFTER_REGISTRATION.md (2026-12-16 ~22:32 UTC; PREDICTIONS.md untouched)

* The remark "Q(sqrt -15), class number 2: rho itself is never in Q(zeta_15), so +-rho both occur" is wrong.
  (8,15) has 6 primes with exactly one Gauss-type zero rho (rho^2 = zeta G/2) and no -rho, so rho lies in
  Q(zeta_15) there. The law "rational pair <=> at least two Gauss-type zeros" is unaffected.
* Proof checks on individual primes after registration (40 random primes each, check16.py):
  (16,15): 38 with no Gauss-type zero, 1 with one (no pair), 1 with three (pairs 1/5, 3/10, 1/10);
  (15,7): 35 with none, 5 with exactly one, none with two, no pairs. The law holds on all 80.
