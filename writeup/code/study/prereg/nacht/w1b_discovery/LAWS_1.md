# W1b registration 1 (2026-12-16, written before any computation at n >= 22)

Notation: sigma(n) = sum (XOR) over all monic irreducible P of degree n over F2 of P, as a polynomial in F2[t].
Training: n = 4..21 (computed by dump.c / sigma.py). Test: n = 22, 23, 24, 25, 26.
Q_k = product of all monic irreducibles of degree exactly k.

## L1 (exact identity, Teichmueller lift)
Let a = v2(n), s = a + 1, R = Z/2^s. For each monic irreducible P of degree d over F2 let P~ in R[t] be its
Teichmueller lift (monic, roots in the Teichmueller set; computed by s+2 Graeffe steps from the 0/1 lift).
Claim: sum_{d | n} d * sum_{deg P = d} P~^(n/d) = (-1)^(n+1)  in R[t] (all t^i coefficients, i >= 1, vanish).
Hence sigma(n) = ((-1)^(n+1) - sum_{d|n, d<n} d sum P~^(n/d)) / n, read mod 2 after dividing by 2^a and by the
odd part of n (sigpred.py predict()).
Training check: predicted == actual for every n = 4..21 (18/18).
Test: exact equality of the predicted and the directly computed sigma(n) at n = 22..26. Pass = 5/5 equal.
(Odd-n case is an elementary consequence of sum over F_{2^n} of the characteristic polynomial = 1; included as a
control for the pipeline; the even-n case via Galois rings is my own derivation sketch, not checked in literature.)

## L2 (small-factor law)
For every n with sigma(n) != 0, every irreducible factor of sigma(n) has degree <= floor(log2 n).
Equivalently sigma(n) is a product of Q_1, ..., Q_floor(log2 n) with multiplicities.
Training: holds for all n = 4..21 (factor degrees <= 2 for n = 4..7, <= 3 for 8..15, <= 4 for 16..21).
Additional clause: sigma(n) = 0 only for n a power of 2 with n >= 8 (training: zero exactly at n = 8, 16).
Test: n = 22..26: sigma(n) != 0 and all irreducible factors have degree <= 4. Pass = all 5.
