# W7b LAWS_3 (registered 2026-12-17, after training ratios.py on primes of degree 3-6 (ratios_3_6.jsonl);
# before running ratios.py on any prime of degree >= 7)

Question: for prime moduli no zero is torsion (C3: slopes 0/1), but ratios of zeros of ONE L*(u,chi) can be (golden law).
Training (degree 3-6, 20 primes): a character has a pair of zeros with torsion ratio (numeric, order <= 4000, tol 1e-8)
iff its prime P is fixed by an involution of PGL2(F2) acting by t -> t+1, 1/t or t/(t+1) (P -> den^d P(num/den)):
d = 4: the 3 involution-fixed primes, all 8 faithful characters each (ratio order 5), none of order 3 or 5;
d = 6: the 3 involution-fixed primes (73, 91, 109) have pairs in orders 3, 7, 9; the 6 primes with trivial stabilizer
have none; d = 3 (stabilizer of order 3, one zero) and d = 5 (no stabilizer) have none.
Mechanism proposed: the involution lifts to an automorphism of the cyclic cover that acts on F2[t]/P as Frob^(d/2), so
J splits up to isogeny into pieces exchanged by a Frobenius twist; zeros exchanged by it have equal 2-adic valuations
everywhere (Stickelberger: s(2^(d/2) a) = s(a)) and hence torsion ratio (Kronecker).

## E1 Degree 7 (18 primes, no PGL2(F2) stabilizer exists for any of them): no character of any prime of degree 7 has a
torsion-ratio pair.
## E2 Degree 8 (30 primes): the 6 involution-fixed primes 301, 313, 361, 379, 445, 471 have characters with torsion-ratio
pairs; the other 24 primes have none.
## E3 Degree 9, primes with an order-3 stabilizer (515, 769) plus the first 2 primes of degree 9 with trivial stabilizer:
the trivial-stabilizer primes have no pairs. (No prediction for the order-3 stabilizer primes: exploratory.)
## E4 Consistency with C3 (theorem-level): every torsion-ratio pair joins zeros of equal valuation at every prime above 2;
in particular, a character whose class has s(u j b) - 1 ones for every b with both slope groups of size <= 1
(e.g. d = 4, s = 2) has no pair.
