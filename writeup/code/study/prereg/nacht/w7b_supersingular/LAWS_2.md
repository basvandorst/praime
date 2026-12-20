# W7b LAWS_2 (registered 2026-12-17, after evaluating LAWS_1 on degree 7-8 (eval1_out.txt), before any degree 9-10
# computation and before any Artin-Schreier computation with j >= 17)

Known at registration: LAWS_1 C1, C2 (deg 7-8), C3, C4, C5, C7b pass; C7a fails (no ss character at all in degree 7-8);
C6 FAILS at j = 11, 13 (8 ss curves each where 0 were predicted: x^11, x^13 are ss because 11 | 2^5+1, 13 | 2^6+1,
Shioda-Katsura/Fermat mechanism, which C6 ignored). Training for D1 = j <= 15 (254 curves; asrule.py reproduces all 254).

## D1 Refined Artin-Schreier rule (asrule.py predict, frozen as of this file's hash)
y^2 + y = f(x), f = x^j + odd lower terms, j odd. ss  <=>
  (i) j | 2^i + 1 for some i ("SK-good"), and
  (ii) if j = 2^k + 1: every exponent of f is 1 or 2^i + 1;
       otherwise: f differs from x^j or from the reduced translate (x+1)^j by a combination of x and x^3 only.
Predictions: j = 17: 16 ss of 256 (exponents within {1,3,5,9,17}).
             j = 19: 8 ss of 512: x^19 + {0, x, x^3, x + x^3} and x^19 + x^17 + x^9 + {same 4}.
             j = 21: 0 of 1024 (21 not SK-good).   j = 23 (if run): 0 of 2048.

## D2 Stickelberger-Hodge (LAWS_1 C3) at degree 9, on the 8 primes of mods9.txt (random.seed(7) sample, chosen before
any degree-9 computation): 100 percent of characters have slopes in {0,1}; 100 percent of (P, n) classes admit the unit u.

## D3 Gluing (LAWS_1 C4) at degree 9 on the 12 composite moduli of mods9.txt: 100 percent of characters with r >= 2.

## D4 No modulus of degree 9 or 10 is all-torsion. Every degree 9-10 modulus whose proper divisors are all
all-torsion-or-vacuous is irreducible (to be checked by code) and so has non-ss characters by C3.

## D5 C7b at d = 5: conductor P^2 for P = the first two primes of degree 5 (mods10.txt: 1041, 1089), mixed characters of
order 62: multiset of NP over each class = multiset over a (31 values) of {s(a)/5 x5} u {1 x (4-s(a))} u {0 x (s(a)-1)}.
Consequence: no ss character.

## D6 Cover level at conductors t^9, t^10 (and by symmetry (t+1)^9, (t+1)^10 not run): the ss cyclic covers of genus > 0
whose conductor is exactly t^9 or t^10 are exactly the 8 quadratic AS covers with f in span{x, x^3, x^5} + x^9
(conductor t^10); none of order >= 4 and none of conductor exactly t^9.
