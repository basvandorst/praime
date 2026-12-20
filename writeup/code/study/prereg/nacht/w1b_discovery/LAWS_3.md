# W1b registration 3 (2026-12-16 23:13 UTC). Gram (pair-coefficient parity) laws.

Status of test data: the tables D_n (irreducible indicator) for n = 22..26 exist on disk (written for the LAWS_2
test), but no pair-coefficient statistic has been computed from them yet.

Definition: for monic irreducible P = sum c_i t^i of degree n, G_n(x,y) = sum_P P(x) P(y) in F2[x,y];
equivalently the (n+1)x(n+1) matrix G_n[i][j] = #{P : c_i(P) = c_j(P) = 1} mod 2 (gram2.py gram()).
(The W mod 8 structure of the irreducible indicator is the quadratic form with polar matrix G_n + sigma sigma^T.)

## G1 (prime degree)
For prime p: G_p(x,y) = (1+x)^p (1+y)^p + (x+y)^p + 1 + x^p y^p  (mod 2).
Matrix form: G_p[i][j] = 1 iff i and j are binary subsets of p, i + j != p, and (i,j) not in {(0,0),(p,p)}.
Training: exact for p = 5, 7, 11, 13, 17, 19 (g1check.py); fails for odd composite n (9, 15, 21), as expected.
Test: n = 23, exact matrix equality. Pass = equal.

## G2 (degree divisible by 8)
G_16(x,y) = (x^8 + y^8) G_8(x,y) holds in training (sigma(8) = sigma(16) = 0). Conjecture:
G_{8k}(x,y) = G_8(x,y) (x^{8k} + y^{8k}) / (x^8 + y^8)  (mod 2).
Test: n = 24 (k = 3): G_24 = G_8 * (x^16 + x^8 y^8 + y^16), exact matrix equality. Pass = equal.
