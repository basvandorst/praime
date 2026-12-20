# W7a LAWS_2 (registered 2026-12-17, before any computation on degree-9 c; LAWS_1 test run in progress, its outputs not read)

Out-of-sample in c: the residue law R was learned only on deg c <= 7. Here every c of degree exactly 9 (512 polynomials,
all non-square since t^9 is an odd term; b = sqrt(c') has degree exactly 4), F = X^4 + c, monic h of degree m = 10, 11, 12,
all 2^m values (exhaustive). Notation as in LAWS_1: c = a^2 + t b^2, x(r) = r^4 + c mod b.

Training basis: x4_tables.json (deg c <= 7). On those tables (fitchar2.py, run before this file): every c with squarefree b
of degree >= 1 (128 of 128) fits the form s_c(r) = sigma * prod over primes P | b of (-1)^Tr_P(lambda_P / x(r) mod P);
for irreducible b of degree >= 2 the fit is unique and sigma = +1.

R5a (class structure, new c): for each of the 512 c and each m, mu(h^4+c) * (-1)^m is constant on the classes h mod b, and the
     class function is the same at m = 10, 11, 12. PASS iff zero inconsistent c.
R5b (squarefree criterion): h^4 + c squarefree iff gcd(x(h mod b), b) = 1. PASS iff zero exceptions.
R5c (additive-character law, irreducible b): for the 96 c whose b is one of the irreducible quartics t^4+t+1, t^4+t^3+1,
     t^4+t^3+t^2+t+1, there is lambda in F2[t]/b with s_c(r) = (-1)^Tr(lambda / x(r)) for all 15 admissible r (sigma = +1).
     A random sign function on 15 points fits one of the 16 such characters with probability 16/2^15, so a chance pass of
     all 96 is impossible. PASS iff all 96 fit (allowance: 0 misses).
R5d (CRT product form, squarefree reducible b): for every c with squarefree reducible b, s_c factorizes as
     sigma * prod_P (-1)^Tr_P(lambda_P / x mod P). PASS iff all fit; reported together with how many of them are
     informative (more admissible residues than free parameters allow).
R5e (counting consequence): over all 512 c and each m, no irreducible value lies in a class with (-1)^m s_c = +1
     (follows from R5a; zero exceptions).
