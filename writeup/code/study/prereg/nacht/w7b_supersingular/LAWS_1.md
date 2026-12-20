# W7b LAWS_1 (registered 2026-12-17, before any degree >= 7 computation in this directory)

Setting. q = 2. For a modulus m, chi a primitive Dirichlet character of conductor m (deg m = D >= 3), order n.
L(u,chi) = sum over monic f, deg f < D, gcd(f,m)=1 of chi(f) u^deg f; chi is even (F2^* trivial) so
L = (1-u) L*(u), deg L* = D-2. Place p0 = the prime above 2 of Q(zeta_n) fixed by Place(n) in eng.py
(Teichmuller lift of a primitive n'-th root in F_{2^f} times 1 - pi, pi Eisenstein for the 2-power part).
"NP(chi)" = 2-adic Newton polygon of L*(u,chi) at p0, slopes normalised v(2) = 1.
"ss(chi)" = NP(chi^b) has all slopes 1/2 for every b coprime to n (whole Galois orbit).
Training: all moduli of degree 2..6 (1364 primitive characters, 222 cyclic covers), every claim below checked by code
on that table (analyze.py, stick.py, census2.py, covers.py, p2law.py, as_curves.py j <= 5).

## C1 Manin-Kronecker equivalence (theorem; computational check)
For each Galois orbit of primitive characters: ss(chi)  <=>  every zero of L*(u,chi) is sqrt2 x root of unity
(numeric: Weierstrass roots, torsion order <= 4000, tol 1e-8). Reason: a Weil number alpha with |alpha| = sqrt2 at every
archimedean place and v(alpha) = 1/2 at every place above 2 has alpha^2/2 a unit of absolute value 1 everywhere,
hence a root of unity (Kronecker); conversely torsion forces v = 1/2. Exact restatement: P(u)P(-u) = S(u^2) and all
zeros torsion iff 2^j | [u^(2j)] S for all j, i.e. the NP test is the exact cyclotomicity test.
Training: 0 mismatches over 70 conductors / all (modulus, order) classes.
TEST: degree 7 and 8: 0 mismatches between NP-ss and numeric all-torsion, per (conductor, order) class.

## C2 Modulus level
Modulus m is all-torsion (W5a sense) iff every primitive character of every conductor c | m is ss.
Training reproduces W5a exactly: {t^3, (t+1)^3, t^4, (t+1)^4, t^3(t+1), t(t+1)^3, t^4(t+1), t(t+1)^4}.
TEST: no modulus of degree 7, 8, 9 or 10 is all-torsion (the list is finite and complete at degree <= 5).

## C3 Stickelberger-Hodge law for prime moduli
P prime of degree d >= 3, chi_j = (generator-character)^j, j in the class of order n. Then
 (a) every slope of NP(chi_j) is 0 or 1 (the cover is "ordinary per eigenspace": no zero is ever torsion), and
 (b) there is a unit u mod 2^d - 1 (one per (P, n) class) with  #(slope 1) = s(u j mod 2^d-1) - 1,
     #(slope 0) = d - 1 - s(u j), s = binary digit sum (Stickelberger: Gauss sum of omega^-a has v = s(a)).
Training: 792 characters, 62/62 classes.
TEST: all primes of degree 7 and 8 (and 9 if run): 100 percent of (P, n) classes satisfy (a) and (b).

## C4 Gluing law (tame-wild additivity)
If the conductor m = m_1 ... m_r (r >= 2 coprime prime powers) and chi = prod chi_i, chi_i primitive mod m_i,
L* of each chi_i evaluated with the SAME zeta_n and the same p0:
    NP(chi) = NP(chi_1) u ... u NP(chi_r) u {0, 1}^(r-1)   (multiset union).
Training: 365/365 characters. Corollary C4b: a ss character has prime-power conductor.
TEST: degree 7 and 8, 100 percent of characters with r >= 2.

## C5 Cover level (necessity, Deuring-Shafarevich + C3/C4)
A cyclic cover (Galois orbit of a primitive chi; numerator = product over its nontrivial powers) of genus > 0 that is
supersingular has 2-power order and conductor t^k or (t+1)^k. Training: the 20 ss cyclic covers of degree <= 6 all are so.
TEST: degree 7 and 8: 0 exceptions. (Sufficiency is NOT claimed: t^5 covers are not ss.)

## C6 Artin-Schreier quadratic characters of conductor t^(j+1) (literature-derived, van der Geer-van der Vlugt "if",
Scholten-Zhu: no hyperelliptic ss curve of genus 2^k - 1 in char 2)
y^2 + y = f(1/t), f = x^j + sum of odd powers x^i (i < j), character chi_f(r) = (-1)^Res(f(1/t) dr/r).
Prediction: ss  <=>  every exponent of f lies in {1} u {2^i + 1}.
  j = 7 (genus 3): 0 of 8 ss.   j = 9: exactly the 8 with no x^7 term (of 16).   j = 11, 13, 15: 0 ss.
  j = 17 (if run): exactly the 16 with no x^7, x^11, x^13, x^15 term (of 256).
Training j = 3, 5: all 6 ss, consistent.

## C7 Conductor P^2 with a tame part (two competing registrations; at most one can pass at d = 4)
P of degree d, chi of conductor P^2 = (quadratic wild part) x (tame index a, order n' > 1 odd).
 C7b (orbit-average formula, fitted on d = 2, 3, 3/3 classes): multiset over the class of NP(chi) equals the multiset over
     a (q/gcd(a,q) = n', q = 2^d-1) of  {s(a)/d  x d} u {1 x (d-1-s(a))} u {0 x (s(a)-1)}.
 C7a (Shioda-Katsura analogy): such chi is ss iff 2^i = -1 mod n' for some i.
 TEST at d = 4 (degree 8): C7b predicts NO ss character (n' = 3, 5: slopes 0, 1/2 x4, 1; n' = 15: s = 1 or 3 gives
 1/4 x4, 1, 1 or 0, 0, 3/4 x4); C7a predicts ss for n' = 3 and 5, not for 15. Pure wild chars of P^2, d = 4: slopes 0^3 1^3.
