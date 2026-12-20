# Agent C, round HD: the lift law over F3[t] (registered 2026-12-16, before any L-function was computed)

Setting. P monic irreducible of degree e over F3, G = (F3[t]/P)^* cyclic of order N = 3^e - 1, generator g,
chi_j(f) = exp(2 pi i j log_g f / N), order m = N / gcd(j, N). L(u, chi) = sum over MONIC f, deg f < e, of
chi(f) u^deg f. chi is even iff chi(-1) = 1 iff j is even iff m | N/2. Rational pair, double zero, error bar
and denominator bound (<= 1000, error < 1e-13 after Newton polishing in long double) exactly as in
ronde5/n_galois/kn.c. Lift: m | 3^k - 1 for a proper divisor k of e, k minimal. Escape: -1 in <3> mod m.

Only group arithmetic (no L-function) was used to write the class lists below.

Note on the translation. Over F2 the constant field gives no character (2^1 - 1 = 1). Over F3, k = 1 is a
proper divisor of every e and gives the quadratic character m = 2 (chi = Legendre of F3 composed with the
norm). So "prime degree has no lifts" becomes "prime degree has exactly one lift class, m = 2". For odd
prime e and m > 2, ord_m(3) divides e and is odd, so -1 is never in <3>: no escape.

Classes (m, parity, L = lift from k, X = escape, - = neither):

| e | N | classes |
|---|---|---|
| 2 | 8 | 2 E L1, 4 E X, 8 O - |
| 3 | 26 | 2 O L1, 13 E -, 26 O - |
| 4 | 80 | 2 E L1, 4 E L2, 5 E X, 8 E L2, 10 E X, 16 O -, 20 E -, 40 E -, 80 O - |
| 5 | 242 | 2 O L1, 11 E -, 22 O -, 121 E -, 242 O - |
| 6 | 728 | 2 E L1, 4 E L2, 7 E X, 8 O L2, 13 E L3, 14 E X, 26 E L3, 28 E X, 52 E -, 56 O -, 91 E -, 104 O -, 182 E -, 364 E -, 728 O - |
| 7 | 2186 | 2 O L1, 1093 E -, 2186 O - |
| 8 | 6560 | 2 E L1, 4 E L2, 5 E L4, 8 E L2, 10 E L4, 16 E L4, 20 E L4, 40 E L4, 80 E L4, 41 E X, 82 E X, 32 O -, 160 O -, 164 E -, 205 E -, 328 E -, 410 E -, 656 E -, 820 E -, 1312 O -, 1640 E -, 3280 E -, 6560 O - |

## Sample

All monic irreducible P of degree 2..8 over F3 (3, 8, 18, 48, 116, 312, 810 primes) and all N - 1
nonprincipal characters of each (degree 8: 810 x 6559 = 5.3 million). Full census is the plan. Fallback,
decided on running time alone before any degree-8 pair is looked at: all lift and escape classes in full plus
a uniform random sample of at least 300,000 other degree-8 characters. Extension if time allows: q = 5,
degrees 2..5, full census, same rules with 5 in place of 3.

## Rules

* **C0 (validation, Weil):** for every nonprincipal chi: odd chi has exactly e - 1 zeros, all on
  |u| = 3^(-1/2); even chi has L(1) = 0 (|L(1)| < 1e-12) and exactly e - 2 further zeros, all on
  |u| = 3^(-1/2). Any exception is a bug, not a finding.
* **C1 (sharp, prime degrees 3, 5, 7):** rational pairs occur only for m = 2. Zero rational pairs for every
  character of order m > 2: e = 3 (m = 13, 26; 8 x 24 characters), e = 5 (m = 11, 22, 121, 242;
  48 x 240), e = 7 (m = 1093, 2186; 312 x 2184 = 681,408). No escape exists. One pair refutes C1.
* **C2 (support, degrees 4, 6, 8):** rational pairs occur only in L or X classes. Classes marked - have none:
  e = 4: 16, 20, 40, 80; e = 6: 52, 56, 91, 104, 182, 364, 728; e = 8: 32, 160, 164, 205, 328, 410, 656,
  820, 1312, 1640, 3280, 6560.
* **C3 (denominators):** for lift characters, every denominator divides 2 m (e/k).
* **C4 (frequency):** in each of degrees 4, 6, 8, at least 10 percent of the lift characters have a rational
  pair.
* **C5 (theory, elliptic):** for e = 3, m = 2, L(u, chi) is the L-function of the elliptic curve y^2 = +-P(t),
  which is supersingular iff the t^2 coefficient of P is 0. Over F3 the irreducible cubics with that
  property are t^3 + 2t + 1 and t^3 + 2t + 2 (a_3 = -+3). Prediction: exactly these two primes have a
  rational pair at e = 3, each with denominator 6, and the other 6 cubic primes have none.

## Priors (not rules; stated so they can be scored)

* The quadratic class m = 2 is a hyperelliptic (genus (e-1)/2 or (e-2)/2) Frobenius: rational pairs there are
  supersingular or partly supersingular curves, and I expect some of their denominators to break C3 at
  e >= 5 (probability 0.5), since supersingular angles need not divide 4e.
* Parity: the lift/non-lift split does not depend on parity (0.6). Over F2 every character is even, so the
  even characters are the direct analogue; if parity matters I expect odd characters to have fewer pairs.
* Escape classes (4,5), (4,10), (6,7), (6,14), (6,28), (8,41), (8,82) have rational pairs (0.7); these are the
  pure Gauss sum (Stickelberger) cases.
* A golden-law analogue (a whole class in which every character has a pair with one fixed root-of-unity
  ratio) exists over F3 at some e <= 4 (0.35), most likely in an escape class with two zeros, (4,5) or (4,10).
* C1: 0.8. C2: 0.65. C3: 0.5. C4: 0.6. C5: 0.85.
