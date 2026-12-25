# gapH37: is the square coordinate forced? (loops 397-399)

## Definitions

A *lattice prime detector mod M* is a multiplicative f: N -> Z with
(D1) f(n) = 0 mod M for every n that is not 1 or a prime power, and f(p) != 0 mod M for every prime p;
(D2) a lattice representation: the local factor F_p(T) = sum_k f(p^k) T^k satisfies
     F_p(T) = prod_{e>=1} (1 - T^e)^(-m_e)  (mod M), coefficientwise, with integer multiplicities m_e
     (the same for every p), so that sum_{n<=Y} f(n) = sum over lattice points (c_{e,i}) with
     prod c_{e,i}^e <= Y, weighted by signs when m_e < 0 (Moebius-type weights).
Cost model (section 58 of GAP_25DEC.md, sliced hull): |m_1| linear coordinates give the base count
(2 coordinates: the hyperbola, x^(1/3); 3: x^(1/3) h^(2/3) by slicing); the smallest e >= 2 with m_e != 0
sets the h-dependence: dense fibres c <= h^(1/e) cost x^(1/3) sum_c c^(-e/3), i.e. h^(1/6) (e=2), ln h (e=3),
O(1) (e>=4), and location of the 0/1 fibres is cheap only for e >= 2.

## Lemma 1 (modulus and the number of linear coordinates) -- proved

(D1) with n = pq gives f(p) f(q) = 0 mod M for all primes p != q, and multiplicativity with f(p) the same
residue class u for all p (D2 forces f(p) = m_1 for all p) gives u^2 = 0 mod M with u != 0 mod M.
Hence M is not squarefree, and the T-coefficient identity m_1 = f(p) (exact, from the product expansion)
gives |m_1| >= u_min(M) := min{ min(u, M-u) : 0 < u < M, u^2 = 0 mod M }.
Table (minm1_out.txt): u_min(4) = 2, u_min(8) = 4, u_min(9) = 3, u_min(12) = 6, u_min(16) = 4, u_min(25) = 5,
u_min(27) = 9, u_min(36) = 6, ... ; u_min(M) >= 3 for every M != 4.
So the base count has at least two linear coordinates, and exactly two only for M = 4 with m_1 = 2 + 4j
(j integer; m_1 = 2 and m_1 = -2 are the small cases). A negative m_1 means Moebius-weighted linear
coordinates (sum of mu(a) mu(b) over ab <= Y): a Mertens-type sum, cost >= x^(2/3) by the known methods
(Deleglise-Rivat), so the cheap base is m_1 = +2: the plain divisor-pair hyperbola.

## Lemma 2 (M = 4: the square coordinate is forced) -- proved

The T^2 coefficient of prod_e (1 - T^e)^(-m_e) is exactly C(m_1 + 1, 2) + m_2 (only e = 1, 2 contribute).
(D1) at n = p^2 q gives f(p^2) f(q) = 0 mod 4 with f(q) = 2 mod 4, so f(p^2) is even. With m_1 = 2 + 4j:
C(m_1 + 1, 2) = (2 + 4j)(3 + 4j)/2 = (1 + 2j)(3 + 4j), a product of two odd numbers, hence odd.
Therefore m_2 = f(p^2) - C(m_1 + 1, 2) is odd, in particular m_2 != 0, for EVERY representation of EVERY
mod-4 detector. (The representation is not unique mod 4, but the T^2 identity holds over Z for each one.)

Enumeration (enum_detectors.py, K = 6, |m_e| <= 4): 4140 admissible vectors mod 4; m_1 in {-2, 2} only;
every m_2 odd; no vector with m_2 = 0. Mod 9: 486 admissible vectors, m_1 in {-3, 3} only; 162 have m_2 = 0,
all with m_3 != 0 (smallest non-linear exponent 3), none with |m_1| <= 2.

## Lemma 3 (M = 9: the square may vanish, but three linear coordinates are forced) -- proved

m_1 = f(p) in {3, 6} mod 9, so |m_1| >= 3 (Lemma 1). T^2: C(m_1 + 1, 2) + m_2 = f(p^2) in {0, 3, 6} mod 9;
for m_1 = 3: 6 + m_2 in {0, 3, 6}, so m_2 in {0, 3, 6} mod 9 and m_2 = 0 is allowed (f(p^2) = 6).
T^3: C(m_1 + 2, 3) + m_1 m_2 + m_3 = 10 + m_3 = 1 + m_3 in {0, 3, 6} mod 9, so m_3 in {2, 5, 8} mod 9: nonzero.
So a mod-9 detector can replace the square by a cube (h-cost ln h instead of h^(1/6)), but its base has
three linear coordinates and costs x^(1/3) h^(2/3) by slicing (sections 42, 58): worse than the mod-4 tower
for every h > 1. The D1 check of the truncated vector (3, 0, 2) shows 8 exceptions below 10^4 from the
unconstrained coefficients beyond T^6 (check_d1_out.txt); a full detector needs the tail fixed, which the
enumeration shows is possible (many vectors with m_4, m_5, m_6 != 0); the lemma does not depend on it.

## Theorem (sharpness of x^(1/3) h^(1/6)) -- proved within the sliced hull model

Among lattice prime detectors, the window cost in the sliced hull model is at least
  min( x^(1/3) h^(1/6)  [M = 4: two linear coordinates, square forced],
       x^(1/3) h^(2/3)  [|m_1| >= 3: three or more linear coordinates, any other modulus] ),
up to constants and logarithms; the minimum x^(1/3) h^(1/6) is attained by the mod-4 tower of section 32
(2^omega: m_1 = 2, m_2 = -1). Proof: Lemma 1 bounds the base dimension, Lemma 2 forces e = 2 when the base
is two-dimensional, Lemma 3 and section 58's rule give the alternative; the cost assignments are those of
sections 38, 42, 52, 54, 58.
What the theorem does not cover: encodings outside multiplicative detectors with local-factor
representations; per-candidate arithmetic; data-dependent floor programs; indirect encodings (section 51);
cross-fibre cancellations between coordinates (the model prices each fibre separately).
Classical: Theorem A mod m (the repo's RESEARCH.md), the Euler-product algebra of (1 - T^e)^(-m_e).
Ours: the definition of a lattice prime detector, the modulus lemma (u^2 = 0 forces M non-squarefree and
|m_1| >= u_min(M)), the parity argument for m_2, the mod-9 cube alternative and the sharpness theorem.
