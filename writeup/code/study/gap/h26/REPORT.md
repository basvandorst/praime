# gapH26: three hypotheses for a next-gap cost below x^(1/3) (loops 335-337), 25 Dec 2026, 11:53-11:58 UTC

Rules: no git, scratch only. Labels: proved / derived / computed / heuristic / refuted.

## Hypothesis B: the window sum of sigma(n) as a lattice count on a quaternary quadric (Kronecker-Hurwitz)

Statement. sigma(n) = n + 1 iff n is prime (n > 1). Kronecker-Hurwitz: sum_{t^2 < 4n} H(4n - t^2) = 2 sigma(n) - sum_{d | n} min(d, n/d) (n not a square), H the Hurwitz class number (weights 1/2, 1/3). The left side is a weighted count of reduced forms (a, b, c), b^2 - 4ac = t^2 - 4n, |b| <= a <= c: the window sum sum_{n in W} sigma(n) is (up to the min-divisor term and the weights) the number of lattice points (a, b, c, t) with 4ac - b^2 + t^2 in 4W, |b| <= a <= c.

Test (tests.py): the relation checked for all non-square n <= 40 by brute-force reduced-form enumeration: 0 mismatches (computed).

Cost (derived). For fixed (b, t) the condition is a hyperbola shell 4ac in 4W + b^2 - t^2 in the (a, c) plane at scale ~ n, cost ~ n^(1/3) each by the hull; there are ~ n pairs (b, t) (|b| <= a <= sqrt(n) and |t| <= 2 sqrt(n)): total ~ n^(4/3). As a shell on a 3-dimensional hypersurface in 4-space the count has no cheaper organisation: the quadric's "affine surface area" scales with its size, which is ~ n in every direction. The identity is a closed form for the hard side (class numbers) in terms of the easy side (sigma); using it backwards costs more than either. The twist (Eichler-Selberg in higher weight, Edixhoven-Couveignes for Hecke eigenvalues in polynomial time) gives a_p for PRIMES p; for composite n the eigenvalue is defined through the factorisation, so it cannot decide primality of n. Verdict: refuted on cost; the exact primality test sigma(n) = n + 1 has no cheap lattice encoding.

## Hypothesis E (own): 2^omega(n) as the number of square roots of unity; the window on a parabola

Statement (proved, classical): for odd n, #{x mod n : x^2 = 1 (mod n)} = 2^omega(n). So sum_{n in W, odd} 2^omega(n) = #{(x, n) : n in W odd, 0 <= x < n, n | x^2 - 1} = #{(x, k) : x^2 - 1 = k n for some n in W} = sum over k of the number of squares x^2 in (k p + 1, k(p + h) + 1] (with x < n): lattice points under the concave curve x = sqrt(k p) for k in [1, p], i.e. the SAME window quantity as section 32 (the parity of PP(W) through 2^omega mod 4) encoded on a parabola instead of a hyperbola.

Test (tests.py): the identity on two windows (p = 10^5 + 1, 10^6 + 3, h = 40, odd n): sums 136 = 136 and 142 = 142 (computed).

Cost (derived, measured). The affine perimeter of x = sqrt(k p) over k in [1, p]: f'' = -(1/4) sqrt(p) k^(-3/2), integral of |f''|^(1/3) dk = (sqrt(p)/4)^(1/3) * 2 sqrt(p) ~ p^(2/3). Measured lattice-hull vertices (upper hull of (k, floor(sqrt(k p)))): 6928 at p = 10^6 (0.69 p^(2/3)), 17404 at p = 4 * 10^6 (0.69 p^(2/3)). The hyperbola carries the same quantity at 0.33-0.39 p^(1/3) ln sqrt(p) (full) or 0.55 (2p)^(1/3) ln(A/z) (band). Verdict: a worse face of the same object; refuted as a route, but it shows that the window count is one number sitting on several curves, and the cost is the curve's affine perimeter, not the number's.

## Hypothesis D: the affine-perimeter law and its exits

Setting (the hull model, section 38): a window quantity is encoded as the number of lattice points under (or inside) a convex arc gamma, and computed by the lattice-hull walk; the walk's cost is c * Omega(gamma) * (log factor), Omega(gamma) = integral of kappa^(1/3) ds the affine perimeter (section 38, registered 4/4; constant measured here: 0.55 vertices per unit of (2p)^(1/3) ln(A/z) on the hyperbola band, 0.84-1.0 per unit of p^(1/3) on the quarter circle, 0.69 per unit of p^(2/3) on the parabola).

Statement D1 (derived from classical results). (i) Lower side: the hull walk visits every vertex of the lattice hull of the region, and for curves of the hyperbola or circle type the number of lattice-hull vertices is of the order of Omega(gamma) (Balog-Barany 1991 for the disc: ~ r^(2/3); Barany-Larman 1998: at most c A^(1/3) for area A, attained by smooth bodies). So in the hull model the cost of an encoding on gamma is Theta(Omega(gamma)) up to logarithms. (ii) Upper side: Blaschke's affine isoperimetric inequality, Omega(K)^3 <= 8 pi^2 A(K) for a convex body K of area A, with equality for ellipses. Hence any convex encoding of area A costs at most ~ A^(1/3), and the circle (sum of two squares, r_2) is the EXTREMAL case: cost p^(1/3) exactly because the disc maximises the affine perimeter at fixed area. The hyperbola band has Omega = (2p)^(1/3) ln(A/z): of the same order, with the logarithm from the unbounded arc. The parabola x^2 = k p has Omega ~ p^(2/3) because it is long (k up to p) at curvature p^(1/2) k^(-3/2).

Measured check of D1 (tests.py, hyp_fix.py), lattice-hull vertices:

| p | hyperbola full (a <= sqrt p) | hyperbola band (p^0.41, sqrt p] | quarter circle | parabola |
|---|---|---|---|---|
| 10^6 | 266 (0.39 p^(1/3) ln sqrt p) | 86 (0.55 (2p)^(1/3) ln(A/z)) | 102 (1.02 p^(1/3)) | 6928 (0.69 p^(2/3)) |
| 4 10^6 | 454 (0.38) | 152 (0.56) | 144 (0.91) | 17404 (0.69) |
| 10^8 | 1463 (0.34) | 507 (0.52) | 402 (0.87) | - |
| 10^10 | 8223 (0.33) | 3132 (0.56) | 1818 (0.84) | - |

Statement D2 (consequence, derived): in the hull model a window-parity method costs below p^(1/3) only if its encoding curve has affine perimeter o(p^(1/3)). A curve with Omega = o(p^(1/3)) enclosing area ~ p is flat almost everywhere (the affine perimeter is zero on polygonal arcs, where the lattice count is a floor sum, Euclid, polylog). The three natural encodings of the window (divisor pairs: hyperbola; sums of two squares: circle; square roots of unity: parabola) all land on curves with Omega >= p^(1/3). No encoding on a flatter curve is known; finding one is the exact form of rung E inside the hull model.

Exits from D1/D2 (the list):
1. A flat encoding: lattice points of a nearly polygonal region whose count encodes PP(W). Not known. The shell itself (area h ln(A/z)) is not convex; its boundary pieces are the two hyperbola arcs with Omega ~ p^(1/3) each (sections 40, 45: the hulls of p and p + h share all but ~4 edges per shell row, and the differing edges are the information).
2. Dimension >= 3: the 3-dimensional window count (section 42) costs x^(1/3) h^(2/3): the slices are hyperbolas again.
3. Function fields: cost min(h, q^L, q^m) with the dimension barrier geometric (sections 22-27).
4. Arithmetic steps outside the model: residues (Theorem A, section 34, constants only), factoring at the edges (Li 2026, randomised x^(9/28), conditional: section 45), per-candidate factoring or primality tests (section 41's frontier).
5. Non-lattice encodings (exponential sums with the B-process): equivalent to the hull (section 41, Part 2).

## Verdicts
- B: refuted on cost (n^(4/3) or worse); the identity checked.
- E: refuted on cost (p^(2/3)); the identity checked; it sharpens D.
- D: survives as a theorem-like statement in the hull model: cost = affine perimeter; the disc is extremal; below p^(1/3) needs a flat encoding, none known.

Classical: Kronecker-Hurwitz relation, Eichler-Selberg, Edixhoven-Couveignes, #{x^2 = 1 mod n} = 2^omega(n), Blaschke's affine isoperimetric inequality, Balog-Barany, Barany-Larman. Ours: the parabola encoding of the window 2^omega sum and its p^(2/3) cost, the three-curves comparison table, statements D1-D2 with the exit list.
