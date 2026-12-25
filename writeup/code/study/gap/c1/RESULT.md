# Rung C(i): the short-window count on the lattice route (loops 194-195, fork gapC1, 25 Dec 2026, 08:58-09:01 UTC)

1. Window identity (proved; ident.py, 0 failures in 60 random windows, parts a-d; engine check 0/40 near 1e9-1e10).
   D(p+h) - D(p) = sum_{p<n<=p+h} d(n);  V(p+h) - V(p) = sum_{p<n<=p+h} 2^(omega(n)-1) = #prime powers in the window (mod 2);
   G(Z2) - G(Z1) = sum_{Z1<n<=Z2} #{a<b, m : a b m^2 = n}. In fractional parts: sum_{a<=sqrt p} (floor((p+h)/a) - floor(p/a))
   = h*H(sqrt p) + sum_a ({p/a} - {(p+h)/a}). Computing the right side "directly" = finding the divisors of the h window numbers
   = factoring / the sieve; 2^(omega-1) odd iff n is a prime power, so directly mod 2 it is h primality tests (excluded).
2. H3 refuted, H2 confirmed, with one structural fact (computed; hulldiff.py):
   the hulls of p and p+h share all but O(h ln p) vertices. p -> p+2: 21 of 1464 vertices change at 1e8, 49 of 8227 at 1e10,
   23 of 43016 at 1e12 (0.05 %). h = 10: 0.19 % at 1e12; h = 100: 2.6 %; h = 1e4: 98 %.
   The vertices that disappear are exactly the changed columns, i.e. the lattice points (a, n/a) of the shell p < ab <= p+h:
   in the zone a > max(2h, p^(1/3)) every shell point is a hull vertex of p for h <= 100 (8/8, 41/41, 536/536 at 1e12), and every
   differing vertex is at most one hull edge away from a shell point.
   Proved for h = 1: the outside set of p is {xy >= p+1}, strictly convex boundary, so every lattice point on xy = p+1 is an
   extreme point: d(p+1) = number of hull vertices of p (both branches) lying on the hyperbola p+1.
3. H1: for a > h each a contributes 0 or 1; the shell holds about h ln(p)/2 points, uniform in ln a, among p^(1/3) ln p vertices.
   They are ordinary vertices: nothing in the walk marks them before it reaches them. Locating them without the walk = finding
   the divisors of the window numbers in a range of a = factoring.
4. Verdict (derived + computed, no lower bound proved): the CHANGE of the lattice count over a window is local, O(h ln p)
   vertices (alpha = 1, beta = 1 in size), but the lattice route has only two ways to reach it: the full walk (p^(1/3) for D,
   5/12 for the tower, independent of h) or factoring the window (the sieve). So on this route the parity of pi on (p, p+h]
   costs p^(5/12), whatever h is. Assumptions: (i) the curve is read through hull vertices in order; (ii) the touching vertices
   ({p/a} within h/a of 1) cannot be found without visiting or factoring. To break next: (ii) by an analytic expression for
   sum_a ({p/a} - {(p+h)/a}) (Voronoi / exponential sums: the divisor-side twin of rung D), where the cost depends on h.
