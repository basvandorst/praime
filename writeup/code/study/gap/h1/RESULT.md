# Algebraic-order locator in F_p[t]: cost law with genus at depth (loops 230-233, fork gapH1)

Setting: F_p[t], deg g = n fixed (3 or 4), window universe U = {g + s : s in F_p} (size p, the "h = p" window of
section 16). Complete window counts are cheap; intervals cost min(S, p). Question: an order on U in which every
query of a locator is a complete algebraic window.

## 1. Nested algebraic windows and their genus (proved / derived)

(a) (proved) The additive group F_p has no proper subgroups, so nested windows must come from multiplicative
structure or from images of polynomial maps. Cosets r H_j of the subgroup H_j of 2^j-th powers (p = 2^a b + 1,
j <= a) form a binary tree of depth a with leaves of size b = (p-1)/2^a; a general chain of subgroups follows the
divisors of p - 1.

(b) (proved; checked 120 + 80 cases, 0 failures) The count of irreducibles over the coset r H_j is
   N(r H_j) = 2^{-j} [ (3(p-1) + 3A - B - C)/6 ]   (n = 3),   2^{-j} [ (2(p-1) - 2A - B + C)/4 ]   (n = 4),
plus O(n) corrections at the ramified s (disc = 0), where with m = 2^j
   A = sum_{u != 0} chi(D(r u^m))                     : affine points of the hyperelliptic curve C1: y^2 = D(r u^m),
   B = #{(a, u) : u != 0, r u^m = -g(a)}              : points of the superelliptic curve C2: r u^m + g(a) = 0,
   C = sum over the points of C2 of chi(E(a) g'(a)^2) : a character sum on the fibre product C1 x C2.
D = disc(g + s) has degree n - 1 in s, E = disc((g(x) - g(a))/(x - a)). The weight identities
(1 + chi D)(3 - r)/6 and (2 - r)(1 - chi D)/4 are those of section 16 (g1); the coset restriction is the
substitution s = r u^m, constant multiplicity m on F_p^*.

(c) (derived, Riemann-Hurwitz for hyperelliptic curves; squarefree case) genus(C1) = floor(((n-1) 2^j - 1)/2):
   n = 3: 0, 1, 3, 7, 15, ...  = 2^j - 1;     n = 4: 1, 2, 5, 11, 23, ... = floor((3 2^j - 1)/2).
Measured from the code: (3, j=1..3) -> 1, 3, 7; (4, j=1..3) -> 2, 5, 11. C2 has genus about (m-1)(n-1)/2, the
fibre product larger; C1 is the cheapest of the three and already gives the law.

(d) (computed) Real point-count cost (PARI hyperellcharpoly, Kedlaya-type) of A_j at p = 10009, n = 3:
   | j | window (p-1)/2^j | genus | time |
   | 0 | 10008 | 0 | 0.24 s |
   | 1 | 5004 | 1 | 1.0 s |
   | 2 | 2502 | 3 | 8.4 s |
   | 3 | 1251 | 7 | 129 s |
   At p = 12289 (p - 1 = 2^12 * 3): 0.31, 1.27, 13.2, 144 s for genus 0, 1, 3, 7; genus 15 (j = 4) overflowed a
   600 MB PARI stack. Each halving of the window multiplies the cost by 8 to 15 (local exponent in the genus 1.9
   then 3.2); the window (p-1)/16 = 768 would have been faster to enumerate than to count.
   Enumeration of the whole universe (10^4 candidates) takes about 3 s (section 16).

## 2. Cost law of a pure-counting locator (derived)

Order on F_p^*: the coset digits (which half at each level j = 1..a), then the leaf. "Next irreducible after s0"
descends the tree with O(1) coset counts per level; the count at level j costs T(genus_j) with genus_j ~ (n-1)2^{j-1}.
   cost = sum_{j <= a} T((n-1) 2^{j-1}),   dominated by the last level.
To reach a single element the tree must reach leaves of size 1 (b = 1: Fermat primes) or be followed by another
structure of index b; either way the final level has genus ~ p, so even with T(g) = g (reading the L-polynomial)
the cost is ~ p, and with Kedlaya/Harvey (T(g) = p^{1/2} g^{3..4} or p g^{O(1)}) it is p^{3.5} or worse. Checked
against the brief's estimate p^{1/2} 2^a = p^{3/2}/b: that assumed T(g) = p^{1/2} g, optimistic; the measured
exponent in g is 2-3.

Mixed locator (count down to depth j*, then test the (p-1)/2^{j*} candidates of the leaf): with T(g) = p^{1/2} g^c,
   cost(j*) = p^{1/2} 2^{j* c} + p 2^{-j*},   optimum 2^{j*} = p^{1/(2(c+1))},   cost = p^{1 - 1/(2(c+1))}:
p^{3/4} at c = 1, p^{0.9} at c = 4. Below h = p, but it tests candidates; it is a sieve with an algebraic
pre-filter, not a candidate-free locator.

## 3. Proposition (genus times window size), with proof sketch

Proposition. Let S subset of F_p be an algebraic window: the image of a polynomial map phi of degree d, or a coset of
a subgroup of index d. Then |S| >= (p-1)/d, and the irreducible count over S is a combination of complete
character sums on curves among which y^2 = D(phi(u)) has genus floor(((n-1)d - 1)/2) when D o phi is squarefree.
Hence   genus * |S| >= ((n-1)/2) (p-1) - |S|,   i.e. a window of size h needs a curve of genus >= c_n p/h.
Sketch: fibres of phi have at most d points, so the image has at least (p-1)/d elements (cosets: exactly
(p-1)/d). The count over S needs sum_{s in S} chi(D(s)); pulling back along phi gives sum_u chi(D(phi(u))) with
the fibre multiplicities (constant for cosets; for a general phi the multiplicity-free count needs the
Galois closure of phi, larger genus still). deg(D o phi) = (n-1) d; the hyperelliptic genus is floor((deg-1)/2)
(Riemann-Hurwitz). A point count of a curve of genus G determines its L-polynomial, 2G coefficients of size
up to p^{G}: any route that produces it reads/writes >= G numbers, so cost >= G >= c_n p/h.
Label: proved for the stated class (cosets and polynomial images with the hyperelliptic pull-back); the lower
bound "cost >= genus" is a statement about the model "count = L-polynomial of the pulled-back curve", not about
every algorithm.

Consequence (proposition of the brief): every algebraic order either has O(1) levels (bounded genus <=> maps of
bounded degree <=> windows of size >= p/O(1)) or a genus that grows like p/h, which eats the gain. Within this
model the wall of the integers, cost >= universe/h, reappears exactly: universe = p here.

## 4. Other shapes (derived, one paragraph each)

Intersections. The intersection of two complete windows image(phi_1) and image(phi_2) is the image of the fibre
product curve; its genus is about the product of the degrees (Riemann-Hurwitz for the fibre product), so
pinning a target by intersecting k windows of degree d costs genus d^k: the same law, size p/d^k against genus d^k.

Digits from the top. The next irreducible in lexicographic order of the top coefficients: fixing the coefficient
of t^{n-1} is one prescribed coefficient (m = 1: Carlitz, closed form), two coefficients is m = 2 (closed form,
section 11), m prescribed coefficients cost p^m (section 11: q^m curves, no collapse in the degree direction).
The digit tree has n levels and the count at level m costs p^m, so the locator costs about p^{n-1} = x/p:
bisection by digit = prescribed coefficients = x/h with h = p. The base-field windows are the m = n - 1 case
read sideways: cheap only because they are complete in the LAST coordinate.

## 5. Verdict (builder tone)

Obstacle: every candidate-free query is a complete sum on a curve, and the curve's genus is proportional to
(universe size)/(window size). The locator needs windows down to size 1, so its last query has genus ~ p.
Assumptions: (i) counts are point counts of the pulled-back curves (their L-polynomials); (ii) the windows are
images of maps or cosets (algebraic subsets of a line). What to break next: (i) by a point count that returns
only the trace (one number) in time independent of the genus: that would be a "trace oracle" for
superelliptic curves of large genus, and in the coset case the trace is a Jacobi-sum-like object:
sum_u chi(D(r u^m)) = sum over characters psi of order dividing m of Jacobi sums J(chi, psi) weights; for D a
product of linear factors these ARE Jacobi sums (closed form by Gauss sums, Stickelberger), computable in
poly(log p) per character but there are m = p/h of them: the same wall once more, now as "number of Jacobi
sums". (ii) by leaving the line: windows that are not subsets of {g + s} but of a higher-dimensional family
(two coefficients varying) where complete sums over a surface have bounded Betti numbers: that is the
representation-stability direction of section 14 and has the (2/q)^{n-1} count against it.

## 6. Classical vs ours

Classical: Riemann-Hurwitz, Weil bound, Kedlaya/Harvey point counting, Jacobi sums and Stickelberger, Carlitz.
Ours (no prior-art search): the coset-window identities with their checks, the genus-at-depth table with measured
cost, the proposition genus * |S| >= c p and its reading as the universe/h wall, the mixed-locator exponent
1 - 1/(2(c+1)).

## Files
coset.py (identities n = 3, 4 for cosets of 2^j-th powers, 120 checks against enumeration, 0 failures),
check.py (independent pure-Python check, n = 3, 80 cases, 0 failures), genus_cost.py (PARI point-count timing
by depth), genus_cost_10009.txt, genus_cost_12289.txt.
