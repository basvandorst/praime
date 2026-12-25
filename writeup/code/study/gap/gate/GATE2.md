# Prior-art gate 2: hull walk, parity of pi(x) below sqrt, next prime from count queries

Date: 25 Dec 2026 (fork, loop PA2). Method: 14 web searches, search-result snippets and arXiv abstract pages only; no full text read (no fetch tool in this fork). Weak gate.

## S1. Hull walk for lattice counts under a convex curve; vertex cost rule

Verdict: IN PRINT in substance (algorithm) and IN PRINT for the hyperbola case of the cost rule; the general integral rule NOT FOUND as such.

- Algorithm, O(n^(1/3)) time, O(log n) space for D(n) = sum floor(n/k): Sladkey 2012, arXiv 1206.3369, "A successive approximation algorithm for computing the divisor summatory function" (abstract: isolated values in O(n^(1/3)) time and O(log n) space). https://arxiv.org/abs/1206.3369
- Independent attribution: Li 2026, arXiv 2609.29949 ("Computing the divisor summatory function in N^(9/28+o(1))", randomized, analytic) credits the first N^(1/3+o(1)) algorithm for D(N) to D.H.J. Polymath and a distinct O(N^(1/3)) time, O(log N) space algorithm to Sladkey. https://arxiv.org/abs/2609.29949
- Hull-based counting as folklore: blog "chull sums" (gbroxey, June 2025) counts points under curves via the convex hull of the complement split into trapezoids. https://gbroxey.github.io/blog/2025/06/08/chull-sums.html
- Vertex count of the integer hull above xy = N (the hyperbola case of the cost rule): Alcantara, Blanco, Criado, Santos 2025, arXiv 2501.19193: between Omega(N^(1/3)) and O(N^(1/3) log N) vertices; Balog and Barany 2026, arXiv 2602.06897: order N^(1/3) log N exactly, every vertex on xy = n with N <= n <= N + 2N^(1/3), and an algorithm finding the next vertex in O(log) arithmetic operations. https://arxiv.org/abs/2501.19193 https://arxiv.org/abs/2602.06897
- General bound: Andrews 1963 (convex lattice polygon has O(area^(1/3)) vertices; Rabinowitz constant 2 pi^(2/3); Barany-Pach 1992 survey). Affine length = integral of curvature^(1/3) governs the vertex count of lattice polygons near a curve: Vershik-type result quoted in arXiv math/0503304 ("the number of their vertices grows like c * l_a(gamma) n^(2/3)"). https://arxiv.org/abs/math/0503304
- NOT FOUND: the rule "vertices ~ integral of min(1, |f''|^(1/3))" for a general convex decreasing curve, as a statement about the hull walk's cost. Queries: "number of vertices convex curve lattice points integral of curvature to the one third", "Jarnik Swinnerton-Dyer vertices", "Andrews area^(1/3) Barany", "integer hull xy >= N vertices".

Suggested wording: "The hull walk is Sladkey's successive approximation (2012); the N^(1/3) log N vertex count for the hyperbola is Balog-Barany (2026) and Alcantara et al. (2025); the general cost rule with the integral of min(1, |f''|^(1/3)) is ours in form, with Andrews' area^(1/3) bound and the affine length behind it."

## S2. Parity of pi(x) below x^(1/2) with no mu table

Verdict: PARTLY. The parity below sqrt x is in print (Polymath 4), the exact sum of 2^omega in x^(7/15) is in print (Lelechenko); the exponent 5/12 and "no mu table, O(log x) memory" NOT FOUND.

- Tao, Croot, Helfgott (Polymath 4), arXiv 1009.3956, Theorem 1.2: parity of the number of primes in an interval of [N, 2N] of length at most N^(1/2+c) in O(N^(1/2-c+o(1))) work, via sum of 2^omega(n) and the hyperbola identity. https://arxiv.org/abs/1009.3956
- Nielsen's blog "Finding primes: a fun subproblem" (Polymath): parity of pi(x) in x^(5/11+o(1)) is quoted there. https://michaelnielsen.org/blog/?p=664 (the exponent 5/11 is not in the paper's abstract; treat as a blog-stage figure)
- Lelechenko 2013, arXiv 1305.1639: sum of 2^omega(n) exactly in x^(7/15+eps), interval parity in O(x^(max(c, 7/15)+eps)); uses mu(d) tau(n/d^2). https://arxiv.org/abs/1305.1639
- Unpublished: Lifchitz's parity algorithm (OEIS A219097: "the parity of pi(n) can be obtained without calculating pi(n), and much more quickly"; checked against Staple 2015, arXiv 1503.01839); Oliveira e Silva, "Efficient computation of the parity of the prime counting function", cited as in preparation, not found. https://oeis.org/A219097 https://arxiv.org/abs/1503.01839
- Pawlewicz: squarefree count in n^(2/5) with a mu table (the opposite design).
- NOT FOUND: any exponent 5/12 for pi(x) mod 2; any removal of mu by iterating |mu(k)| = sum_{e^2 | k} mu(e). Queries: "parity of prime counting function algorithm below square root", "sum of 2^omega(n) algorithm x^(5/12) without Mobius table", "parity of pi 5/11 Polymath", "Lifchitz parity of pi(x) Oliveira e Silva".

Suggested wording: "Parity below the square root: Polymath 4 (interval, x^(1/2-c)), Lelechenko (x^(7/15)), Lifchitz (unpublished). Not found in print: the exponent 5/12, the mu-free tower, O(log x) memory. Lifchitz's unpublished page should be read before any of these is called new."

## S3. Next prime from count queries

Verdict: PARTLY. Binary search on the exact count and the parity-bisection-finds-a-prime argument are in print; the mod-m / D(m) statement and the parity lower bound NOT FOUND.

- Exact count: binary search finds p_n with at most log2 n calls to pi(x) (arXiv 2510.16285, 2025, quoting it as known). https://arxiv.org/abs/2510.16285
- Parity: Polymath 4 paper and threads: with pi(a), pi(b) of different parity, bisection finds a prime (adjacent p-1, p); the open part is finding the starting pair. Tao's 2009 thread: a parity oracle "nearly suffices" because p and p-1 have opposite parity. https://polymathprojects.org/2009/08/28/research-thread-iv-determinstic-way-to-find-primes/ https://arxiv.org/abs/1009.3956
- NOT FOUND: a statement that parity bisection cannot certify the NEXT prime; the mod-m oracle with the admissible-tuple diameter D(m) and the query count g/D(m) + log2 D(m); a lower bound of one parity query per candidate. Queries: "find next prime using prime counting function oracle binary search lower bound", "prime counting modulo m oracle admissible tuple diameter empty interval", "Polymath wiki finding primes next prime two primes", "nth prime oracle complexity". MathOverflow 313999 could not be fetched in this session (site refuses automated fetches).

Suggested wording: "Classical: binary search on the exact count; parity bisection finds a prime (Polymath 4). Ours, not found in the sources read: the count-mod-m oracle with D(m), its query law, and the elementary parity lower bound (likely folklore)."

## Not done
- No full texts read. MathOverflow 313999 unread (fetch refused). Lifchitz's primenumbers.net page unread.
