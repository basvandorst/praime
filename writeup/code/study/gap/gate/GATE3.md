# GATE3: prior art for "the shell count of an arbitrary short window computes d(n)" (25 Dec 2026, ~10:40-10:50 UTC)

Gate quality: weak. 10 web searches, snippets and abstract pages only; no full text read (no fetch tool in this fork).

## S1. Complexity of d(n) relative to factoring and primality

- Bach, Miller, Shallit, "Sums of divisors, perfect numbers and factoring", STOC 1984 / SIAM J. Comput. 15(4) 1986, 1143-1154.
  Snippet: "we demonstrate an equivalence between factoring and computing the function sigma(N), the sum of the divisors of N" (randomized polynomial-time reduction; also sigma_k). Credits Miller's thesis (phi(N) => factoring) as the first result of this kind.
  https://www.cs.cmu.edu/~glmiller/Publications/b2hd-BMS86.html ; https://epubs.siam.org/doi/10.1137/0215083
- Shallit, Shamir, "Number-theoretic functions which are equivalent to number of divisors", Inf. Proc. Lett. 20 (1985) 151-153.
  Snippet: computing d(N) is polynomial-time equivalent (deterministic Turing reductions) to computing the multiset of prime EXPONENTS e(N); squarefree test via d(N^(q-1)) for a prime q near log2 N; open question stated: can e(N) be obtained from a single d-oracle call of polynomial size. NOT an equivalence with factoring: d(N) gives the exponent pattern, not the primes (a semiprime pq has d = 4 and nothing more).
  https://cs.uwaterloo.ca/~shallit/Papers/ne0.pdf ; https://portal.mardi4nfdi.de/wiki/Publication:1064776
- Woll, "Reductions among number theoretic problems", Inf. and Comput. 72 (1987) 167-179: keywords factoring, discrete log, squarefreeness, probabilistic reductions; content not seen.
  https://portal.mardi4nfdi.de/wiki/Publication:1091136
- Morain, Renault, Smith, "Deterministic factoring with oracles", arXiv 1802.08444: oracles phi, lambda, order, sigma; no d(N) or omega oracle in the snippets.
- Squarefree detection: no polynomial algorithm known; Harvey-Hittmeir deterministic N^(1/8+eps); Booker-Hiary-Keating conditional (GRH); Gu-Martin arXiv 1709.02411: a fast count of automorphic representations would give a fast squarefree test (conditional statement). So "d(N) in polynomial time" would already imply squarefree testing in polynomial time, which is open.
  https://arxiv.org/abs/1304.6937 ; https://arxiv.org/abs/1709.02411 ; https://arxiv.org/pdf/2202.12401
- Landau 1988 "square parts of integers": not found in searches.

Verdict S1: PARTLY. In print: sigma(N) and phi(N) are equivalent to factoring (randomized); d(N) is equivalent to the exponent multiset e(N) (Shallit-Shamir), and gives squarefree testing, which is open. NOT FOUND: "d(N) is as hard as factoring" (it is not known; for squarefree N, d(N) = 2^omega(N) gives only omega). "d(n) = 2 iff n prime" is trivial, so a d-oracle decides primality; primality itself is in P (AKS), so this is no hardness statement.

## S2. Exact short-interval divisor sums are as hard as the problem itself

- Tao, Croot, Helfgott (Polymath), "Deterministic methods to find primes", Math. Comp. 81 (2012), arXiv 1009.3956. Snippets: "the parity of the prime counting function pi(x) is closely connected to the divisor sum function"; parity of pi on an interval of length <= N^(1/2+c) in N^(1/2-c+o(1)); "we do not know of a method to quickly and deterministically locate an interval with an odd number of primes".
- Lelechenko, arXiv 1305.1639, Theorem 2: for [a, b] in [x, 2x] of length at most x^(1/2+c), the parity of the prime count in O(x^(max(c, 7/15)+eps)).
- The comment attributed to Tao in arXiv 2608.24930 (sum of least prime factors in short intervals): the short-interval question "reduces to the distribution of semiprimes pq with p, q ~ x^(1/2) in intervals of a given length" (snippet; analytic, not computational).
Queries: "Tao finding primes divisor sum short interval as hard as factoring"; "polymath4 wiki finding primes divisor short interval hardness"; "Polymath 2^omega parity prime counting"; "Lelechenko parity interval theorem".
Verdict S2: NOT FOUND as a hardness statement. The literature connects interval parity to divisor-type sums constructively (upper bounds); no source read states that an exact window divisor sum for arbitrary short windows is as hard as primality or factoring. (The h = 1 case, window sum = d(p + 1), is trivial once written down; we found no one writing it.)

## S3. Lower bounds for lattice counting on a short arc of the hyperbola

- Alcantara, Blanco, Criado, Santos, arXiv 2501.19193: the lattice points above xy = n have between Omega(n^(1/3)) and O(n^(1/3) log n) hull vertices (a bound on the hull, not on algorithms).
- Balog, Barany, arXiv 2602.06897 (as cited by Li): 1/3 is the scale of the strip N <= xy <= N + 2N^(1/3).
- Li, arXiv 2609.29949: D(N) in N^(9/28+o(1)) randomized; "R = 3 cannot improve on 1/3 by this scheme" (a limit of its own block scheme); no lower bound for D(N) or for short arcs.
Queries: "lower bound lattice points hyperbola short arc counting divisors short interval"; "Sladkey successive approximation lower bound"; "Balog Barany hyperbola vertices"; "divisor summatory function lower bound complexity".
Verdict S3: NOT FOUND. No algorithmic lower bound for counting lattice points on a short arc (or in a thin shell) of the hyperbola in the sources read; the hull-vertex bounds concern the full curve and the hull representation only.
