# GATE4: prior art for GAP_25DEC.md sections 30 (parity of pi(x;k,a)) and 21-27 (h-dependent interval parity)

Date: 25 Dec 2026, ~10:58-11:05 UTC. Method: 11 web searches (standard + extended), snippets and abstract pages only; no full text read (no fetch tool in this fork). Weak gate.

## S1. Parity of pi(x; k, a) below x^(1/2) by lattice counts

Verdict: IN PRINT in substance (Tao-Croot-Helfgott, Polymath 4), exponent weaker than our claimed bookkeeping.

- D.H.J. Polymath, "Deterministic methods to find primes", Math. Comp. 81 (2012), arXiv 1009.3956 (https://arxiv.org/abs/1009.3956, https://arxiv.org/html/1009.3956v4). Search snippet (not verbatim text of the paper): "using a cyclotomic polynomial as the auxiliary function, one can compute the parity of pi(x; a, q) for any q = O(N^(c/10)) in time O(N^(1/2 - c/4 + o(1)))"; and: "it is conceivable that an interval [a, b] contains primes yet has an even count in every residue class mod q with q = O(N^(c/10))" (why it does not prove their Conjecture 1.1).
- Polymath blog, research thread V (https://polymathprojects.org/2009/10/27/research-thread-v-determinstic-way-to-find-primes/): a comment suggests the twisted method computes pi(x, a, q) parity in about x^0.45 with dependence on q (snippet only).
- Also found, to read: arXiv 2612.17764 "Computing Dirichlet's primes: from Dirichlet's GRH to N^(o(1))" (2026), cites Polymath 4; about primes in arithmetic progressions (deterministic, subexponential). Not read.
- Not found: a lattice-count (hull walk) formulation with class-restricted Mobius-over-squares tower and convex class fibres; any exponent 5/12 for classes.

Suggested wording: "The parity of pi(x; q, a) below the square root is in Polymath 4 (remark after Theorem 1.2: O(N^(1/2 - c/4 + o(1))) for q = O(N^(c/10)), via a cyclotomic auxiliary polynomial). Ours: the explicit class-restricted lattice chain (V_a tower, convex class fibres, k hull walks per count), implemented and checked at x^(1/2); the x^(5/12) bookkeeping is an argument, not implemented. The negative result on the character twist (invisible mod 4) is ours."

Queries: "parity of prime counting function in arithmetic progressions algorithm pi(x;q,a) mod 2"; "polymathprojects.org finding primes parity pi(x) arithmetic progression OR mod 4 OR residue class"; "Deterministic methods to find primes reduced prime counting pi(x;a,q) parity residue class q = O(N remark"; "prime counting function modulo 2 OR parity arithmetic progression lattice point counting algorithm below square root Chebyshev bias"; "Lelechenko 2013 parity primes interval arithmetic progression OR residue class sublinear summation".

## S2. Interval parity cheaper for shorter intervals (cost law like x^(1/3) h^(1/6))

Verdict: NOT FOUND. Published cost laws are flat or increasing in the interval length.

- Polymath 4, Theorem 1.2 (snippet, matches the abstract): "There exists an absolute constant c > 0, such that one can (deterministically) decide whether a given interval [a, b] in [N, 2N] of length at most N^(1/2+c) contains an odd number of primes in time O(N^(1/2-c+o(1)))." Cost independent of the length; proof via sum of tau(n) mod 4 restricted to squarefree n, Mobius expansion "sum over d of mu(d) times a sum of tau(m) over m between a/d^2 and b/d^2", Dirichlet hyperbola. Whether the paper remarks that the d-sum terms vanish for d^2 above the length could not be confirmed from snippets.
- Lelechenko, arXiv 1305.1639 (https://arxiv.org/abs/1305.1639), Theorem 2 (abstract, verbatim): "Let [a,b] in [x,2x], b-a <= x^{1/2+c}, c is an arbitrary constant such that 0 < c <= 1/2. Then a parity of #{p in [a,b]} can be determined in time O(x^{max(c,7/15)+eps})." Flat below x^(7/15), increasing above.
- No source read gives a cost decreasing with the interval length, nor an x^(1/3) h^(1/6) law, nor a hull-walk-based interval parity.

Queries: "Polymath deterministic methods to find primes parity of pi(x) short interval x^(1/2-c) Theorem 1.2"; "Deterministic methods to find primes Section 2 parity sum of divisor function over interval d^2 terms vanish short interval proof"; "number of primes short interval parity algorithm cheaper than counting all primes sum 2^omega lattice points"; "parity number of primes interval length h cost depends on h x^{1/3} divisor sum shorter interval algorithm prime counting lattice"; "arxiv 1305.1639 Lelechenko theorem tau 2^omega interval parity cost 7/15 proof idea".

Suggested wording: "Interval parity below the square root is Polymath 4 (N^(1/2-c), length up to N^(1/2+c)) and Lelechenko 2013 (x^(max(c,7/15))); both costs are flat in the length below their thresholds. A cost that falls with the length was not found in print (sources read: abstracts and snippets only)."
