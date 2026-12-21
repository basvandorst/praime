# The derivative of a number (Dutch: De afgeleide van een getal)

Page of 14 December 2026. Kind: short explainer (one page, no interaction).

## What it shows

The arithmetic derivative (Lagarias): $p' = 1$ for every prime and the product rule $(ab)' = a'b + ab'$, hence

$$n' = n \sum_i \frac{e_i}{p_i} \quad \text{for } n = \prod_i p_i^{e_i},$$

always an integer. Examples: $12' = 16$, $30' = 31$, $(pq)' = p + q$, $(p^n)' = n p^{n-1}$. The page reads it as one operator touching two open problems.

## Claims and numbers

- Multiplicative side (classical): $n$ is squarefree iff $\gcd(n, n') = 1$, and otherwise $\gcd(n, n')$ contains a prime whose square divides $n$ ($50 \to 5$, $101^2 \cdot 103 \to 101$); the integer analogue of the polynomial test $\gcd(f, f')$ (Yun). The difference: $f'$ is free for polynomials, $n'$ needs the factorisation of $n$.
- Additive side (classical identities, the reading is the page's): $(pq)' = p + q$, so the semiprime preimages of $2b$ under $'$ are exactly the Goldbach pairs of $2b$; table: $2b = 8, 20, 50, 100$ have $1, 2, 4, 6$ Goldbach pairs and the same number of preimages. $(2p)' = p + 2$, so $p$ and $p + 2$ are both prime iff $(2p)'$ is prime (checked: 82 twin pairs returned exactly, range not stated). In $[1, 1000]$ the only even number that is not a derivative is 2.
- $\mathrm{ld}(n) = n'/n = \sum e_i/p_i$ is a homomorphism $(\mathbb{N}, \times) \to (\mathbb{Q}, +)$.
- Fixed points $n' = n$ are exactly $p^p$ (4, 27, 3125, ...); iterating the derivative, 62 % of the orbits measured escape to infinity and 38 % fall to 0 (range not stated; the dynamics is largely unproved).

## Insights stated

The multiplicative wall (factoring) and the additive wall (Goldbach, twins) are "the same stone": in polynomial rings differentiation is free and both questions are easy; in $\mathbb{Z}$ the derivative costs a factorisation. The logarithmic derivative turns multiplication into addition, which is why one operator reaches both worlds. The page marks the two-walls reading as its own and the derivative as Lagarias's.

## Open

The orbit dynamics of $n \mapsto n'$ (Ufnarovski-Ahlander conjectures are not named but this is that problem).

## Relation to the repo

Not checked.
