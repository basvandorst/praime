# Highlights: the twelve best finds (Dutch: Hoogtepunten: de twaalf mooiste vondsten)

Page of 9 December 2026. Kind: static gallery of thirteen images with captions, selected from three earlier galleries of 134-140 images each. Three items (a layered grid of factorisations, a count of squares mod $m$, a structure factor of the $(a, b)$ field) and two single lines (an own quadratic sieve timing for RSA-100, a fitted "maker line" for semiprimes) concern factoring and are not summarised here.

## Items kept

- **Cycles of the largest prime factor.** The map $p \mapsto$ largest prime factor of $p + 210$ funnels 9586 primes into one cycle of 15 nodes. The map $p \mapsto$ largest prime factor of $2p + 3$ has the cycle $5 \to 13 \to 29 \to 61 \to 5$.
- **Truncatable primes.** 4260 left-truncatable primes against 83 right-truncatable; 15 are both. The largest left-truncatable prime has 24 digits: 357686312646216567629137.
- **The clock of 1/7.** The period 142857 of $1/7$: multiplying by 1 to 6 rotates the digits. The same holds for $1/17$, $1/19$, $1/23$ (full-period primes).
- **The mirror group (puzzle 1230).** Twelve primes below 1000 for which the digits of $1/p$ obey no simple carry-addition rule: 3, 11, 37, 41, 73, 101, 137, 239, 271, 281, 641, 859. In base 2 the rule never fails.
- **Artin's ladder.** The ratio (period of $1/p$)/$(p-1)$ is exactly $1, \tfrac12, \tfrac13, \ldots$; 37.4 % of primes have the full period (Artin's constant). The index-2 class is anomalously large (Hooley, Wagstaff).
- **Hidden composites between squares.** Between $r^2$ and $(r+1)^2$ the composites $(r + 1 - s)(r + 1 + s)$ form straight lines; a prime can never sit at offset $k = s^2 - 1$.
- **Covariance of residue classes.** The covariance matrix of prime counts in the classes mod 12 and mod 8: classes repel through shared conductors. An own derivation from the Montgomery-Soundararajan covariance predicted $T(11) = 0$, hit exactly.
- **Live interior points.** In a gap of length $g$, about $g/2$ interior points remain "live" (not divisible by 2 or 3) when $6 \mid g$ and about $g/3$ otherwise, one reason 6 is the most common gap.
- **Bit flips between consecutive primes.** The number of bits that change from $p$ to the next prime measures the distance to a power of two: at least 9 flips when a power of two is crossed, 2 or 3 otherwise.
- **Inverted Chebyshev bias in semiprimes.** Among semiprimes $pq$ with $p \equiv q \equiv 3 \pmod 4$ the class counts come out 940 against 563, the opposite of the prime race (one line; the rest of the semiprime material is factoring content).

## Insights stated

- Iterated "largest prime factor" maps have tiny attractors.
- The Chebyshev and last-digit biases have a matrix form whose zeros can be predicted, not only measured.
- Several famous digit curiosities (1/7, truncatable primes) are the same group theory of $(\mathbb Z / p)^{\ast}$ seen from different sides.

## Relation to the repo

Puzzle 1230 is `../../../1230.md`; the covariance derivation is in the study notes under `../../study/`.
