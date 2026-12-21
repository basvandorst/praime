# RSA-110 in digits (Dutch: RSA-110 in cijfers)

Page of 29 November 2026. Kind: long interactive explainer. Factoring content, summarised abstractly here, without the operational details. It takes one historical RSA Factoring Challenge number (RSA-110, factored publicly in 1992) and uses its digits as the thread for a tour of prime structure and of why factoring is hard.

## What it shows

- Three digit sequences (the modulus and its two known factors) drawn as lines, with variants in different bases and per-digit operations, and a correlation view; the relation product = factor times factor is made visible digit by digit.
- A prime-structure section built around the factors: gaps and the Hardy-Littlewood-Gallagher prediction, the last-digit bias of Lemke Oliver and Soundararajan, the Chebyshev race mod 4, the Riemann explicit formula and the Mertens walk, each measured both near the factors and for small primes.
- A study of "hidden relations" between the digits of the product and the factors, framed as a polynomial carry identity, and a measured conclusion about how much is recoverable from the public number alone.

## Claims and conclusions

- One correlation among the digit patterns (about $+0.57$) is explained completely and shown to be a chance arithmetic coincidence of the factors, visible only to someone who already knows them; from the public number alone it carries no information. The explanation runs through $L(1, \chi)$ and the Dirichlet class-number formula.
- An "information-preservation" statement: any method that guesses side information and then recovers a factor by lattice reduction needs on the order of $N^{1/4}$ attempts, confirmed by measured scaling exponents on small numbers that stay near $1/4$.
- The page's own sieve derivation lands on the classical quadratic-sieve / number-field-sieve family, which the page states plainly; the gains it measures are in implementation, and the honest estimate for the challenge number is still a large computation, far short of the public 1992 effort.
- Real-world breaks come only from weak key generation (the ROCA weakness, shared factors from poor entropy), not from a new algorithm; the challenge number showed no such weakness.

## Insights stated

- Primes are not random but their exact location is unpredictable; the structure shifts probabilities by a few percent and says nothing about which two primes someone chose.
- Divisibility of the product by a factor is a purely global property: no local view (a residue, a size bound) sees it, which is why the problem is hard.
- The treatment is educational: it explains the known methods and why the wall holds, and is careful to distinguish classical results from its own framing.

## Relation to the repo

Study material on these themes is under `../../study/semiprime/`; the class-number and last-digit facts touch `../../../../FACTS.md`.
