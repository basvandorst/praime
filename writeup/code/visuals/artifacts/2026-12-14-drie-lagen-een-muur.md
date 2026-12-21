# Three layers, one wall (Dutch: Drie lagen, een muur)

Page of 14 December 2026. Kind: synthesis page (one screen, no interaction). The map of the session of 13-14 December: the map $n \mapsto$ its prime factors has three "resolution layers": predict (where are the primes), decide (is $n$ prime), factor (what are the factors). The third layer is factoring content and is only listed here, not summarised.

## Layer 1, predict (page: solved, arithmetic)

- Wheel concentration mod 30030: keep 19 % of the integers, catch 99 % of the primes; gain $M/\varphi(M) = 5.21$.
- The singular series $\prod (r-1)/(r-2)$ governs every cluster to 1-4 %.
- Diffraction: Bragg peaks of height $N \mu(b)^2/\varphi(b)^2$ at $q = 2\pi a/b$, a crystal modulo a squarefree primorial.
- Entropy of the next gap: 0.76275 bit (a closed sum over primes).
- Ceiling: of the surviving numbers 67 % are composite; the layer localises primes but does not distinguish them. No Riemann zeros needed.

## Layer 2, decide (page: solved, polynomial time)

- One Fermat base-2 probe per number, $O(\log n)$: catches 99.979 % of the composite survivors, purity $0.33 \to 0.9996$ (3.0x).
- Miller-Rabin with a few bases is exact below $3.2 \cdot 10^{18}$; AKS is deterministic polynomial (classical).
- A rejection proves "composite" without showing a factor. Prime powers $p^k$ are also recognised cheaply (perfect-power test plus primality, $O(\log^2 n)$). Squarefree and semiprime recognition sit in the gap between layers 2 and 3 (not known to be in P without factoring). The squarefree test $\gcd(n, n') = 1$ with the arithmetic derivative ports from polynomials (Yun) to $\mathbb{Z}$, but $n'$ itself costs the factorisation (see `2026-12-14-afgeleide-van-een-getal.md`).

## Layer 3, factor

Skipped: factoring content (the page's own measurements of why cheap functions of $N$ do not yield factors, lattice methods and a period-finding model). The page's conclusion as a statement about primes: the hard core of the map lives in balanced semiprimes $n = pq$ with $p \approx q$ both large, exactly the numbers that layer 1 cannot separate from primes (65 % of the survivors mod 30030); every other shape of $n$ is cheap. The measured fraction of hard $n$ shrinks from 0.66 to 0.35 as the trial-division bound grows from $10^3$ to $10^5$.

## Insights stated

Building primes (layer 1) and taking numbers apart (layer 3) are two ends of one map, with layer 2 as the cheaply crossable middle. The "crystal" (the arithmetic layer) is fully understood; primality and the factors live in the diffuse part that escapes it.

## Relation to the repo

`LOGIC.md` (three-layer map), `2026-12-14-priemen-zonder-riemann.md` (layer 1 in detail), `writeup/code/study/semiprime/` (layer 3 code).
