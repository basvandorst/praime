# Primes without Riemann (Dutch: Priemen zonder Riemann)

Page of 14 December 2026. Kind: technical results page with tables and two SVG charts. Thesis: most control over the prime distribution sits in the arithmetic (local plus archimedean) layer, which names no zero of $\zeta$; the page measures how far that layer reaches and where its ceiling is.

## The three layers

Local (allowed residues mod $p$: sieve, wheels, Hardy-Littlewood singular series), archimedean (density $1/\ln x$, the pole at $s = 1$), spectral (the zeros; the only layer that looks random).

## Pillar 1: the wheel predictor (measured on $[5 \cdot 10^6, 10^7]$, 316,066 primes)

| wheel $M$ | gain $M/\varphi(M)$ | kept fraction | composites caught | log-loss |
|---|---|---|---|---|
| 6 | 3.00 | 0.330 | 71.2 % | 0.162 |
| 30 | 3.75 | 0.264 | 78.3 % | 0.146 |
| 210 | 4.38 | 0.226 | 82.4 % | 0.135 |
| 2310 | 4.81 | 0.206 | 84.6 % | 0.128 |
| 30030 | 5.21 | 0.190 | 86.3 % | 0.122 |

Keep 19 % of the integers, catch 99 % of the primes; log-loss halved from 0.236. The gain grows like $e^{\gamma} \ln y$ (Mertens), so it saturates. Ceiling: 67 % of the best selection is still composite; products of primes $\ge 17$ are indistinguishable from primes for every wheel.

## Pillar 2: the correlation hierarchy (to $10^7$)

$S(H) = \prod_p (1 - w(p)/p)/(1 - 1/p)^j$ with $w(p)$ the number of forbidden residues. Pairs $(0, k)$: $\prod (r-1)/(r-2)$ over odd $r \mid k$, within 1 %. Triples $(0,2,6)$: 8543 measured, 8591 predicted (0.994); $(0,6,12)$: 17194 vs 17183 (1.001). Quadruples $(0,2,6,8)$: 899 vs 863 (1.04); $(0,6,12,18)$: 1695 vs 1726 (0.98). Inadmissible $(0,2,4)$: 1 (the triple 3, 5, 7), $S = 0$. $S_3/\prod S_2 = 0.62$ and $0.31$: the triple constant is not a product of pair constants. All classical (Hardy-Littlewood); the measurements are the page's.

## Pillar 3: large-scale order

Number variance over mean in windows of length $L$ on $[5 \cdot 10^6, 6 \cdot 10^6]$: 0.81 at $L = 10$ falling to 0.23 at $L = 10^4$, exponent $\alpha \approx 0.83 < 1$ (Poisson 1): strongly sub-Poisson, "rigid". Structure factor at $X = 10^6$ (78,498 primes): peaks at $q = 2\pi a/b$ of height about 78k ($b = 2$), 20k ($b = 3, 6$), 4.9k ($b = 5$), 2.2k ($b = 7$), 800 ($b = 11$), zero when $\mu(b) = 0$ ($b = 4, 8, 9, 12$); the law $S = N\mu(b)^2/\varphi(b)^2$ holds to 3-4 digits. Not classically hyperuniform: along generic small $q$, $S(q)$ does not go smoothly to 0, denser Bragg peaks pile up at the origin ("limit-periodic", a quasicrystal; the page cites Torquato-Zhang-Martelli 2018).

## Control in bits (closed sums over primes, from the repo's STUDY.md)

Entropy of the next gap $H = \log_2(e \ln p) - 0.76275/\ln 2$; mutual information between consecutive gaps 0.270 bit, 0.151 bit more from the gap before; about 34 gaps reveal $p \bmod 30030$ on average at $10^9$ (predictability grows like $\ln \ln k$); 0.13 bit is what two previous gaps add beyond any three-point law.

## Insights stated

The prime distribution has a pure-point part (Bragg peaks, rigidity, wheel concentration, $k$-tuple law, bits per prime), all arithmetic and parameter-free, and a diffuse part (the $O(1)$ background between the peaks, the fine fluctuation of $\pi(x) - \mathrm{li}(x)$), which alone is the spectral layer. The floor of large-prime semiprimes that no arithmetic layer sees is the same invisibility that makes factoring hard.

## Relation to the repo

`STUDY.md` (information constants), `LOGIC.md`, `writeup/code/study/notes/memory-notes-dec2026/priemen-zonder-riemann.md`.
