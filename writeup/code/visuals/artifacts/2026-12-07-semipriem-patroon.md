# The semiprime field (Dutch: Semipriem patroon)

Page of 7 December 2026. Kind: static image report with figures and tables. Factoring-adjacent; benign visualisation.

## What it shows

- The raster $x = a$, $y = b$ with a dot where $a^2 - b^2 = pq$ for odd primes $p < q < 1000$ (13,861 dots), plus zooms on edge cases.
- The field is the prime-by-prime lattice turned 45 degrees: each dot is the crossing of a rising line $a - b = p$ and a falling line $a + b = q$, both on primes.

## Claims and numbers

- Three rules, each checked on all 13,861 dots: $a + b$ odd (checkerboard, since $a+b = q$); exactly one of $a, b$ a multiple of 3 (else $a \pm b$ divisible by 3; 166 exceptions are exactly the line $p = 3$); $a \not\equiv \pm b \pmod 5$ (166 exceptions have 5 as a factor). Together these leave 46 % of allowed cells filled; the rest is cleared by 7, 11, 13, the same sieve thinning out.
- Diamonds of four dots (33, 39, 55, 65) are a twin prime times a twin prime; the field holds 594. Columns count Goldbach splittings of $2a$, with the factor-2 band at multiples of 3 (averages 26.6 against 13.6). The widest empty diagonal bands are the largest prime gaps below 1000 (887 to 907, 523 to 541).

## Insights stated

- There is no hidden structure: the pattern is the prime distribution seen twice, once along $a - b$ and once along $a + b$. The curved horn of the ordered path is the hyperbola $a^2 - b^2 = m$.

## Relation to the repo

Part of the semiprime series; study material under `../../study/semiprime/`.
