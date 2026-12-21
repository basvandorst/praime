# Grid gallery (Dutch: Rastergalerij)

Page of 8 December 2026. Kind: static image gallery, fourteen rendered figures with captions and one measurement each. Factoring-adjacent (the second data set is a list of odd semiprimes); benign visualisation.

## What it shows

- The same input in fourteen layouts: the first 3000 odd numbers $pq$ with two distinct odd prime factors (15, 21, 33, ... to 15,689) and the 1830 odd primes to that same bound.
- Layouts: Ulam spiral, Sacks spiral, Klauber triangle, modulo rasters 6/30/210, a layered raster (every layer is the prime sequence shifted by $\ln p$), the square lattice $(b^2, a^2)$, the log axes $(\ln p, \ln q)$, a Pythagorean-pair plane, a bit raster, a gap map, a rolled horn, and a Goldbach-comet column count.

## Claims and numbers

- Every figure comes with a count: for example the five busiest prime diagonals of the Ulam spiral carry 10.2 % of the primes against 2.0 % uniform; columns with $3 \mid a$ in the comet average 10.56 against 5.69 (a factor 1.86, the Hardy-Littlewood factor); on the log axes all 3000 points lie in the strip between $\ln 15$ and $\ln 15{,}689$.

## Insights stated

- A product $pq$ has only two degrees of freedom, so every layout shows one of three things: residue classes (checkerboard, empty columns), prime density (thinning outward), or the hyperbola $a^2 - b^2 = m$ (strip, horn, spiral arm). Nothing in the images comes from anywhere else, as a night study measured on 26 field features.

## Relation to the repo

The layered-raster "shift by $\ln p$" and the field-feature study live under `../../study/semiprime/`.
