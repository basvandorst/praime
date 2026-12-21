# Semiprime zoom grid (Dutch: Semipriem zoomraster)

Page of 8 December 2026. Kind: interactive pan-and-zoom raster. Factoring-adjacent; benign visualisation.

## What it shows

- Column and row are two chosen quantities of a semiprime $m = a^2 - b^2 = pq$; by default the smaller factor on $x$ and the larger on $y$, so all dots sit above the diagonal. Blue: a fixed pasted list (1807 rows). Orange: all other pairs of odd primes below 1000 (13,861 dots). Zoom in and the number appears in the dot.
- Colour options: Mersenne factors (3, 7, 31, 127 as straight lines, 8191 addable as a fifth), size bands per doubling (each band a hyperbola strip $a^2 - b^2 = $ constant), or list versus added; plus an RSA view and a scale-free panel.

## Claims and numbers

- Mersenne numbers that are themselves in the field appear three times: $15 = 3 \cdot 5$ ($k=4$), $511 = 7 \cdot 73$ ($k=9$), $2047 = 23 \cdot 89$ ($k=11$); dots with two Mersenne factors (21, 93, 217, 381, 889, 3937) get the larger colour and a ring in the smaller.

## Insights stated

- The two orderings (smaller-on-$x$ or larger-on-$x$) are the same table mirrored in the diagonal; the size bands are the hyperbolas of the difference-of-squares identity.

## Relation to the repo

Part of the semiprime series; study material under `../../study/semiprime/`.
