# Truncatable primes (Dutch: Afkapbare priemen)

Page of 12 December 2026. Kind: interactive 3D tree (WebGL). Each node is a prime; a child appends one digit on the right (right-truncatable) or on the left (left-truncatable). The bulk of the page is an embedded data table of the trees.

## What it shows

- The right-truncatable tree in base 10: $7 \to 73 \to 739 \to 7393 \to \cdots \to 73939133$ (eight digits, one of the 83 right-truncatable primes). Only the digits 1, 3, 7, 9 can be appended on the right.
- The left-truncatable tree in base 10: $7 \to 37 \to 137 \to \cdots$ (4260 primes, the longest 24 digits).
- Bases 3 to 14 and beyond; among the bases shown, base 14 has the longest right-appending chain on the page, 17 digits.
- Filters: minimal length of the end node, dead ends shown in red, colour by appended digit.

## Claims and numbers

- Right-truncatable primes form a finite tree because the last digit must be 1, 3, 7 or 9 and the density of primes falls; left-truncatable primes form a larger but still finite tree (no zero digit allowed).
- The counts 83 and 4260 and the 24-digit maximum 357686312646216567629137 are the classical values (the page's own enumeration agrees).

## Relation to the repo

Same material as the "truncatable primes" item in the highlights page of 9 December. The repo's truncatable-prime puzzles are under `../../../`.
