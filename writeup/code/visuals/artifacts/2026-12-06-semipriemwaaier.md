# Semiprime fan (Dutch: Semipriemwaaier)

Page of 6 December 2026. Kind: static results page with figures and tables. Factoring-adjacent; benign, and it reverse-engineers how a pasted list was made.

## What it shows

- The pasted list $4^2 - 1^2, 5^2 - 2^2, 7^2 - 4^2, \ldots$ is shown to be exactly all products of two distinct odd primes from the first hundred primes, sorted ascending and cut after 1807 rows.
- The fan plot: $m = pq$ against $a$, with every point on a line $a = m/(2p) + p/2$, one per smallest prime $p$; each line touches the envelope $a = \sqrt m$ at $m = p^2$.

## Claims and numbers

- 1807 rows, 0 errors, largest $m = 21{,}949 = 47 \cdot 467$; the full set would be $\binom{99}{2} = 4851$ pairs. Below $m = 1623 = 3 \cdot 541$ no odd semiprime is missing; above it the missing ones all have a factor above 541, the hundredth prime. Rows per smallest prime: 98 for 3, 97 for 5, 96 for 7.
- Why 2 is absent: $2q$ is never a difference of two squares, since squares differ by 0, 1 or 3 mod 4, never 2.

## Insights stated

- A list that looks like a puzzle is pinned down completely: the cut bound reveals the hundredth prime as the maker's limit.

## Relation to the repo

Part of the semiprime series; study material under `../../study/semiprime/`.
