# Sliding window (Dutch: Schuivend Venster)

Page of 5 December 2026. Kind: interactive explainer. Factoring-adjacent (it factors $N$ by the difference-of-squares method); benign, educational.

## What it shows

- A window of consecutive odd numbers whose sum is $N$: the width times the middle equals $N$, so a window that closes exactly gives a factorisation. This is the Fermat method $b^2 - a^2 = N$ seen as a sliding sum (default $N = 115$).
- Speed-ups shown: jumping the tail via $a = \sqrt{b^2 - N}$, and skipping heads using $N \bmod 4$ and $N \bmod 3$.

## Insights stated

- The method is fast only when the factors are close to $\sqrt N$; for a balanced large semiprime the window must slide across a range of size about $\sqrt N$, which is the wall.

## Relation to the repo

Part of the semiprime series; study material under `../../study/semiprime/`.
