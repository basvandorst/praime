# Primes with a label (Dutch: Priemgetallen met een etiket)

Page of 25 November 2026. Kind: short results page with a walk figure and a status list. Each prime gets the label "number of roots of $x^3 - x - 1$ modulo $p$" (0, 1 or 3; only $p = 23$ gives 2).

## What it shows

- Shares of the labels over the 1,857,858 primes to 30 million: 16.7 % with no root, 50.0 % with one, 33.3 % with three (the Chebotarev shares $\tfrac16, \tfrac12, \tfrac13$ for $S_3$).
- A walk: the direction is taken from $\sqrt p$, the step is forward for three roots, backward for none, none for one root. The distance from the origin grows like $0.80\, x^{3/4}$ in a fixed direction; measured 0.80, 0.88, 0.80, 0.81, 0.79 at $x = 10^4, 10^5, 10^6, 10^7, 3 \cdot 10^7$.

## Claims and numbers

- Proved: an exact formula linking the walk to the zeros of the Artin $L$-function of the cubic field (discriminant $-23$), whose two-dimensional representation gives the label through its character.
- Pre-registered test on the primes between 30 million and 1 billion: $1.017 \pm 0.027$ of the prediction; for 15 labels (other cubics) together $1.003 \pm 0.006$.
- Not proved: that the growth continues forever (a conjecture equivalent to a statement about the zeros).

## Insights stated

- The $x^{3/4}$ growth is the archimedean weight $\sqrt p$ in the direction choice integrated against the Chebotarev density; a label from a Galois representation produces a walk whose drift is an $L$-function main term.

## Relation to the repo

Companion of the graph-paper page of the same day; the pre-registered runs are in `../../study/`.
