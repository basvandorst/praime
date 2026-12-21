# Prime avoidance game (Dutch: Priemmijden)

Page of 11 December 2026. Kind: two-player game with a built-in solver. Players alternately append a digit not used before; whoever creates a contiguous substring that is a prime (not starting with 0) loses.

## What it shows

- Options: minimal prime length 1 or 2 (with length 1 the digits 2, 3, 5, 7 lose immediately), bases 5 to 12, play against the computer or two players, who starts, hints.
- A full game-tree solver determines the winner under perfect play per base and option; the result table is generated at run time ("player 1 wins" or "player 2 wins" per base).
- Why each digit may be used once: without that rule the game never ends in base 10 (append 0, 4, 6, 8 forever), and in bases 5, 7, 11 and 13 the safe numbers grow without bound.

## Claims and numbers

- With the "each digit once" rule the game lasts at most as many moves as the base has digits, so the game tree is finite and small enough to solve exactly in the browser.

## Relation to the repo

A playful counterpart of the substring-prime tool of the same date; no code in the repo.
