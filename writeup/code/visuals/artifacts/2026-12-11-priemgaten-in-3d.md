# Prime gaps in 3D (Dutch: Priemgaten in 3D)

Page of 11 December 2026. Kind: interactive WebGL gallery of thirty-six shapes for the prime gaps. Each gap is a block, arc, disc, step or wall coloured by size; hovering shows the numbers, clicking highlights all gaps of that size. Primes sieved to 2 million in the browser. Two cross-links lead to factoring pages, not covered here.

## Shapes and the facts in their captions

- Ulam plateaus: the gap 113 to 127 is a ridge of thirteen blocks. Sacks arcs. Gap sphere (887 to 907). Gap spring.
- "Who fills the gap?": the composites between 113 and 127 sorted by smallest prime factor: 114 to 126 even on layer 2; 117, 123 on layer 3; 115, 125 on layer 5; 119 on layer 7; $121 = 11^2$ on layer 11.
- Number cube 1 to 1000: seven gaps of 14 below 1000.
- Three gaps in a row: to 5000 the triple $(4, 2, 4)$ is most frequent (20 times), then $(2, 4, 6)$ (18); only 269 distinct triples occur; $(4, 4)$ and $(8, 8)$ never.
- Multiple steps: minimal spans 2, 6, 8, 12, 16, 20, 26, 30 for $k + 1$ primes; the quintuplets 5, 7, 11, 13, 17 and 97, 101, 103, 107, 109.
- Gaps against $\ln p$, with the Cramér line $(\ln p)^2$: largest gap to 2 million is 132 (1,357,201 to 1,357,333); the gap closest to the line is 112 at 370,261, ratio 0.68.
- The big gaps: 148,932 gaps to 2 million; 818 of at least 60; 20 of at least 100; two of 132 (after 1,357,201 and 1,561,919).
- Gap race: 6 first leads at 389 and permanently from 563; to 2 million the counts are 24,531 for 6, 15,141 for 12, 14,871 for 2, 14,741 for 4. Odlyzko, Rubinstein and Wolf (1999): 30 overtakes 6 around $1.7 \times 10^{35}$.
- Spiral staircase: steps per round of 60 numbers fall from 17 to 10 between 340 and 400. Six lanes. Gap tower. Gap walk (turn left after $6k + 1$, up after $6k - 1$). Frog jump.
- Gap after gap: $(2, 2)$ only at 3, 5, 7; $(4, 4)$ never; only multiples of 3 can repeat; $(4, 6)$ and $(6, 4)$ are the tallest bars to 10,000.
- Gap stacks: to 5000, 162 gaps of 6 against 126 of 2. Gap crown: to 600 the highest is 523 to 541 (18), then three of 14 at 113, 293, 317. Gap forest: the records to 20,000 end with 52 from 19,609 to 19,661.
- Differences of differences: Gilbreath's conjecture (1958), checked by Odlyzko (1993) to $3.4 \times 10^{11}$ primes. Hundred field.

## Insights stated

- Everything about consecutive gaps that is forbidden (equal gaps not divisible by 3, the pair $(4, 4)$) comes from arithmetic mod 3; everything that is merely rare comes from the singular series.
- The jump champion changes so late ($10^{35}$) that no picture can show it; the pictures show the regime where 6 wins.

## Relation to the repo

Record-gap data agree with `../priemgaten/` (the 2D gallery) and with the gap facts in `../../../../FACTS.md`.
