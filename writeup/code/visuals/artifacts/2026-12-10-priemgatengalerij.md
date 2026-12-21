# Gallery of prime gaps (Dutch: Priemgatengalerij)

Page of 10 December 2026. Kind: gallery of twenty 2D canvases. Seventeen panels are computed live from the 664,579 primes to $10^7$; three use the output of an own segmented sieve in C to $10^{11}$ ($\pi(10^{11}) = 4{,}118{,}054{,}813$ checked, about two minutes).

## Panels and the facts stated

1. Jumps: 113 to 127 is the first gap of 14.
2. Chords mod 30: a prime returns to the same residue class only 27-29 % as often as chance.
3. Walk on gaps mod 8: drifts to $(-20{,}545, 473)$ after 200,000 steps because gaps $\equiv 4 \pmod 8$ outnumber gaps $\equiv 0 \pmod 8$.
4. $x - \theta(x)$ stays positive: 4,821 at $10^7$; the $\sqrt x$ prediction comes from the prime squares.
5. and 6. Transition matrix of consecutive gaps: a checkerboard mod 6; pairs summing to a multiple of 6 occur 1.6 to 3 times chance, two equal gaps of 6 only 0.82 times.
7. Last digits: a repeat in only 15.6-17.0 % of cases; after a 9 a 1 follows in 34.1 % (Lemke Oliver-Soundararajan 2016).
8. Recurrence plot: the gaps 2, 4, 8, 10 never occur twice in a row.
9. Wheel of 210 (48 columns).
10. Wallpaper of 160,000 gaps: looks like Cramér noise.
11. Histogram: 6 wins with 99,987, then 12 (65,513), 2 (58,980), 4 (58,621); the sawtooth is the singular series.
12. $g / \ln p$ against $e^{-x}$.
13. Ratio of neighbouring gaps: a comb at $\tfrac12, \tfrac13, \tfrac23$; ratio 1 in 3.3 % of cases.
14. Autocorrelation of the gap sequence: $-0.036$ at lag 1, $-0.014$ at lag 2.
15. Record gaps to $10^{11}$: the longest is 464 after 42,652,618,343; in units of $(\ln p)^2$ all records stay below 0.80, the highest being 456 after 25,056,082,087; Cramér predicts a limit 1, Granville 1.12.
16. Jump champions: 6 is the champion from 947 to about $1.7 \cdot 10^{35}$, then 30; at $10^{11}$ the share of 6 is 9.9 %, of 30 4.7 %, of 2 and 4 each 5.45 %.
17. Composition: near $10^3$ 36 % of gaps are 2 or 4; near $10^{11}$ 11 %, and 32 % are at least 30.
18. Sacks spiral coloured by gap.
19. Gaps as a sound wave.
20. Diffraction pattern of the primes in a window of $2^{20}$ from $10^6$: peaks at fractions with squarefree denominator ($\tfrac12, \tfrac13, \tfrac16, \tfrac15$), nothing at $\tfrac14$; "effectively limit-periodic" (Torquato et al. 2018).

Record gaps embedded in the page (gap, prime): (1, 2), (2, 3), (4, 7), (6, 23), (8, 89), (14, 113), (18, 523), (20, 887), (22, 1129), (34, 1327), (36, 9551), (44, 15683), (52, 19609), (72, 31397), (86, 155921), (96, 360653), (112, 370261), (114, 492113), (118, 1349533), (132, 1357201), (148, 2010733), (154, 4652353), (180, 17051707), (210, 20831323), (220, 47326693), (222, 122164747), (234, 189695659), (248, 191912783), (250, 387096133), (282, 436273009), (288, 1294268491), (292, 1453168141), (320, 2300942549), (336, 3842610773), (354, 4302407359), (382, 10726904659), (384, 20678048297), (394, 22367084959), (456, 25056082087), (464, 42652618343).

## Insights stated

- The gap sequence is nearly uncorrelated (autocorrelation a few percent) except for the mod 6 checkerboard, which is the singular series of pairs of gaps.
- The diffraction peaks at squarefree denominators only are the Bragg law of the primes; the same law is derived on the physics page of 13 December.

## Relation to the repo

Source and sieve: `../priemgaten/`.
