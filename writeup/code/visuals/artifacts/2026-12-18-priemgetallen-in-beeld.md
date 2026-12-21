# Primes in pictures (Dutch: Priemgetallen in beeld)

Page of 18 December 2026. Kind: interactive explainer (poster style) of four findings of the 16-18 December session, with the primes sieved live in the browser.

## What it shows

A number line to 120 with an arc for each gap (red: gap 2, blue: gap at least 6); a 4 x 4 table of last-digit transitions between consecutive primes, switchable from $10^3$ to $5 \cdot 10^6$; a heat map of consecutive gap pairs $(g_1, g_2)$ for even gaps 2-20; bar charts of weighted counts in 60 windows; a square of all $(n, m)$ with three marked lines for the pair-correlation excess, with a slider for the distance $h$.

## Data and computation

Sieve to $N = 5 \cdot 10^6$ (plus 1000). Last-digit table: fraction of transitions digit $a \to b$ among consecutive primes up to the chosen limit, coloured by $(p - 0.25)/0.12$. Gap heat map: ratio of the count of $(g_1, g_2)$ to the product of the marginal gap frequencies (independence model); the headline figure is the frequency of equal consecutive gaps divided by $\sum_g f(g)^2$. Window variance: $\frac{1}{Nh}\sum_n (\psi(n+h) - \psi(n) - h)^2$ with the von Mangoldt weights, against the random value $\log N - 1$ and the formula $\log(N/h) - 2.4151$. Square: the three lines are $m = n$ and $m = n \pm h$ inside the unit square; the side lines have relative length $(1 - 2t)/(1 - t)$ with $t = h/x$, and vanish for $t > 1/2$.

## Claims and numbers

- Same last digit at $10^{19}$: measured 21.309 %, the page's formula 21.311 %, the published formula (Lemke Oliver-Soundararajan 2016) 21.565 %, chance 25 % (own result, blind test X21). Up to $10^6$: 16 % to the same digit 1, 33 % to 7.
- Gap correlation at $1.5 \cdot 10^{19}$: measured $-0.012233$, the page's formula $-0.012200$, a "simple formula" $-0.003523$ (own, blind test X30, three windows from $2 \cdot 10^{17}$, eight rules passed).
- Window variance: windows of 100 below $10^7$ hold 6.2 primes on average, variance 3.9 (random 6.2); constant measured 2.4078 in six windows to $10^{12}$ vs the Goldston-Montgomery-Soundararajan value 2.4151 (0.3 % off, quick test X31; theory classical).
- Excess per quadruple: not 3 and not constant; 3.3 at small $x$ falling to 2.7; by distance 3.40, 3.10, 2.49, 1.90 (own, X29).

## Insights stated

Consecutive primes avoid repeating their last digit; after a large gap a small one follows more often than chance, and two equal gaps in a row are rare; counts in windows fluctuate less than random. The explanation of the excess by the three lines in the $(n, m)$ square (the polynomial world is a torus without boundary, so all three lines count fully and the excess is exactly 3; over the integers the side lines are cut off and the average falls below 3) is itself still a conjecture: a test of it passed 3 of 4 rules.

## Open

Why the excess depends on the distance class, and a proof of the three-line picture.

## Relation to the repo

`EXPERIMENTS.md` X21, X29, X30, X31; companion page `2026-12-18-wat-we-ontdekten.md`.
