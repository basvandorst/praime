# Primes from Positivity

Page of 26 November 2026. Kind: results page with tables, status board and 141 recorded checks. Question: if the Weil explicit formula is written with the primes left unknown, does positivity alone force the primes back?

## What it shows

The Weil form $W(g) = \widehat g(\tfrac i2) + \widehat g(-\tfrac i2) - \sum_n \frac{2\Lambda(n)}{\sqrt n}\, g(\log n) - (\text{archimedean term})$ is treated as a functional whose arithmetic part is a free positive measure. The page asks which measure makes the functional nonnegative on a test family, and reports that the answer is the prime powers with the von Mangoldt weights, under conditions the page states.

## Claims and numbers

- Search from an empty start: the first atoms the positivity constraint places are at $\log 2, \log 3, \log 5, \log 7$ (agreement with the true positions to $3.4 \cdot 10^{-12}$ at test width $\log 9$), then $\log 11$ ($9.7 \cdot 10^{-8}$ at width $\log 13.5$).
- Pinning: at width $\log 11$, shifting the atom at 2 by $10^{-38}$ already violates positivity.
- Mechanism: the pole of $\zeta$ (the two terms $\widehat g(\pm \tfrac i2)$) does the pinning; the same experiment with a Dirichlet character, which has no pole, pins nothing.
- Test family $\Xi(t)^2 B(t)$ with $B$ a polynomial of degree $4K$: the positivity defect falls from 0.075 at degree 0 to a certified bound below $2.376 \cdot 10^{-26}$ at degree 48.
- The zeros of the best polynomial of degree $4K$ land on the first $K$ prime powers (2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19), and the weights at the zeros agree with $2\Lambda(n)/\sqrt n$ to four digits.
- Trap lemma (the mechanism of Cohn and Kumar's 2009 universal optimality proof): twelve "traps" that remain valid for every degree at least 48.
- Price of an edit, under RH: removing the prime $p$ from the measure needs a conductor $p^{2/(\sqrt p + 1)}$ (1.776 for $p = 2$, peak 3.046 at $p = 13$); adding a stray atom at $x$ costs $x^{2/(\sqrt x - 1)}$ (11.85 for $x = 6$).
- Only $\zeta$ is sharp. Smallest conductor allowed by positivity against the true smallest conductor of each field type:

  | field type | true | from positivity |
  |---|---|---|
  | rational ($\zeta$) | 1 | 1.0000000 |
  | imaginary quadratic | 3 | 2.98126 |
  | real quadratic | 5 | 4.98485 |
  | cubic, one real place | 23 | 22.5953 |
  | totally real cubic | 49 | 48.1486 |

- The best polynomials stay positive at $\log 6$: $3.66, 3.51, 3.40, 3.33 \cdot 10^{-7}$ at degrees 36 to 48, falling slowly.
- Status board: proved (trap lemma; price of an edit under RH; rigidity; truncation bound $w + 194/M^2$), computer-assisted (certified defect bounds), computed (zero positions and weights), not proved (uniqueness of the measure, defect tending to 0, convergence of the zeros to all prime powers).
- Prior art named: two Zenodo preprints by Johns (October 2026) with the convex problem, sharpness and uniqueness; Connes and Consani (2021); Cohn and Kumar (2009).

## Insights stated

- Positivity of the explicit formula is a two-sided constraint: with the pole present it locates the primes one by one from the small end.
- The sharpness is a property of $\zeta$ alone; for other number fields positivity leaves a gap below the true conductor.
- Novelty is limited: the convex formulation and its sharpness were in print a month earlier (found late; see the repo note).

## Relation to the repo

Code, certificates and the note with the prior-art comparison: `../../study/bootstrap/`.
