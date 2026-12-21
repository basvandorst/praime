# The physics of primes (Dutch: De fysica van priemen)

Page of 13 December 2026. Kind: interactive explainer; everything is computed in the browser (a sieve to 400,000, a direct sum for the structure factor, a Riemann-Siegel-type evaluator for the zeros).

## What it shows

The primes treated as a point pattern: their diffraction pattern (structure factor), the exact law for the Bragg peaks, five "faces" of one hidden structure, two things that did not work, and the rigidity of the zeta zeros.

## Data and computation

- Structure factor $S(k) = \frac{1}{N}\left|\sum_{p \le X} e^{ikp}\right|^2$ for $X = 400{,}000$ ($N = 33{,}860$ primes), sampled at 900 values of $k$ in $(0, 2\pi]$, on a log scale; background measured at an irrational $k$.
- Table of $S(2\pi/q)/N$ against $1/(q-1)^2$ for $q = 2, 3, 5, 7, 11, 13$ (flagged "exact" when within 2 %).
- Zeros of $\zeta$ on the critical line up to height 170 from sign changes of the Hardy $Z$ function; number variance $\Sigma^2(L)$ of the unfolded zeros for $L = 1, \dots, 6$ against the Poisson value $L$.

## Claims and numbers

- Bragg law (page's own derivation from the Ramanujan sum): $S(2\pi a/q) = N \left(c_q(a)/\varphi(q)\right)^2$; for prime $q$, $S(2\pi/q) = N/(q-1)^2$. Peaks exist only at squarefree denominators ($\mu(q) \ne 0$). At $k = \pi$ the peak is about $10^5$ times the background.
- Five faces of the Hardy-Littlewood singular series $\prod_p (1 - \nu_p/p)/(1 - 1/p)^k$: a pair potential $V(r) = -\ln S(r)$ with infinite repulsion at odd $r$ and the deepest well at $r = 30$; rigidity 0.5-0.7 (prime counts in short intervals and twins across classes fluctuate about half as much as random, Goldbach representations 0.27); the error $\psi(x) - x$ scales as $\tau^{0.44}$ (monofractal, anti-persistent, $H \approx 0.44$ instead of $0.5$); triples and quadruples rarer than pair correlations predict (ratio 0.2-0.6, "a genuine many-body interaction"); the diffraction itself.
- Zeros: $\Sigma^2(L)$ grows logarithmically, far below Poisson (classical: Montgomery, random-matrix statistics).

## What did not work (page's own list)

A first "diffraction" built from $\sum \Lambda(n) n^{-1/2} \cos(\omega \ln n)$ gave peaks of only 0.7-3.4 times background; the right object is the structure factor of the point pattern. The conjecture "more prime coupling means more rigidity" was falsified: binary Goldbach counts are sub-Poisson (0.27) but ternary Goldbach counts are super-Poisson; a convolution amplifies the fluctuation, so rigidity is structure-specific.

## Insights stated

One hidden structure, the avoidance of the small primes, appears as a potential, as rigidity and as a Bragg spectrum; the zeros are the dual side of the same explicit formula.

## Relation to the repo

`STUDY.md` (singular series, variance), `writeup/code/study/heatflow/` and `zerogas/` (zeros as a gas), `2026-12-14-priemen-zonder-riemann.md` (same Bragg law at $X = 10^6$).
