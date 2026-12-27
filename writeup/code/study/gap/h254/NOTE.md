# h254 — idea 31, the statement of point 50

Fork h254, 27 Dec 2026, 12:24–13:05 UTC. Registration `PREDICTION.txt`
(sha256 in `REGISTERED.sha256`, re-hashed after a dated addendum at 12:50);
verdict hashed in `VERDICT_BEFORE_HELDOUT.txt` before the held-out P7 run.
Scripts `arith.py` (P1–P7), `pieces.py` (P8–P9), `spot.py`; data `arith.json`,
`heldout.json`, `pieces.json`. Literature is **recall**: `references/` holds
only Bourgain–Watt and Li–Yang, and *not* Li's computational paper (section 291).

## 1. Task

Idea 31: *if degree-$d$ polynomial floor sums over intervals cost
poly$(d,\log N)$ and the near-divisor exceptions of each piece can be located in
poly$(d,\log N)$, then the window parity, $D(Y)\bmod 4$ and $\pi(x)$ itself cost
$Y^{o(1)}$*, with idea 24 as the converse. The idea says the reduction should be
written with proofs. Section 298 is that write-up; this note records the
derivations, the measurements and what went wrong.

## 2. What changed in the writing

Three clauses of the idea do not survive being made precise.

1. **Uniformity in $d$.** The reduction returns $Y^{1/(d+2)}$, so it is
   polylog only if $d$ grows: $d+2 = \ln Y/\ln\ln Y$ gives exactly
   $Y^{1/(d+2)} = \ln Y$. The idea's "poly$(d,\log N)$" is consistent but the
   growth requirement is the whole content and is unstated.
2. **$\pi(x)$ does not follow.** The hyperbola identity delivers $D(Y)$ as an
   unweighted interval floor sum. Every route onward to $\pi$ uses $\mu$- or
   $\Lambda$-weighted floor sums, or floor sums over prime-indexed sets
   (Meissel–Lehmer). Hypothesis (H1) covers none of these.
3. **The locator must choose the polynomial.** "Locate the exceptions" is not
   enough: the piece length depends on which degree-$d$ polynomial is used, and
   the Taylor polynomial is strictly worse than the optimum (item 5 below).

## 3. The hypotheses and the reduction

(H1), (H2) and Theorem R are stated and proved in section 298, items 1–2. The
cost accounting:

| stage | cost |
|---|---|
| hyperbola identity | $O(1)$ |
| direct below $z = \lceil Y^{1/(d+2)}\rceil$ | $z\cdot\mathrm{polylog} = \mathrm{polylog}$ |
| piece walk above $z$ | (number of pieces) $\times$ poly$(d,\log Y)$ |
| number of pieces | $\ge Y^{1/(d+2)}/(W_d+1)$ (section 261, proved); $O(Y^{1/(d+2)}\log Y)$ (item 5 + section 261's attainability) |

At $d+2 = \lceil\ln Y/\ln\ln Y\rceil$ the piece count is $O(\log^2 Y)$, so the
total is polylog. Measured balance (`arith.json`), all P4/P5 true:

| $\log_{10}Y$ | $d+2$ | $Y^{1/(d+2)}$ | $(\ln Y)^{1.05}$ | pieces $(d{+}1)Y^{1/(d+2)}$ | $(\ln Y)^3$ |
|---|---|---|---|---|---|
| 8 | 7 | 13.89 | 21.31 | 83.4 | 6250 |
| 12 | 9 | 21.54 | 32.62 | 172.4 | 21096 |
| 20 | 13 | 34.55 | 55.77 | 414.6 | 97665 |
| 30 | 17 | 58.17 | 85.37 | 930.7 | 329618 |
| 50 (held out) | 25 | 100.00 | 145.96 | 2400.0 | 1526009 |
| 100 (held out) | 43 | 211.63 | 302.22 | 8888.5 | 12208072 |

## 4. The weighted-sum obstruction to $\pi$

Exact-integer checks (`arith.py`): $\sum_{n\le x}\mu(n)\lfloor x/n\rfloor = 1$
for every $x \le 3000$, 0 failures; $\sum_{p^k\le x}\lfloor x/p^k\rfloor\log p$
against $\log\lfloor x\rfloor!$ for every $x \le 400$, max deviation
$2.27\cdot10^{-13}$. These exhibit the weights that (H1) does not supply. This
is the one place where the reduction's target list has to be cut, and it is cut
exactly where section 294 said the information sits: $d$ sees only the exponent
multiset, while $\mu$ and $\Lambda$ see the primes.

## 5. The Taylor-only piece length (addendum P8/P9)

Derivation: the degree-$d$ Taylor error at distance $t$ from $x_0$ is
$\asymp (t/\ell_d)^{d+1}$ with $\ell_d = (x_0^{d+2}/Y)^{1/(d+1)}$; a floor
mismatch needs $\{Y/t\}$ below the error, and the expected number of mismatches
up to $T$ is $\asymp T^{d+2}/((d+2)\ell_d^{d+1})$. Setting that to 1,

$$L_{\rm T} \asymp \ell_d^{(d+1)/(d+2)} = \Big(\frac{x_0^{d+2}}{Y}\Big)^{1/(d+2)} = x_0\,Y^{-1/(d+2)} .$$

Measured in exact rationals, 40 random $x_0 \in [Y^{0.40}, \sqrt Y]$ per cell:

| $Y$ | $d$ | median $L_{\rm T}/(x_0Y^{-1/(d+2)})$ | range | median $L_{\rm T}/\ell_d$ |
|---|---|---|---|---|
| $10^8$ | 2 | 1.397 | 0.30–1.81 | 0.385 |
| $10^8$ | 3 | 1.131 | 0.05–1.88 | 0.361 |
| $10^{10}$ | 2 | 1.278 | 0.64–2.01 | 0.236 |
| $10^{10}$ | 3 | 1.198 | 0.17–1.70 | 0.252 |

So the law holds to within a factor $1.1$–$1.4$ on the median, and Taylor
reaches only $24$–$39$ % of $\ell_d$, which the optimal polynomial attains
($1.41$–$1.98$, section 261). Consequence: $\int_z^A\mathrm{d}x/L_{\rm T} =
Y^{1/(d+2)}\ln(A/z)$ — one extra logarithm for the Taylor variant.

## 6. Clause results

| clause | content | result |
|---|---|---|
| P1 | hyperbola identity, $Y\le3000$ | 0 failures |
| P2 | Mertens identity, $x\le3000$ | 0 failures |
| P3 | von Mangoldt identity, $x\le400$ | max dev $2.3\cdot10^{-13}$ |
| P4 | $Y^{1/(d+2)} \le (\ln Y)^{1.05}$ at six scales | held |
| P5 | pieces $\le (\ln Y)^3$ at six scales | held |
| **P6** | $Y^{1/4} > (\ln Y)^3$ for $Y\ge10^8$ | **FAILED at $10^8,10^{10},10^{12},10^{16}$** |
| P7 (held out) | P4, P5 at $10^{50}, 10^{100}$ | held |
| P8 | Taylor law within $[0.3,3.0]$ | held, 4/4 cells |
| P9 | Taylor worse than optimal | held, 4/4 cells |

**P6 in full.** I registered it as a sanity clause for "bounded degree is not
enough". It is false at every scale this project computes at: $Y^{1/4}$ first
exceeds $(\ln Y)^3$ only at $Y \approx 10^{20}$ (`spot.py`); against $(\ln Y)^1$
the crossover is $10^4$. The asymptotic claim stands — $Y^{1/4}/(\log Y)^c \to
\infty$ for every $c$ — but the *finite-scale* gloss I registered was wrong, and
any practical reading of point 50 must name the polylog exponent. No conclusion
depends on it.

## 7. Spot check of the hardness link

Item 5 of the section leans on section 285, so it was re-checked here
independently: for every prime $q \equiv 3 \bmod 4$ with $7 \le q < 1200$,
$\sum_{t<q}\lfloor t^2/q\rfloor = h(-q) - (q-1)/2 + (q-1)(2q-1)/6$ with $h(-q)$
from counting reduced binary quadratic forms — **0 failures**.

## 8. Owed

1. The piece-count **upper** bound rests on section 261's measured attainability
   of $L \asymp \ell_d$ plus item 5's law; only the lower bound is proved.
2. Item 5's law is an expected-count heuristic confirmed at two scales and two
   degrees, not a theorem.
3. (H1$'$) — weighted floor sums — is named, not analysed. Whether it is
   strictly harder than (H1) is open and is now the gate on $\pi(x)$.
4. Items 1–8 concern the piecewise-polynomial architecture only. Methods outside
   it (factoring plus Voronoi summation) are untouched, as section 261 notes.
