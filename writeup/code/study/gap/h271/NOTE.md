# h271 — Li 2609.29949 read verbatim, priced against point 50

Registered 16:26 UTC 27 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`); verdict hashed before
the four held-out rational checks (`VERDICT_BEFORE_HELDOUT.txt`). Section written as
`SECTION.md` = section 315 of `notes/GAP_25DEC.md`. Computation: `ladder.py` -> `ladder.json`,
exact `Fraction` throughout, no floats except for display.

## Task

Read Li's Section 5, Lemma 9 and the table construction verbatim — nobody had read the proof,
the paper having entered `references/` only an hour before (section 313) — and price its
architecture against section 298's status line for point 50.

## Source handling

`references/Li_2609.29949.txt` is hyphenated across line breaks and uses ligatures, so plain
multi-word greps fail. Flattened once into the scratchpad:

    t = open(...).read().replace('-\n','').replace('\n',' ')   # then collapse whitespace,
                                                               # normalise U+FB00..U+FB04

34648 characters. Every quotation in `SECTION.md` was taken from that flattened text and is
marked verbatim; nothing is attributed to the paper that I did not locate in it. "Hiary": 0
occurrences. The paper is Darren Li (single author, Qiuzhen College, Tsinghua), v1 24 Sep 2026,
dated 28 September 2026 on the title page.

## What the proof actually does

1. Smooth the sharp count with a Gevrey-2 bump of width `H` in square-root coordinates
   `u(t) = (sqrt(N) + Lt)^2`, `L = H/(4 sqrt N)`, chosen so the Voronoi phase `4 pi sqrt(mu)`
   is **linear in t**.
2. Voronoi-summate, drop the `K1` terms (`<= N^-10`) and the Hankel remainder (`O(N^-1/4)`),
   truncate the oscillatory series at `M = O~(N/H^2)`.
3. Hyperbola-split the dual sum into rows `a <= b <= M/a`, cut each row into blocks of length
   `K`, and split each block's phase into an **integer** polynomial of degree `R` plus a
   remainder absorbed into the weight.
4. The integer part's contribution is a **moment** depending on `q_j` only mod `K^j`, so all
   blocks of equal length share one table of `K^(R(R+1)/2)` keys.
5. Correct the smoothing: `D(N) - S = sum_{|n-N| <= H} d(n)(1_{n<=N} - v(n))`, which needs the
   divisor counts of the `O(H)` integers **centred on** `N`; that is the only randomised step
   (Lenstra-Pomerance).

## The three quantitative results

**(i) The table exponent is triangular in the degree**, `T_R = R(R+1)/2`, verbatim from the
paper. The refinement to `K^9` saves exactly one power of `K` in the **top** coordinate, because
the fourth Taylor coefficient `-(5/64) sqrt(N) a B^(-7/2)` is small when `aB` is large.

**(ii) The identity.** Lemma 9's general-`R` consequence `h >= (R+3)/(4R+6)` equals section 276's
"total at C = 1/2" row **at all nine entries**, limit `1/4` included. Our closed form:
`(d+3)/(4d+6)`. Our derivation is primal (piece length against output size); his is dual
(curvature of the Voronoi phase). Same constraint, as Theorem D (303) and the fixed-point finding
of 310 predict. His optimum `R = 4` is our "first feasible degree, slack 1/22"; his `R = 3`
failure at exactly `1/3` is our "exact knife-edge".

**(iii) Degree growth restores the 1/3 wall.** Balancing the table against the block cap gives
`h = T_R/(3T_R + 1)`, which reproduces his own unrestricted `10/31` at `R = 4` and **increases**
to `1/3` as `R -> inf`. With curvature decreasing to `1/4` and the table increasing to `1/3`, the
two cross between `R = 3` and `R = 4`, so `R = 4` is the unique integer optimum
(`10/31 = 0.322581` vs `15/46 = 0.326087` at `R = 5`). At his operating point `K = N^(1/28)` the
table `N^(T_R/28)` passes the band `N^(1/3)` at `R = 4` and reaches `N^1` at exactly `R = 7`
(that row is a ledger at fixed `K`, not a theorem).

## Point 50

Section 298 wants (H1)/(H2) uniform to degree `~ lnY/lnlnY`. Li caps at 4, by a **different**
mechanism from ours: we charge for each piece's output, he charges for a shared table whose key
space is `K^(R(R+1)/2)`. Two independent caps are worse for point 50 than either alone. And he
evaluates no exact `sum floor(P(t))` with `deg P >= 2` anywhere, so (H1)/(H2) are untouched —
neither supplied nor refuted.

## No floor of ours is contradicted

`7/22 < 9/28 < 1/3` in exact rationals (0.318182 < 0.321429 < 0.333333): his algorithm lands
exactly in the window our table predicts for a degree-4 method. ND3 and section 288's
`Theta(sqrt l)` are model-internal (and `Y^(1/4) < Y^(9/28)` anyway); the per-piece output floor
is about pieces, of which he has none in the primal — "dropping the hyperbola in favor of summing
the divisor sequence directly".

## Amendments owed (I edited none of these files)

- 291: "adjacent to `y`" -> "centred on `y`"; strengthens its own minimum-distance-0 finding.
- 305: "we have not verified it" is now verified, AI disclosure included.
- 285 item 7, repeated in 286/288/290: the "`references/` holds only Bourgain-Watt and Li-Yang"
  clause is false in both halves (also reported by 313).
- 142: not superseded. Li cites the same Alcantara et al. and Balog-Barany results for an
  explicitly suggestive claim. One constant to reconcile, out of scope: his Balog-Barany strip is
  `N <= xy <= N + 2N^(1/3)`, the project's band is `1.31 Y^(1/3)` wide.

## Clauses

All held except **P2a**, which failed and the failure is mine: I registered the curvature
restriction as `NaK^(R+6)/B^(R+5)`, correct at `R = 4` only, where the truth is
`K^(2R+2) <~ B^(2R+1)/(Na)`. My guess coincided with the truth at exactly the degree whose
numbers my brief had quoted — the characteristic way to be wrong from an anchor. P2a's mechanism
half (block count kills `R = 3`, not table size) is confirmed by Li's own sentence.

**Owed:** Lemma 10's construction cost, Theorem 8's approximation bound, and Sections 3 and 6
were not read line by line. Item (iii)'s generalisation of the table balance beyond `R = 4` is my
extension of his `R = 4` argument, validated only by reproducing his `10/31`; a referee should
check that Bluestein stays essentially linear in the table size at higher `R`.
