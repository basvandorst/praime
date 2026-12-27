# h248 — idea 23: Li's factoring trick ported to the window parity

Fork note, 27 Dec 2026, 12:03–12:30 UTC. Verdict fixed before the held-out run
(`VERDICT_BEFORE_HELDOUT.txt`); predictions in `PREDICTION.txt`, hashes in `REGISTERED.sha256`.

## 0. Provenance — the paper is NOT in references/

My brief said `references/` holds Li's paper and told me to read rather than recall it. It does
not. `references/LiYang_2308.14859.{pdf,txt}` is Li and Yang, *An improvement on Gauss's Circle
Problem and Dirichlet's Divisor Problem* (arXiv 2308.14859v2, 14 Sep 2023) — an analytic paper
bounding $\Delta(X)$ by the Bombieri–Iwaniec method. The string `9/28` does not occur in it, and
it contains no computational algorithm for $D(N)$. Li's computational paper (arXiv 2609.29949) is
not in `references/`, and `references/web/` has no copy.

**Therefore every statement about Li's algorithm below is RECALL**, taken from sections 142 and
184 of `GAP_25DEC.md`, which record an earlier fetch of its abstract and HTML. I verified none of
it against primary text. What I *did* verify independently is everything downstream: the geometry
of which integers get factored, the distances, and the exponent arithmetic.

Recalled statement assumed: $D(N)$ exactly, Las Vegas, expected time **and space** $N^{9/28+o(1)}$;
smoothing of width $H = N^{9/28}$; recovery via $D(N) - S = \sum_{|n-N|\le H} d(n)(\mathbf 1_{n\le N} - v(n))$,
needing $d(n)$ for the $O(H)$ integers of the transition.

## 1. The port, concretely

The locator reads $\pi(y) \bmod 2$ from $D(y) \bmod 4$ at query points $y$, bisecting the window
$(p, p+G]$ for the first prime. Li's identity determines $D$ **only at the foot of the weight**, so
each query factors every integer of one interval of length $H$ adjacent to $y$: either
$[y-H, y)$ (transition below) or $(y, y+H]$ (transition above). Queries per gap: $\lceil\log_2 G\rceil$,
measured 1–5. Cost per query $p^{9/28+o(1)}$, total $p^{9/28+o(1)}$.

## 2. Distance audit (`mine.py`, `union.py`; 5 primes per scale, exact integers)

Union over a whole bisection:

| $Y$ | $H$ | placement (i) min $\mid N-p\mid$ | $p$ factored | cands factored | placement (ii) min | cands factored |
|---|---|---|---|---|---|---|
| $10^8$ | 372 | **0** (5/5) | yes | 0.80–0.93 | $\lceil G/2\rceil$ = 6–16 | **exactly 0.500** |
| $10^{10}$ | 1637 | **0** (5/5) | yes | 0.75–0.96 | 5–27 | **exactly 0.500** |
| $10^{12}$ | 7196 | **0** (5/5) | yes | 0.91–0.96 | 2–26 | **exactly 0.500** |
| $10^{14}$ (held out) | 31622 | **0** (5/5) | yes | 0.93–0.97 | 2–30 | **exactly 0.500** |

Idea 23 says the factored integers sit "at distance up to $Y^{9/28}$ from $p$, far outside any gap
bound". *Up to*, yes; **the minimum is 0** — $p$ itself is factored at every scale and every prime.
The $0.500$ in placement (ii) is exact because the union of $(y, y+H]$ over the bisection is
$(y_{\min}, y_{\min}+H]$ with $y_{\min}$ the midpoint of the window.

Scale separation, as measured, is weaker than the idea's rhetoric: $H/G$ = 12–186 at $10^8$
(median ≈ 20), not $10^2$–$10^5$; and $H/\log^2 p$ = **1.10**, 3.09, 9.43, 30.4 at $10^8$–$10^{14}$,
reaching 355 only at $10^{18}$. At $10^8$ the factored window is barely longer than the gap bound.

## 3. Lemma (no safe placement) — proved

*Any smoothing evaluation of $D(y)$ factors every integer of an interval of length $H$ adjacent to
$y$. If the query distinguishes candidates then $y \in (p, p+G]$, and since $G < H$:*
*(i) $[y-H, y) \ni p$, because $y - p \le G < H$; (ii) $(y, y+H]$ contains every candidate above
$y$, because $p+G-y \le G < H$. Conversely, a factored interval disjoint from $[p, p+G]$ forces
$y > p+H+G$, which resolves the next prime only to within an interval of length $> H \gg G$.*

**Every informative query is non-compliant, and every compliant query is uninformative.** Under the
project's own gap bound $G \ll \log^2 p$ the smallest compliant query — "is there a prime in
$(p, p+H+G+1]$?" — has a known answer, so it is vacuous; unconditionally it cannot be *proved*
vacuous (since $H = p^{0.321} < p^{0.525}$, below Baker–Harman–Pintz) but still cannot locate the
prime. Either way it cannot determine the gap. Confirmed by measurement: $G \le 58 < 372 \le H$
at every scale and prime tested.

This makes the rule question **not** "may we factor far from $p$" — no such placement exists — but
"may we factor the candidates themselves".

## 4. What the permission would entail (one line, and it is decisive for the *intent*)

$d(n) = 2$ if and only if $n$ is prime. In placement (ii) at the first query $y = p+1$ the factored
set is $(p+1, p+1+H] \supseteq \{p+2, \dots, p+G\}$, and $p+1$ is even; so **the factored data
alone names the next prime**, with none of the count machinery used. Permitting the factoring
therefore permits a complete solution of the gap problem as a *sub-step* of the method. I state
this as a fact about what is being asked, not as a decision — the decision is Bas's (idea 48).

## 5. Point 49 end-to-end, granting such a rule

$O(\log G)$ queries (1–5 measured) at $p^{9/28+o(1)}$, and **Corollary G does not add on top**: it
prices the hull-walk count that Li replaces, not an extra term. So the total is $p^{9/28+o(1)}$ and
$9/28 < 1/3$: point 49 follows **arithmetically**. But

$$\tfrac13 - \tfrac{9}{28} = \tfrac1{84},$$

so the entire gain over $Y^{1/3}$ is a factor $Y^{1/84}$ = **1.245** at $10^8$, 1.389 at $10^{12}$,
1.638 at $10^{18}$, reaching 10 only near $10^{100}$. Both exponents carry $o(1)$ terms (Li's
includes Lenstra–Pomerance expected factoring), which swamp 1.19 % of exponent at every feasible
scale. Granting everything, 49 would be a theorem **in the exponent and no improvement in practice**.

## 6. Clause outcomes — 3 of 7 failed

* **P1 held** (min distance 0, $p$ factored, 5/5 at four scales including held-out).
* **P2 held** ($\lceil G/2\rceil \le G$; 2 at the first query).
* **P3 failed, both clauses.** My registered $H$ values (238, 1151, 5559) were an arithmetic slip
  of mine; the true values are 372, 1637, 7196 ($10^{9\cdot8/28} = 372.7$). And $H/G \in [10^2,10^5]$
  at $10^8$ is false: 12–186. The growth clause held.
* **P4 failed.** I registered candidate fraction 1.000 in both placements; the truth is 0.75–0.97
  in (i) and exactly 0.500 in (ii), and **0.000 when $G = 2$** (one query, no candidate above $p$
  inside $[y-H,y)$ — though $p$ itself is still factored, so the distance-0 violation stands).
  The verdict rests on P1, not on P4.
* **P5 held** — proved as the Lemma.
* **P6 held** on exponents; the $1/84$ margin quantification was not registered and is new.
* **P7 (held out) held** except the 0.75–1.00 candidate-fraction clause, which fails at $G=2$ as in
  the main run.

## 7. Relation to section 184, and what is new here

Section 184 already derived the placement argument and concluded that under the rule Li's method
does not lower the locator's $Y^{1/3}$. This section does not overturn it; it (a) **measures** it,
including the *minimum* distance, which is the quantity the refined rule turns on and which 184 did
not give; (b) states the informative/compliant dichotomy as a lemma with a proof; (c) quantifies the
prize as $Y^{1/84} < 1.5$ at feasible scales; (d) records that Li's paper is not in `references/`,
so sections 142, 184 and this one all rest on recall.

**Owed:** the $o(1)$ in Li's exponent is not bounded anywhere in our notes, so the claim that it
swamps $1/84$ is an inference from the shape of the algorithm (Voronoi blocks, Lenstra–Pomerance),
not a computation.
