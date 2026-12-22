# The cost of the hull walk per vertex: $O(\log Z)$, proved (22 Dec 2026, evening)

[PROOF_512.md](PROOF_512.md) proved the exponent $5/12$ for $G(Z)$ (and $\pi(x) \bmod 2$) up to one assumption: that the Stern–Brocot refinement of `hull.py` costs $O(1)$ per hull vertex on average. That walk pushes the feasible side of the refinement one mediant at a time, so no bound per vertex was available. [hull2.py](hull2.py) is the same walk with both sides of the refinement found by exponential-plus-binary search and the stack stored as runs. It returns the same count as `hull.py` on every test (600 random curves and ranges against the direct sum; $G(Z)$ for $Z = 10^8, 10^{10}, 10^{12}, 3\cdot 10^{13}$ identical), and for it the per-vertex cost is a theorem.

## Setting

$f$ convex and decreasing on $[x_{lo}, x_{hi}]$; the *outside* points are the lattice points $(x, y)$ with $y > f(x)$, the lattice points of the epigraph $\mathcal E$ of $f$, a convex region. The walk stands at a vertex $P = (x, \lfloor f(x)\rfloor + 1)$ and looks for the next hull edge leftwards: the primitive direction $d^{\ast} = (d_x, d_y)$, $d_x \ge 1$, with $P + d^{\ast}$ outside and of least slope $d_y/d_x$ among such directions (ties: shortest). A direction $d$ is *feasible* when $P + d$ is outside. The walk keeps an infeasible direction `lo`, a feasible one `hi` with $\det(\mathrm{lo}, \mathrm{hi}) = 1$ (Stern–Brocot neighbours), and the chain of feasible ancestors of `hi` on a stack. A *test* is one evaluation of `inside` or `steeper`, $O(1)$ arithmetic operations on integers of $O(\log Z)$ bits.

**Lemma 1 (lines).** For any lattice point $Q$ and direction $v$, the set $\{k \in \mathbb Z_{\ge 0} : Q + kv \in \mathcal E\}$ is an interval. *Proof.* $\mathcal E$ is convex, so its intersection with the line $Q + tv$ is an interval in $t$. $\square$

Hence each of the three searches of `hull2.py` is a search over a predicate that is a prefix of $\{1, 2, \dots\}$ or an interval:

- *feasible run*: $\mathrm{hi} + k\,\mathrm{lo}$, $k \ge 0$, points on the line through $P + \mathrm{hi} \in \mathcal E$ in direction `lo`; the feasible $k$ form an interval containing $0$, so a prefix $\{0, \dots, K\}$;
- *pop phase*: the run $\mathrm{base} + k\,\mathrm{step}$ at the new vertex: by Lemma 1 the feasible $k$ form an interval; the bisection returns a $k$ with element $k$ feasible and element $k + 1$ infeasible, or none; in both cases the new `lo` is infeasible and flatter than the new `hi`, which is all the refinement needs (if the interval does not touch the top of the run, the discarded feasible ancestors are rediscovered by the refinement; this costs time, bounded below, never correctness);
- *infeasible run*: $\mathrm{lo} + k\,\mathrm{hi}$ with the predicate `ok` of `hull.py` (inside, and the ray never re-enters); this is the search `hull.py` already performs by bisection, unchanged.

## Theorem

Let $V$ be the number of edges the walk takes (vertices visited) and $F$ the number of unit flat steps. Then `hull2.hull_count` performs
$$O\big((V + F + 1)\log Z\big)$$
tests, where $Z$ bounds the coordinates ($x_{hi}$ and $\max f$).

*Proof.* Charge the tests of one loop pass (one vertex) as follows.

1. *Flat test.* One test.
2. *Pop phase.* A run that is popped entirely costs $O(\log K) \le O(\log Z)$ tests and is charged to the push that created it (each run is pushed once and popped at most once). At most one run is truncated instead of popped, at $O(\log Z)$ tests, charged to the vertex.
3. *Refinement.* Write the sought edge as $d^{\ast} = a\,\mathrm{lo} + b\,\mathrm{hi}$ with the pair $(\mathrm{lo}, \mathrm{hi})$ in force after the pop phase; since $\det = 1$ every lattice direction in the cone is such a combination with $a, b \ge 0$, and $a + b \le d_x + d_y \le 2Z$. The refinement alternates feasible runs (`hi` $\leftarrow$ `hi` $+ K\,$`lo`) and infeasible runs (`lo` $\leftarrow$ `lo` $+ A\,$`hi`), because after a maximal feasible run the next mediant is infeasible and after a maximal infeasible run the next mediant is feasible or the loop stops. Each run is one partial quotient of the continued fraction of $b/a$ in the Stern–Brocot tree below the node $(\mathrm{lo}, \mathrm{hi})$: the sequence of pairs is the path from that node to $d^{\ast}$ (the last run may stop early at the `steeper` or range test, which only shortens the path). With partial quotients $q_1, \dots, q_m$ one has $m \le 2\log_2(a + b) + 2$ (the denominators of the convergents at least double every two steps) and $\prod q_i \le a + b$. An exponential-plus-binary search for a run of length $q$ costs $O(\log q + 1)$ tests, so the refinement costs $O\big(\sum_i (\log q_i + 1)\big) = O(\log(a + b) + m) = O(\log Z)$ tests.
4. *Edge.* $O(1)$.

Summing over the $V$ vertices and the $F$ flat steps, and adding the pushes charged in step 2 (each push happens inside a refinement already counted), gives the bound. The stack holds one run per partial quotient of the current edge's ancestry, $O(\log Z)$ entries, so the space is $O(\log Z)$ words. $\square$

## Consequence for PROOF_512.md

The assumption of [PROOF_512.md](PROOF_512.md) ("the amortised $O(1)$ overhead per vertex") is replaced by this theorem at the price of one factor $\log Z$. Together with the vertex count of [PROOF_H.md](PROOF_H.md) (which carries its own $O(\log Y)$ from the dyadic split) and the bookkeeping of PROOF_512.md, which is unchanged:

$$G(Z) \text{ in } O\big(Z^{5/12}\log^3 Z\big), \qquad \pi(x) \bmod 2 \text{ in } O\big(x^{5/12}\log^3 x\big),$$

now **unconditionally**, with `hull2.py` in place of `hull.py` (the counts are identical; the measured costs are within a factor $1.6$ of each other, table below). The exponent $5/12$ no longer rests on any assumption about the algorithm; what remains heuristic in the folder is only the constant in front (about $0.6$ of the affine-perimeter estimate) and the empirical growth laws of the other walks.

## Measurements ([hull2.py](hull2.py) main, and the $G(Z)$ comparison)

Tests per walk on the ranges that `gcount.py` uses (both walks give the same count):

| curve | $Y$ | range | tests `hull.py` | tests `hull2.py` | vertex estimate |
|---|---|---|---|---|---|
| $Y/x$ | $10^{8}$ | $[585, 10^4]$ | 13,720 | 14,348 | 2,245 |
| $Y/x$ | $10^{12}$ | $[12600, 10^6]$ | 513,906 | 533,441 | 67,710 |
| $Y/x$ | $10^{14}$ | $[58481, 10^7]$ | 2,946,794 | 3,045,924 | 359,166 |
| $Y/r^2$ | $10^{12}$ | $[1565, 12599]$ | 18,082 | 19,037 | 4,695 |
| $Y/r^2$ | $10^{14}$ | $[4949, 58480]$ | 63,930 | 66,923 | 14,848 |

Tests per estimated vertex grow from $5.6$ to $8.2$ over eight decades on the hyperbola and from $2.1$ to $4.5$ on $Y/r^2$: linear in $\log Y$, as the theorem allows and as `hull.py` shows too. Whole computation: $G(10^{12})$ with $9.63\cdot 10^6$ tests against $6.02\cdot 10^6$ loop operations of `hull.py`, $G(3\cdot10^{13})$ with $4.63\cdot 10^7$ against $2.86\cdot 10^7$; both values equal to the old ones. Random check: 600 curves (hyperbola, $Y/r^2$, $\sqrt{Y/b}$) and ranges against the direct sum, 0 failures.
