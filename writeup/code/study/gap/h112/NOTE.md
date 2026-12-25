# gapH112: finding the exact-fit pieces from the hull chain; the pieces are cheaper to count than to find

Loops 755–760, 22:40 UTC, 25 Dec 2026. Files: `NOTE.md` (this), `twochain.py` (exact-fit partition by the vertical-width criterion on local hulls, exact verification of the representation, local hull sizes), `analyze.py` (which local vertices are global chain vertices; which chain carries the binding edge), `tc_1000000.json`, `tc_10000000.json`, `tc_100000000.json`.

Notation as in [h105](../h105/THEOREM.md) and [h109](../h109/THEOREM.md): band $(z, A]$, $F(x) = \lfloor Y/x\rfloor$, $b(x) = (x, F(x))$, $b^+ = b + (0, 1)$; $V^+$ = edges of the lower hull of the $b^+$ (the hull-walk chain); $M(Y)$ = minimal number of exact-fit intervals (one free line with $\lfloor\ell\rfloor = F$ on the whole interval).

## 1. The criterion (proved) and a correction of the brief

A line fits exactly on $[u, v]$ iff $F(x) \le \ell(x) < F(x) + 1$ for all integer $x \in [u, v]$, i.e. iff the point set $B_{u,v} = \{b(x) : u \le x \le v\}$ lies in a half-open vertical strip $(\ell - 1, \ell]$ of width $1$. The minimal vertical width of a finite point set is attained by a strip bounded by the line through an edge of its upper or lower hull and the parallel through the farthest vertex of the other chain (the vertical width is the maximum over directions of a piecewise-linear convex functional on the slope; its minimum is at a breakpoint, which is an edge slope). So feasibility of $[u, v]$ is decided by the **local** upper and lower hulls of $B_{u,v}$. Checked: the criterion reproduces h109's partition exactly, $M = 89, 238, 555$ at $Y = 10^6, 10^7, 10^8$, and the separating lines reproduce $\sum_xF(x)$ exactly at all three $Y$ (`twochain.py`, `match: true`).

Correction of the brief: there is only **one** non-trivial global chain. The points $b(x)$ lie under the convex curve $Y/x$, so their global upper hull is the chord between the two band ends ($V^- = 1$ at every $Y$). The second chain exists only locally: over a piece, the upper hull of $B_{u,v}$ has $2.0$–$3.1$ vertices (the chord plus at most one or two points near it), while the local lower hull has $2.7$–$5.4$ vertices.

## 2. What the local hulls are made of (computed)

| $Y$ | $M$ | $V^+$ | local lower vertices per piece | of which global chain vertices | non-global | interior non-global | local upper vertices | binding edge on the local upper hull / lower hull |
|---|---|---|---|---|---|---|---|---|
| $10^6$ | 89 | 165 | 3.54 | 1.87 | 1.67 | 0.35 | 2.47 | 81 / 1 |
| $10^7$ | 238 | 430 | 3.63 | 1.81 | 1.82 | 0.35 | 2.46 | 222 / 1 |
| $10^8$ | 555 | 998 | 3.82 | 1.80 | 2.02 | 0.54 | 2.58 | 513 / 6 |

By dyadic block at $10^8$ (mean piece length, local upper, local lower, max): $3.3, 2.04, 2.66, 3$; $7.4, 2.39, 3.35, 5$; $15.4, 2.69, 4.11, 7$; $32.0, 3.10, 4.74, 8$; $49.5, 3.12, 5.38, 8$. The local lower hull of a piece is the global chain's $1.8$ vertices inside the piece plus the two piece endpoints plus $0.35$–$0.54$ interior points that are not global vertices (points just above a global edge that become extreme when the chain vertices outside the piece are removed). The binding strip is almost always bounded by an edge of the local **upper** hull (the near-chord) with the farthest point a vertex of the local lower hull: the width is "how far the chain sags below the chord".

## 3. An $O(\log)$-per-piece finder exists in design; it is the hull walk plus bookkeeping (derived)

Design. Walk the global chain from the left end of the band with the Stern–Brocot step ($O(\log Y)$ per vertex, as in the locator). Maintain, for the current piece starting at $u$: the local upper hull of $B_{u, x}$ (at most $3$ points: the chord endpoints and the point of maximal upward deviation, updated in $O(1)$ amortised as $x$ advances vertex by vertex), and the farthest sag $w(x)$ of the local lower hull below the current upper edge. Between consecutive chain vertices the sag is a rational function of the right end $v$ with $O(1)$ breakpoints, so the first $v$ with $w(v) \ge 1$ is found by $O(\log)$ evaluations of $F$; the interior non-global lower vertices ($0.35$–$0.54$ per piece) are detected by a local Stern–Brocot step from the piece's right end over $O(1)$ columns. Output the piece $[u, v]$, its separating line (the binding upper edge, or the chord), and restart at $u = v + 1$. Cost: $V^+$ chain visits (the same walk as the hull method), plus $O(\log)$ per piece for the end search, plus $0.55V^+$ Euclid floor sums. Not implemented here (the greedy of Section 1 uses $6.3$–$7.2$ probes per piece with explicit local hulls, which is a $\sqrt Y$-scan, not the finder); the design is derived from the computed structure of Section 2 and from the convexity of the chain, and I see no step that costs more than $O(\log)$ per piece. Label: derived.

**Can the chain walk be avoided?** No, within this approach: the width criterion needs the lowest points of the piece, which are the global chain vertices inside it (Section 2: $1.8$ per piece out of $3.8$ local lower vertices), and certifying that no other point of $B_{u,v}$ lies lower is exactly what the hull walk certifies. The pieces are cheaper to **count** than to **find**: $0.55V^+$ pieces, but every one of the $V^+$ chain vertices must be visited to know where the pieces end.

## 4. Consequence for the locator (derived)

The locator's step count is $B = C_B\,\Omega$ with $B/V = 4.19$ (Corollary G): each hull edge costs about $4.19$ Stern–Brocot steps of $O(1)$ arithmetic, and the Euclid floor sum per edge is a further $O(\log Y)$ operations of comparable size. The exact-fit representation keeps the $B$ steps (the walk is unchanged) and replaces $V^+$ floor sums by $0.55V^+$ floor sums plus $O(\log)$ end searches per piece, which are of the same order as the saved floor sums. So:

- in the **edge-count model** of h105 the exact-fit representation is cheaper by the factor $0.55$ (h109);
- in the **operation-count model** of the locator (`winpar.c`), the constant can drop by at most the share of the Euclid sums in the total, which is a minority of the $4.19 + O(\log)$ operations per edge; the end searches eat part of that. Estimate: a saving between $0$ and $20$ %, not implemented, not measured, and no change of exponent.

The window difference is unaffected (Theorem W, [h108](../h108/THEOREM.md)): the shell has $O(h\ln Y)$ pieces whatever the representation.

## 5. Labels

| statement | label |
|---|---|
| exact fit on $[u, v]$ iff the vertical width of $B_{u,v}$ is $< 1$, decided by the local hulls; separating line from the binding edge | proved; verified exact at $10^6, 10^7, 10^8$ ($M = 89, 238, 555$, counts match) |
| the global upper hull of $b$ is the chord ($V^- = 1$); the "second chain" is local only | proved (convexity of $Y/x$), computed |
| local lower hull = $1.8$ global chain vertices + endpoints + $0.35$–$0.54$ interior points; binding edge on the local upper hull in $> 98$ % of pieces | computed |
| $O(\log)$-per-piece finder = chain walk + $O(1)$ local bookkeeping + $O(\log)$ end search | derived (design), not implemented |
| the chain walk cannot be avoided; pieces are cheaper to count than to find | derived |
| locator constant: at most the Euclid-sum share ($\le 20$ %), no exponent change | derived, not measured |
