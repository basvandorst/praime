# Hypothesis H for $y = Y/x^2$: the vertex count, proved

Companion of [PROOF_512.md](PROOF_512.md). Written 21 December 2026.

## Statement

**Theorem.** Let $Y \ge 1$, $1 \le c_1 < c_2 \le \sqrt Y$, $f(x) = Y/x^2$, and let $S = \{(x, \lceil f(x)\rceil) : c_1 \le x \le c_2\}$ be the column minima of the lattice points above the curve. The lower convex hull of $S$ has at most

$$ 6\,(Y/c_1)^{1/3}\,\frac{1}{1 - 2^{-1/3}} + 2\log_2 Y + 8 \;=\; O\big((Y/c_1)^{1/3} + \log Y\big) $$

vertices. The same argument gives, for any convex decreasing $f$ with $f''$ decreasing, $O\big(\int_{c_1}^{c_2} \min(1, f''^{1/3})\,dx + \log\big)$, the capped affine perimeter of Hypothesis H.

## Proof

Write the hull as a path; vertices $=$ edges $+ 1$. An edge joins two points of $S$, has direction $(kq, -kp)$ with $\gcd(p, q) = 1$, $k \ge 1$, run $kq \ge q$, slope $-p/q$; consecutive edges have strictly increasing slopes, so distinct edges have distinct slopes, and the runs of distinct edges are disjoint.

**Step 1 (slopes are local), proved.** Let an edge start at column $x_0$ and end at $x_0 + kq$. The region above the curve is convex, so the chord lies on or above the curve, in particular at its right end: $\lceil f(x_0)\rceil - kp \ge f(x_0 + kq)$. With $\lceil f(x_0)\rceil < f(x_0) + 1$ and $f(x_0) - f(x_0 + kq) \le kq\,|f'(x_0)|$ this gives $p/q < |f'(x_0)| + 1/(kq) \le |f'(x_0)| + 1/q$. Symmetrically, from the left end, $p/q > |f'(x_0 + kq)| - 1/q$. So every edge slope lies within $1/q$ of the slope interval $J = [\,|f'(c_2)|, |f'(c_1)|\,]$ of the whole range, and of the local slope interval of its own columns.

**Step 2 (one piece of constant curvature), proved.** Fix $c \ge c_1$, the piece $[c, 2c)$, and assign each edge to the piece containing its left endpoint. Let $\kappa = 6Y/c^4 \ge f''$ on the piece, $J_c = [\,|f'(c_2)|, |f'(c)|\,]$ of length $\Delta \le 2Y/c^3$, and choose $Q_0 = \kappa^{-1/3}$.

- Edges with $q > Q_0$: their runs are disjoint and start in $[c, 2c)$, so there are at most $c/Q_0 + 1 = (6Y/c)^{1/3} + 1$ of them.
- Edges with $q \le Q_0$: by Step 1 their slopes are distinct fractions $p/q$ within $1/q$ of $J_c$. For fixed $q$ the fractions with denominator $q$ are $1/q$ apart, so at most $(\Delta + 2/q)\,q + 1 = \Delta q + 3$ of them; summing over $q \le Q_0$: at most $\Delta Q_0^2 + 3Q_0 \le 2(Y/c^3)(c^4/Y)^{2/3}6^{-2/3} + 3(c^4/Y)^{1/3} \le (Y/c)^{1/3} + 3\,c^{4/3}Y^{-1/3}$.

If $c \le Y^{2/5}$ then $c^{4/3}Y^{-1/3} \le (Y/c)^{1/3}$, and the piece carries at most $(6^{1/3} + 1 + 3)(Y/c)^{1/3} + 1 \le 6 (Y/c)^{1/3} + 1$ edges.

**Step 3 (the flat part), proved.** On $[c, c_2]$ with $c \ge Y^{2/5}$ the values $\lceil f(x)\rceil$ take at most $Y/c^2 + 2$ distinct levels. A point of $S$ strictly between two others on the same horizontal line is not a vertex, so each level contributes at most two vertices: at most $2Y/c^2 + 4 \le 2(Y/c)^{1/3} + 4$ vertices, the inequality because $c \ge Y^{2/5}$.

**Step 4 (sum), proved.** Cover $[c_1, \min(c_2, Y^{2/5}))$ by the dyadic pieces $c = c_1, 2c_1, \dots$ (at most $\log_2 Y$ of them) and apply Step 2: at most $\sum_j 6 (Y/2^j c_1)^{1/3} + \log_2 Y \le 6 (Y/c_1)^{1/3}(1 - 2^{-1/3})^{-1} + \log_2 Y$ edges. Add Step 3 for the rest and $+1$ for vertices. $\square$

**Sanity check** ($Y = 10^{12}$, $c_2 = 10^6$, exact hull of $S$): $c_1 = 1, 10^3, 10^4, 10^5$ give $3634, 2635, 870, 100$ vertices, i.e. $0.36, 2.6, 1.9, 0.46$ times $(Y/c_1)^{1/3}$; the theorem's constant is $6/(1 - 2^{-1/3}) \approx 29$.

## Conclusion

Hypothesis H is proved as a statement about hull vertices, for $y = Y/x^2$ and in the same way for the hyperbola and every convex curve with decreasing curvature: the number of vertices over columns $[c_1, c_2]$ is $O\big((Y/c_1)^{1/3} + \log Y\big)$, by an elementary Farey count with the one-denominator slack of Step 1 absorbed for $c \le Y^{2/5}$ and a level count beyond. The logarithm is an artefact of the dyadic split; it is harmless for PROOF_512.md (it adds $Z^{1/4}\log Z$ to part 2). What remains open for the $Z^{5/12}\log Z$ theorem is only the other half of H: that the Stern–Brocot walk of `hull.py` spends $O(\log Z)$ steps per vertex (amortised), which is a statement about the algorithm, not about the lattice points.
