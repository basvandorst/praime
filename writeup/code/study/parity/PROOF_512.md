# The cost of the walks: one rule, and the conditional $Z^{5/12}$ bound

Written 21 December 2026 in the main session; refereed the same evening by a fork of the session (threshold 2, the amortised overhead, the $\log^3$ for $M \bmod 3$, the row term of step 3 are its corrections). Companion of [README.md](README.md) (the decomposition of $G(Z)$ and the measurements) and [RESEARCH.md](RESEARCH.md). Script: [`hull_vertices.py`](hull_vertices.py).

## Statement

**Hypothesis H** (capped affine perimeter). For a convex decreasing $f$ on $[c_1, c_2]$, the lower convex hull of the lattice points above the curve has

$$V(f; c_1, c_2) \asymp \int_{c_1}^{c_2} \min\!\left(1, |f''(x)|^{1/3}\right) dx + 1$$

vertices, and the walk of `hull.py` costs $O(V) + O(\log Z)$ steps per walk (the Stern–Brocot overhead amortised), $Z$ the size of the numbers involved. The cap is exact where $|f''| > 2$ (below), heuristic for $1 \le |f''| \le 2$.

**Theorem (conditional on H).** With $N = \lfloor\sqrt Z\rfloor$, $R = \lfloor Z^{1/4}\rfloor$ and the decomposition of the README,

$$G(Z) = \tfrac12\Big(\sum_{m \le R} D(\lfloor Z/m^2\rfloor) + 2\!\!\sum_{a : \lfloor N/a \rfloor > R}\!\!\big[T(\lfloor Z/a\rfloor, R+1, \lfloor N/a\rfloor) - a(\lfloor N/a\rfloor - R)\big] + \sum_{m=R+1}^{N}\lfloor N/m\rfloor - D(N)\Big)$$

is computed in $O(Z^{5/12}\log Z)$ steps and $O(\log Z)$ space. Hence $\pi(x) \bmod 2$ costs $O(x^{5/12}\log x)$, $Q(y) \bmod 2 = M(y) \bmod 2$ costs $O(y^{1/4}\log y)$, and $M(x) \bmod 3$ costs $O(x^{1/3}\log^3 x)$ (measured: $\log^2$).

## Why H, and what is known

- *Where $|f''| > 2$* every column minimum $\lceil f(x)\rceil$ is a vertex: the second difference of $f$ exceeds $2$ and rounding changes it by less than $2$, so the rounded values stay strictly convex. One vertex per column is also the most there can be. **Proved** (elementary). For $1 \le |f''| \le 2$ some columns are not vertices (checked at $Y = 10^{10}$: 9 of 78 such columns fail, 0 of 415 with $|f''| > 2$); the caps below change by constants only.
- *Where $|f''| < 1$* the density $|f''|^{1/3}$ is the affine arclength: for a smooth closed convex curve dilated by $r$ the hull of its lattice points has $\asymp r^{2/3}\int \kappa^{1/3}ds$ vertices (Bárány–Larman 1998, Rényi–Sulanke for the random analogue). For an open segment and for the unbounded regions here this is a **transfer, heuristic**. Note $\kappa^{1/3}ds = |f''|^{1/3}dx$ exactly, so the density does not depend on the steepness.
- *The walk's overhead.* Each hull vertex is reached by Stern–Brocot refinement with binary-searched runs on the infeasible side and one push per mediant on the feasible side. The measured $\mathrm{ops}/Z^{5/12}$ is linear in $\log Z$, which is the logarithm of step 1 alone, so the overhead is amortised to $O(1)$ per vertex in practice; that amortisation is **assumed** (a per-vertex bound of $O(\log Z)$ would add one logarithm to every exponent below).
- *Measured* (`hull_vertices.py`, exact vertex counts by a monotone chain, $Y = 10^6 \dots 10^{14}$):

| curve | predicted $V$ | vertices$/$predicted | local slope of the count |
|---|---|---|---|
| $y = Y/x$ on $[1,\sqrt Y]$ | $(2Y)^{1/3}\big(1 + \tfrac16\ln(Y/4)\big)$ | $0.69, 0.65, 0.66, 0.64, 0.63$ | $0.369, 0.374, 0.359, 0.359$ |
| $y = Y/x^2$ on $[1,\sqrt Y]$ | $4(6Y)^{1/4}$ | $0.50, 0.54, 0.56, 0.58, 0.60$ | $0.269, 0.259, 0.257, 0.259$ |

The ratios are flat over eight decades, so the growth law is right and only the constant is off (about $0.6$). The second row is the surprise that led to H: the affine perimeter from $x = 1$ would predict $Y^{1/3}$, but for $x < (6Y)^{1/4}$ the curve bends more than one unit per column and can only yield one vertex per column, which caps the count at $Y^{1/4}$. Sladkey's Theorem 1 ($D(n)$ in $O(n^{1/3})$) is H for the hyperbola and his own walk, **proved** by him.

## Proof of the theorem under H

1. **$D(Y)$.** $f = Y/x$, $f'' = 2Y/x^3 \ge 1$ for $x \le (2Y)^{1/3}$: that part costs $(2Y)^{1/3}$ (the direct columns of `gcount.py` are exactly these). Beyond, $\int (2Y)^{1/3}x^{-1}dx = (2Y)^{1/3}\ln\big(\sqrt Y/(2Y)^{1/3}\big)$. So $D(Y)$ costs $O(Y^{1/3}\log Y)$. *(H)*
2. **Part 1.** $\sum_{m \le R}(Z/m^2)^{1/3}\log Z = Z^{1/3}\log Z \sum_{m \le R} m^{-2/3} \asymp Z^{1/3}R^{1/3}\log Z = Z^{5/12}\log Z$. *(proved from 1)*
3. **$T(Y, R+1, r_2)$ with $Y = Z/a$, $r_2 = \lfloor N/a\rfloor$.** $f = Y/r^2$, $f'' = 6Y/r^4 < 1$ for $r > (6Y)^{1/4} = (6Z/a)^{1/4}$, which is below $R = Z^{1/4}$ as soon as $a \ge 6$. For $a < 6$ the capped part costs at most $(6Z)^{1/4}$, negligible. For $a \ge 6$: $\int_R^{r_2}(6Y)^{1/3}r^{-4/3}dr \le 3(6Y)^{1/3}R^{-1/3} = 3\cdot 6^{1/3}\, Z^{1/3 - 1/12}a^{-1/3} = c\,Z^{1/4}a^{-1/3}$. The flat rows of `T` (the `sqrt_curve` walk) cover the same arc in the other coordinate; the affine arclength is coordinate-free, so the bound is the same, plus one step per row with $b < Y^{1/5}$, which sums to $O(Z^{2/5})$ over $a$. *(H)*
4. **Part 2.** $\sum_{a \le N/R} Z^{1/4}a^{-1/3} \asymp Z^{1/4}(Z^{1/4})^{2/3} = Z^{5/12}$, no logarithm. *(proved from 3)*
5. **The rest.** $\sum_{m=R+1}^{N}\lfloor N/m\rfloor$ is a divisor-type sum over a range of length $N$; by step 1 it costs $O(N^{1/3}\log N) = O(Z^{1/6}\log Z)$, and $D(N)$ the same. *(H)*
6. **Total** $O(Z^{5/12}\log Z)$; the measured $\mathrm{ops}/Z^{5/12}$ grows by about $6$ per decade (README), linear in $\log Z$ as step 2 says, and part 1 is about $80\%$ of the cost, as steps 2 and 4 say. Space: the Stern–Brocot stack, $O(\log Z)$. $\square$

**Corollaries** (same bookkeeping). $\pi(x) \bmod 2$: the tower $\sum_{t_2^4 t_3^8\cdots \le x} G(x/(t_2^4\cdots))$ has $\sum_t (x/t^4)^{5/12}$ convergent, so $O(x^{5/12}\log x)$. $Q(y)$: $S_{sq}(Z) = T(Z, 1, \sqrt Z)$ costs $O(Z^{1/4})$ by the second row of the table, and $\sum_e (y/e^4)^{1/4} = y^{1/4}\sum 1/e$ gives $O(y^{1/4}\log y)$, the law the README found empirically. $M(x) \bmod 3$: $\sum_{P} \tau(P) D(x/P^3) \ll x^{1/3}\log x \sum_{P \le x^{1/3}}\tau(P)/P \asymp x^{1/3}\log^3 x$ (measured: $\log^2$; the $D$ logarithm is absent for small arguments). **Theorem B** of the README, exponent $1/(2k_1+k_2)$: for $a = (Y/b^{k_2})^{1/k_1}$ one has $|f''| \asymp Y^{1/k_1}b^{-(k_2+2k_1)/k_1}$, equal to $1$ at $b_0 = Y^{1/(2k_1+k_2)}$; the capped part costs $b_0$ and the integral beyond is $\asymp Y^{1/(3k_1)}b_0^{1-(k_2+2k_1)/(3k_1)} = Y^{1/(2k_1+k_2)}$ when $k_2 > k_1$, with a logarithm when $k_2 = k_1$. So H explains every exponent measured in this folder with one integral.

## Conclusion

Update, same evening: the vertex-count half of H is now **proved** in [PROOF_H.md](PROOF_H.md) (an elementary Farey count: edge slopes lie within $1/q$ of the local slope interval, runs of distinct edges are disjoint, dyadic pieces with a denominator cut-off at $\kappa^{-1/3}$, a level count on the flat part), for $y = Y/x^2$, the hyperbola and every convex curve with decreasing curvature, with an extra $O(\log Y)$ from the dyadic split that is harmless here. Checked step by step in the main session.

Unconditionally proved: the elementary half of H (one vertex per column where $|f''| > 2$), the vertex count of H (PROOF_H.md) and all the bookkeeping (steps 2, 4, 6 and the corollaries) given the per-walk costs. Assumed: the amortised $O(1)$ overhead per vertex of the Stern–Brocot refinement (the affine-perimeter density itself is no longer assumed). What would close it: only an amortised bound on the mediant pushes of `hull.py`, a statement about the algorithm, not about the lattice points.

**Update, 22 Dec evening.** The remaining assumption is removed in [PROOF_AMORT.md](PROOF_AMORT.md): with the two-sided accelerated walk [hull2.py](hull2.py) (same counts), every vertex costs $O(\log Z)$ tests, proved, so $G(Z)$ and $\pi(x) \bmod 2$ are in $O(Z^{5/12}\log^3 Z)$ unconditionally.
