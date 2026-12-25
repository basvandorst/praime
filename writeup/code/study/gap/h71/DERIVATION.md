# gapH71: the facet law in four dimensions (loops 559–564)

Object: $P_r = \operatorname{conv}(rB \cap \mathbb Z^4)$, $B$ the unit 4-ball, $r = \sqrt m + 0.0003$ or random real.

## 1. Exact per-direction criterion (proved, same proof as in 3-d)

For primitive $v \in \mathbb Z^4$, $n = |v|^2$, the lattice hyperplanes $\{x \in \mathbb Z^4 : \langle x, v\rangle = m\}$ are the cosets $mw + L_v$, $L_v = \mathbb Z^4 \cap v^\perp$ (rank 3, covolume $|v|$), $\langle w, v\rangle = 1$. A facet of $P_r$ with outward normal $v$ lies on the supporting lattice hyperplane, which is the first $m = \lfloor r|v|\rfloor, \lfloor r|v|\rfloor - 1, \dots$ whose coset meets the open ball; its vertices are the coset points inside the ball, and it is a facet (3-dimensional) iff these points contain 4 affinely independent ones. Distinct $v$ give distinct facets. Section at $m$: a 3-ball of radius $\sqrt{r^2 - m^2/n}$ centred at $(m/n)v$.

Natural parameter: at depth $\delta = (j + \varphi)/|v|$ the section has volume $\frac{4\pi}{3}(2r\delta)^{3/2}$, the coset has covolume $|v|$, so the expected count is $\frac{4\pi}{3}(2(j + \varphi))^{3/2}\,\nu$ with $\nu = r^{3/2}/|v|^{5/2}$: facet directions have $|v| \asymp r^{3/5}$, their number $\asymp r^{12/5}$, the Bárány–Larman order. Cutoff $\nu \ge \nu_{\min} = 0.02$: the count is unchanged at $\nu_{\min} = 0.005$ ($r = 8$: 1880 = 1880; $r = 18$: 15400 = 15400).

Implementation (`facets4.py`): unimodular $U$ with $vU = e_1$ (column 0 is $w$, columns 1–3 a basis of $L_v$), LLL-reduced; the coset points in the ball by a box in reduced coordinates; affine rank by `matrix_rank` on integer differences; hyperoctahedral symmetry (order 384) via representatives $0 \le v_1 \le v_2 \le v_3 \le v_4$ with multiplicity.

Verification against Qhull (`hull4.py`: surface points, `Qt`, simplices merged by the exact primitive integer normal computed from 4 integer vertices; 2-faces by 3-d sub-hulls, edges from polygon cycles):

| $r$ | $f_0$ | $f_1$ | $f_2$ | $f_3$ (Qhull) | $f_3$ (per direction) | Euler |
|---|---|---|---|---|---|---|
| 8.0003 | 1240 | 5248 | 5888 | 1880 | 1880 | 0 |
| 10.0003 | 2088 | 8928 | 10288 | 3448 | 3448 | 0 |
| 12.0003 | 3576 | 13056 | 13888 | 4408 | 4408 | 0 |

Exact match 3/3; $f_3/f_0 = 1.52, 1.65, 1.23$.

## 2. Registered test (PREDICTION.txt, sha 179cc3af…, 16:56:08 UTC, after the $r = 8$ pilot, before all other runs)

| clause | result |
|---|---|
| (i) per-direction = Qhull at $r = 10, 12$ | pass (3/3 with the pilot) |
| (ii) exponent of $f_3$ over $r = 12, 18, 27, 40$ (near-integer radii) in $[2.32, 2.48]$ | **fail**: 2.286 ($f_3 = 4408, 15400, 31304, 74184$) |
| (iii) $C_4(18)$ and $C_4(40)$ within 15 % | **fail**: 0.758 against 0.537, ratio 1.41 |
| (iv) Euler $= 0$ and $1 \le f_3/f_0 \le 3$ at $r = 12$ | pass (0; 1.23) |
| (v) 4-d glue Diophantine lemma, 0 violations | pass (200 directions, 25606 pairs, 0 violations, bound attained 8196 times, min ratio 1.000000) |

Clauses (ii) and (iii) failed because near-integer radii are atypical (as in 3-d, section 76) and because the radius-to-radius scatter at $r \le 40$ is large: single values of $C_4(r) = f_3/(2\pi^2r^{12/5})$ range over $0.30$–$0.85$ at $r \sim 12$–$18$.

## 3. Sweep over random real radii $r \in [R, 1.1R]$ (`sweep.py`; not registered, run after the failures)

| $R$ | $N$ | mean $C_4$ | sd | se |
|---|---|---|---|---|
| 12 | 6 | 0.728 | 0.114 | 0.046 |
| 18 | 6 | 0.544 | 0.213 | 0.087 |
| 27 | 6 | 0.668 | 0.081 | 0.033 |
| 40 | 8 | 0.655 | 0.048 | 0.017 |
| 60 | 6 | 0.652 | 0.024 | 0.010 |
| 90 | 3 | 0.67451 | 0.00445 | 0.00257 |

The per-radius scatter falls like $\sim r^{-1}$ ($0.21 \to 0.08 \to 0.05 \to 0.024$ from 18 to 60), far larger than in 3-d at comparable $r$ (10 % at $r \sim 70$): few directions ($|v| \lesssim 10$) with multiplicity up to 384 each dominate at these sizes. From $R = 27$ on the means are stable: $0.668, 0.655, 0.652$, 0.67451. Exponent of the mean $f_3$ over $R = 27, 40, 60$: $12/5$ within the scatter (the means of $C_4$ are flat). Finite-$r$ value $C_4(r) = 0.65$–$0.675$ at $r = 40$–$90$; the $R = 90$ mean $0.675 \pm 0.003$ is above the $R = 40$–$60$ means, so the drift is upward as in 3-d (0.480 to 0.490 over $r = 70$–$3000$), by a few per cent; the limit $C_4$ is not claimed.

## 4. Glue Diophantine lemma in any dimension (proved)

For primitive $v \in \mathbb Z^d$, $n = |v|^2$, $\sigma_v = w - v/n$, $1 \le k < n$: $k\sigma_v - \ell = y - (k/n)v$ with $y = kw - \ell \in \mathbb Z^d$, $\langle y, v\rangle = k$, so $|k\sigma_v - \ell|^2 = |y|^2 - k^2/n$ with $|y|^2$ a positive integer $\ge k^2/n$ (Cauchy–Schwarz), hence $\operatorname{dist}(k\sigma_v, L_v)^2 \ge \lceil k^2/n\rceil - k^2/n = 1 - \{k^2/n\}$ when $n \nmid k^2$. The dimension enters nowhere. Checked in $d = 4$ (`dioph4.py`, exact fractions, CVP by a $5^3$ box around the real minimiser): 0 violations, bound attained in 32 % of the pairs.

## 5. Labels

Criterion: proved and verified exactly (3/3). Law $f_3 \asymp r^{12/5}$: order known (Bárány–Larman); the per-direction identity makes $f_3(r)$ computable without a hull in $O(r^{12/5}/384)$ direction scans (16 s at $r = 40$, about 110 s at $r = 90$). Constant $C_4(r) = 0.65$–$0.675$ at $r = 40$–$90$, rising: computed; registered clauses on near-integer radii refuted by scatter; limit not claimed. Glue lemma: proved in every dimension, checked in $d = 4$.
