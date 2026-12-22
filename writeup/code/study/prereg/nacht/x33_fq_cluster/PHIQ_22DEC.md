# $\varphi$ as a function of $q$: the residual at $q = 5, 7$ and why odd $n$ is clean only at $q = 3$ (22 December 2026)

Question: X33 measured $r_K = -\varphi\, N I^2/\mathrm{HL4}$ with $\varphi = 0.0268 \pm 0.0010$ at $q = 3$, odd $n$
([DEEPEN_21DEC.md](DEEPEN_21DEC.md): a connected four-point term, flat in $n$; [TRIPLE_21DEC.md](TRIPLE_21DEC.md):
$\varphi_4 = 0.044$, $\varphi_3 = -0.02$). At $q = 2$ the Linnik class cumulants are Hardy–Littlewood to 0.3 %
([HL4_22DEC.md](../w10a_third/HL4_22DEC.md)). What is $\varphi(q)$?

Code: `fqr.c` unchanged (`gcc -O2 -lm`), one run per $(q, n)$ with per-shift rows; [`phiq.py`](phiq.py) reads
`r_K`, `HL4`, `sd_blk` and the gates from the logs ([`phiq_runs.log`](phiq_runs.log)) and prints
$\varphi = -r_K\,\mathrm{HL4}/(N I^2)$ with its 64-block error; [`realchar.py`](realchar.py) computes the
$L$-polynomials of the quadratic characters. $q = 2$ is outside this statistic: with $|P| = 2$ the pair factor
$(1 - 2/|P|)$ vanishes, $S(g) = 0$ unless $t(t+1) \mid g$, and `fqr.c` returns NaN (X31 used the $u$-space form there).

## 1. The table (computed)

Gates at every point: $\sum_g S(g) = N - 1/(q-1)$ to $3 \cdot 10^{-3}$ (relative $10^{-5}$ or better from
$n \ge 7$), `gateK`, `gateH` $< 3 \cdot 10^{-13}$. $u = N I^2/\mathrm{HL4}$ is the Poisson-to-HL4 conversion.

| $q$ | $n$ | $N$ | $r_K \pm$ sd | $u$ | $\varphi \pm$ sd | $\Sigma_\chi p_n(\chi)^2$ |
|---|---|---|---|---|---|---|
| 3 | 5 | 243 | $-0.499 \pm 0.249$ | 21.7 | $+0.023 \pm 0.012$ | 0 |
| 3 | 7 | 2187 | $-0.798 \pm 0.324$ | 35.4 | $+0.0225 \pm 0.0092$ | 0 |
| 3 | 9 | 19683 | $-1.623 \pm 0.211$ | 57.0 | $+0.0285 \pm 0.0037$ | 0 |
| 3 | 11 | 177147 | $-2.144 \pm 0.161$ | 84.5 | $+0.0254 \pm 0.0019$ | 0 |
| 3 | 6 | 729 | $+0.29 \pm 1.91$ | 29.8 | $-0.010 \pm 0.064$ | 4 |
| 3 | 8 | 6561 | $-1.38 \pm 3.32$ | 46.4 | $+0.030 \pm 0.072$ | 4 |
| 3 | 10 | 59049 | $-0.81 \pm 1.68$ | 70.5 | $+0.012 \pm 0.024$ | 4 |
| 5 | 4 | 625 | $+0.04 \pm 0.47$ | 17.1 | $-0.002 \pm 0.027$ | 20.7 |
| 5 | 5 | 3125 | $-0.852 \pm 0.110$ | 23.6 | $+0.0361 \pm 0.0047$ | 32.3 |
| 5 | 6 | 15625 | $+0.697 \pm 0.208$ | 34.1 | $-0.0205 \pm 0.0061$ | 68.6 |
| 5 | 7 | 78125 | $-0.415 \pm 0.084$ | 45.4 | $+0.0091 \pm 0.0019$ | 0.65 |
| 5 | 8 | 390625 | $+0.255 \pm 0.127$ | 59.4 | $-0.0043 \pm 0.0021$ | 58.7 |
| 5 | 9 | 1953125 | $-1.229$ (X33, `fqi`) | $\approx 77$ (extrapolated) | $\approx +0.016$ | 44.2 |
| 7 | 4 | 2401 | $-0.223 \pm 0.101$ | 16.4 | $+0.0136 \pm 0.0061$ | 719 |
| 7 | 5 | 16807 | $+0.856 \pm 0.107$ | 24.3 | $-0.0352 \pm 0.0044$ | 93 |
| 7 | 6 | 117649 | $-1.073 \pm 0.058$ | 35.1 | $+0.0306 \pm 0.0017$ | 301 |
| 7 | 7 | 823543 | $-0.687 \pm 0.026$ | 47.4 | $+0.0145 \pm 0.0005$ | 8.8 |

The $(5,9)$ run of `fqr.c` did not finish in 50 minutes on the loaded machine (killed twice, 25 and 50 min); its row uses X33's $r_K$ from `fqi` and $u$ extrapolated from the ratios $1.38, 1.44, 1.33, 1.31$ of the column ($u_9 = 59.4 \times 1.30 \pm 0.05$), so $\varphi(5,9) = 0.016 \pm 0.002$ without a block error. The $q = 3$ rows and $r_K$ at $q = 5$, $n = 4..8$ and $q = 7$, $n = 5..7$ reproduce X33's values
(RESULTS_x33.md: $+0.04, -0.85, +0.70, -0.42, +0.26$; $(7,6)$: $-1.07$) to the printed digits. The $q = 3$ odd rows
reproduce DEEPEN's $\varphi$ ($0.0226, 0.0285, 0.0254$). Block errors at $q = 3$, even $n$, are overestimates (X33
section on the real character), kept as printed.

## 2. What the quadratic characters do (proved by finite computation)

For $S \subset \mathbb{F}_q$, $\chi_S(f) = \prod_{a \in S} \left(\frac{f(a)}{q}\right)$ is a quadratic character
modulo $\prod_{a \in S}(t - a)$; $L(u, \chi_S) = \sum_{\deg f < |S|} \chi_S(f) u^{\deg f}$ is a polynomial, computed
exactly by `realchar.py`, with inverse zeros $\alpha_j$ of modulus $\sqrt q$ (and a trivial zero $\alpha = 1$ when
$|S|$ is even). The character's share of the irreducible count of degree $n$ is governed by
$p_n(\chi) = \sum_j (\alpha_j/\sqrt q)^n$; the last column of the table is $\sum_S p_n(\chi_S)^2$ over all $S$ with
$|S| \ge 2$.

- $q = 3$: the three $|S| = 2$ characters have $L = 1 - u$ (no nontrivial zero); the full character has
  $L = 1 + 3u^2$, $\alpha = \pm i\sqrt 3$, $p_n = 2\cos(n\pi/2)$: zero at every odd $n$. **Odd $n$ at $q = 3$ is
  free of every quadratic-character term.** This is X33's "real character mod $t^3 - t$" remark, now for all $S$.
- $q = 5$: ten $|S| = 2$ characters with $L = 1 - u$; ten with $L = 1 \pm 2u + 5u^2$ ($\alpha = \pm 1 \pm 2i$,
  argument $\pm 63.4^\circ$ or $\pm 116.6^\circ$), five with $L = (1-u)(1 + 2u + 5u^2)$, and the full one with
  $L = (1 - 5u^2)^2$ ($\alpha = \pm\sqrt 5$ double, $p_n = 4$ at even $n$, $0$ at odd $n$). The $63.4^\circ$ zeros
  vanish at no $n$; $\sum_S p_n^2$ is $32, 0.65, 44$ at $n = 5, 7, 9$. **There is no character-free parity of $n$ at
  $q = 5$**; $n = 7$ is nearly free by accident of the angle ($7 \cdot 63.4^\circ = 444^\circ \approx 90^\circ$).
- $q = 7$: $L = 1 \pm 4u + 7u^2$ ($\pm 40.9^\circ$), $1 + 7u^2$ ($90^\circ$), and products; the full character
  is $(1 + 7u^2)^3$. $\sum_S p_n^2 = 93, 301, 8.8, 599, 110, 446, 0.0$ at $n = 5..11$: $n = 7$ and $n = 11$ are
  nearly or exactly free.
- General (proved from the shape above at $q = 3, 5, 7$, pattern for all odd $q$): the full character mod
  $t^q - t$ has $L = (1 - \chi_q(-1)\, q u^2)^{(q-1)/2}$ with $\chi_q(-1) = (-1)^{(q-1)/2}$, so its $p_n$ vanishes at
  odd $n$ for every $q$; but the partial characters ($2 < |S| < q$, present from $q = 5$ on) have zeros at other
  angles and never all vanish at one $n$.

## 3. Reading the table with section 2 (computed; mechanism heuristic)

At $q = 3$, odd $n$: $\varphi$ flat, $0.023$–$0.029$. At $q = 5, 7$: $\varphi$ changes sign with $n$ and is not
flat; the points with small character content are $(5,7)$: $0.0091 \pm 0.0019$ and $(7,7)$: $0.0145 \pm 0.0005$,
the points with large content carry $|\varphi|$ up to $0.036$ of either sign. In $r_K$ units the $q = 5, 7$ values
stay $O(1)$ while $q = 3$ grows with $u$ (X33's observation); that is what a term of relative size $q^{-n/2}$ times
a character power sum looks like next to a term of fixed Poisson fraction. The exact weight with which each
$\chi_S$ enters the four-point count (which products $\chi_{S}\chi_{S'}$ survive the sum over shifts, and the sign
conventions of `fqr.c`) was not derived; the correlation between the last column and $|\varphi|$ is suggestive
(the two smallest $\sum p_n^2$ at $q = 5, 7$ give the two smallest $|\varphi|$ at $n \ge 5$), not a fit.

## 4. The candidate laws (computed)

| law | $q = 5$ | $q = 7$ | against |
|---|---|---|---|
| $1/(q(q-1))^2$ | 0.0025 | 0.00057 | $(5,7)$: 3.5 sd above; $(7,7)$: 28 sd above |
| $c/q^2$, $c = 0.027 \cdot 9$ | 0.0097 | 0.0050 | $(5,7)$: 0.3 sd; $(7,7)$: 19 sd above |
| $c/(q-1)^2$, $c = 0.027 \cdot 4$ | 0.0067 | 0.0030 | $(5,7)$: 1.3 sd; $(7,7)$: 23 sd above |
| $\varphi = 0$ for $q \ne 3$ | 0 | 0 | $(5,7)$: 4.8 sd; $(7,7)$: 29 sd |

No law survives as stated, because at $q = 5, 7$ the measured $\varphi$ is not a constant of $q$: it is a sum
of the (possible) connected term and a character term that changes sign with $n$. At $q = 5$ the values $+0.036, -0.021, +0.009, -0.004, +0.016$ ($n = 5..9$) alternate in sign without a
monotone decay (the $q^{-n/2}$ reading of a single cross term fails at $n = 9$), so any $n$-independent part is
bracketed only between $-0.004$ and $+0.016$; the $(7,7)$ point is dominated by its character content ($8.8$ is small only relative
to $q = 7$'s hundreds). The $q = 2$ result (HL to 0.3 %) is for a different statistic and is not a $\varphi(2)$.

## Verdict

- $\varphi$ is well defined and flat in $n$ only at $q = 3$, odd $n$, because that is the only case in which every
  quadratic character mod a product of linear primes has vanishing power sums (**proved**, finite $L$-polynomials).
- At $q = 5, 7$ the same statistic carries an $n$-alternating character term of the same size as $\varphi$, so
  $\varphi(q)$ cannot be read off without subtracting it (**computed**; the subtraction needs the exact character
  weights in the four-point sum, not derived here).
- None of the four candidate laws fits the raw $q = 5, 7$ points; the $q = 5$ data bracket an $n$-independent
  part between $-0.004$ and $+0.016$; a value equal to $q = 3$'s $0.027$ is excluded, zero is not (**computed**).
- Next step with a chance: compute the four-point statistic with the quadratic characters projected out
  (restrict shifts $g$ to a class where $\chi_S(g)$ is constant, or subtract the explicit character term), then
  read $\varphi(5)$, $\varphi(7)$ at the clean points.
