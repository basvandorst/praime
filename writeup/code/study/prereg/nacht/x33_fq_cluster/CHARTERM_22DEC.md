# The character term of the shifted statistics, computed and subtracted (22 December 2026)

Question ([PHIQ_22DEC.md](PHIQ_22DEC.md)): at $q = 5, 7$ the residual $\varphi(q, n)$ alternates in $n$; is that the quadratic characters mod the linear primes, and what is left after subtracting them? Code: [`charterm.py`](charterm.py) (cells, projections, decoupled sums, pair profiles), [`charterm_exact.py`](charterm_exact.py) (the exact $O(N^2)$ four-point sum at $q = 5$).

## 1. Setting

Cells: the residue vector $(u(a))_{a \in \mathbb F_q}$ of a monic $u$ modulo $t^q - t$; $n_c$ = irreducibles in cell $c$, $\bar n = I/(q-1)^q$. The $(q-1)^q$ characters of $(\mathbb F_q^\ast)^q$ (all products of characters mod the linear primes, every order) are the Fourier modes of $n_c$; the $2^q - 1$ quadratic ones are PHIQ's $\chi_S$. Hardy–Littlewood is the trivial mode. For a projection $n^X$ of $n_c$ (quadratic; or all cells) the cell-refined pair prediction is $A^X(g) = (q^q/N)\,S'_2(g)\,K^X(r(g))$ with $K^X(r) = \sum_c n^X_c n^X_{c+r}$ and $S'_2$ the factors of the primes of degree $\ge 2$; the uniform value is $\bar K(r) = \bar n^2 \prod_a (q - 2 + [r_a = 0])$, so $\varepsilon^X(r) = K^X/\bar K - 1$ is the character term of the pair excess. At the four-point level (shifts $g, g_2$; cells $c, c+r, c+r_2, c+r+r_2$) the same replacement gives $\Delta\mathrm{HL}_4^X$, and the corrected residual is $\rho' = \rho - \Delta\mathrm{HL}_4^X + \mathrm{lin}(\varepsilon^X)$, where $\mathrm{lin}$ is X31's pair superposition applied to $\varepsilon^X$; $\varphi' = \varphi + (\Delta\mathrm{HL}_4^X - \mathrm{lin})/I^2$.

**Decoupled sums (proved identities, given uniform coverage).** For $n \ge q$ every residue vector is hit by $N/q^q$ shifts, and $\sum_{r_2} C(r, r_2) = K(r)^2$ for any cell function, so
$\Delta\mathrm{HL}_4/\mathrm{HL}_4 = (\sum_r K^{X2} - \sum_r \bar K^2)/\sum_r \bar K^2$ and $\mathrm{lin}(\varepsilon)/\mathrm{HL}_4 = (4\sum_r \bar K^2 \varepsilon + 2\sum_r W\varepsilon)/\sum_r \bar K^2$ with $W(r) = \sum_x \bar m_x \bar m_{x+r} (\bar m \ast \bar m)(2x + r)$ (product form). The first-order terms in $n^X - \bar m$ cancel between the two; what remains is second order: the covariance of $\delta_c \delta_{c+r}$ with the diagonal local factor $\bar K(2c + r)$, i.e. the pairs symmetric about $0$ modulo a linear prime.

**Checks (computed).** (i) $q = 3$, odd $n$: cells exactly uniform, correction $0$. (ii) Superposition functional on the cell-averaged measured $\varepsilon$ against `fqr.c`'s exact $c_K = 2\lambda_{tw} + \lambda_{diag}$: 8.75/8.60, 9.97/10.12, 12.75/13.52, 12.49/12.36, 8.22/8.29, 10.06/9.56, 7.53/7.76, 10.44/10.44, 7.38/7.47 at $(3,7), (3,6), (3,8), (3,10), (5,5), (5,6), (5,7), (5,8), (7,7)$; for $n < q$ the coverage is non-uniform and the functional fails (1.6, 0.02, 0.15, 1.19), so those points are excluded. (iii) Exact $O(N^2)$ sum with the exact singular series of the primes of degree $2..n-1$: the uniform-cell version reproduces `fqr.c`'s $\mathrm{HL}_4$ to $4 \cdot 10^{-5}$ and $10^{-5}$ at $(5,5)$, $(5,6)$; the quadratic correction beyond superposition is $5.5 \cdot 10^{-6}$ vs decoupled $7.0 \cdot 10^{-6}$ at $(5,5)$ and $7.24 \cdot 10^{-5}$ vs $7.27 \cdot 10^{-5}$ at $(5,6)$ ($\Delta\varphi$ 0.0007/0.0009 and 0.0332/0.0333).

## 2. Results

| $(q,n)$ | $\varphi \pm$ sd | quadratic share of cell variance | $\Delta\varphi$ quadratic | $\varphi'$ | $\Delta\varphi$ all cells |
|---|---|---|---|---|---|
| (3,6) | $-0.010 \pm 0.064$ | 1 | $+0.0053$ | $-0.004 \pm 0.064$ | same |
| (3,8) | $+0.030 \pm 0.072$ | 1 | $+0.0006$ | $+0.031 \pm 0.072$ | same |
| (3,10) | $+0.012 \pm 0.024$ | 1 | $+0.0003$ | $+0.012 \pm 0.024$ | same |
| (5,5) | $+0.0361 \pm 0.0047$ | 0.015 | $+0.0009$ ($+0.0007$ exact) | $+0.037 \pm 0.005$ | cells are singletons |
| (5,6) | $-0.0205 \pm 0.0061$ | 0.055 | $+0.0333$ ($+0.0332$ exact) | $+0.013 \pm 0.006$ | $+0.151$ (cells of 5) |
| (5,7) | $+0.0091 \pm 0.0019$ | 0.000 | $0.0000$ | $+0.009 \pm 0.002$ | $-0.0009$ |
| (5,8) | $-0.0043 \pm 0.0021$ | 0.011 | $+0.0191$ | $+0.015 \pm 0.002$ | $+0.0174$ |
| (7,7), $n = q$ | $+0.0145 \pm 0.0005$ | 0.000 | $0.0000$ | $+0.0145 \pm 0.0005$ (provisional, see caveat) | singletons |

**Pair level (computed).** The alternating profile over $k_{lin}$ is a linear-prime cell effect, but not a quadratic one. At $(5,7)$ the all-cell prediction $\sum_{g \in k}\varepsilon S$ gives $+2.81, -8.69, +11.34, -6.02$ for $k_{lin} = 0..3$ against the measured $+2.84, -8.83, +11.45, -5.97$, while the quadratic prediction is $< 0.01$ in every class; at $(5,5)$ the quadratic prediction is ten times too small and of the wrong shape. At $q = 3$, even $n$, the (quadratic = all) prediction matches the classes $k_{lin} = 0, 1, 3$ to 5 % and misses $k_{lin} = 2$ by $+1.47, +1.49, +1.43$ ($n = 6, 8, 10$): the pinned excess $q/(q-1)$, as at odd $n$. PHIQ's $\sum_S p_n(\chi_S)^2$ is large only relative to its own minimum; the quadratic characters carry 0–5 % of the cell variance, the other $(q-1)^q$ characters the rest.

**Four-point level (computed).** The quadratic term beyond superposition is nevertheless what moves $\varphi$ at even $n$: $+0.033$ at $(5,6)$ and $+0.019$ at $(5,8)$, zero where the quadratic characters are silent ($n = 7$ at $q = 5, 7$). After it, $q = 5$, $n = 6, 7, 8$ agree: $\varphi_0(5) = 0.0117 \pm 0.0014$ ($\chi^2 = 4.1$ on 2); the point $n = q = 5$ stays at $0.037 \pm 0.005$ (5 sd above). The all-cell correction agrees with the quadratic one at $n = 7, 8$ ($-0.001$, $+0.017$) and is meaningless where cells hold $\le 5$ polynomials. $\varphi_0(7) = 0.0145 \pm 0.0005$ rests on one point, $n = q$, with the non-quadratic characters unsubtracted.

## 3. Verdict

- The $n$-alternation of $\varphi(5, n)$ is the quadratic-character term beyond pair superposition (**computed**, exact and decoupled agree); its pair-level shadow is the full set of characters mod $t^q - t$, not the quadratic ones (**computed**).
- $\varphi_0(5) = 0.012 \pm 0.001$ and $\varphi_0(7) = 0.0145 \pm 0.0005$: not zero (8 and 29 sd), about half of $\varphi_0(3) = 0.027$; $1/(q(q-1))^2$ (0.0025, 0.0006), $c/q^2$ (0.0097, 0.0050) and $c/(q-1)^2$ are all rejected by $q = 7$ at $\ge 19$ sd; no one-parameter law in $q$ fits the three values (**computed**).
- Open: the $n = q$ point at $q = 5$ ($0.037$), a second $q = 7$ point ($n = 9$ is $N = 4 \cdot 10^7$, out of `fqr.c`'s reach), and whether the remaining $0.012$–$0.015$ is one constant with a $q = 3$ anomaly or a slow function of $q$ (**heuristic**).

**Caveat added on review (22 Dec, main session).** The only $q = 7$ point is $(7,7)$, which is an $n = q$ point, and at $q = 5$ the $n = q$ point $(5,5)$ sits 5 sd above the $n = 6..8$ value. So $\varphi_0(7) = 0.0145$ is not comparable with $\varphi_0(5) = 0.012$ until an $n \ne q$ point at $q = 7$ exists ($(7,8)$ is $N = 5.8 \cdot 10^6$, beyond fqr.c's budget here). The rejection of the candidate laws rests on $q = 7$ and is therefore provisional; on $q = 3, 5$ alone, $\varphi_0 \cdot q(q-1) = 0.16, 0.24$ and $\varphi_0 \cdot (q-1) = 0.054, 0.048$ are the two closest to constant.
