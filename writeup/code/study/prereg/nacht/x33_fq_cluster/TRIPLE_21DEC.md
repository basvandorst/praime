# The connected triple term, class by class, and what it does to the 2.7 % residual (21 December 2026)

Question (DEEPEN_21DEC.md, section 5): the surviving triple contribution to X33's four-point residual was guessed to be the
covariance of the connected three-point term $e_3(g, g_2)$ with the fourth point's local factor at the linear primes. That
needs $e_3$ resolved by the residue classes of $g$ and $g_2$ modulo $t, t+1, t+2$ (27 x 27 cells). Code:
[`triple.c`](triple.c) (own brute force, bitsets $B_g[u] = \mathbf 1[u + g \text{ irreducible}]$, singular series from
divisibility masks per degree with the tail of degree $\ge n$ as an exact series), [`triple_cls.py`](triple_cls.py); data `triple_g_3_7.txt`, `triple_cells_3_7.txt`, `triple_g_3_9.txt`, `triple_cells_3_9.txt` (per-$g$ sums and the 729 cells).

## Definitions

Monic $f$ of degree $n$ over $\mathbb F_3$, $N = 3^n$, $I$ irreducibles, shifts $g, g_2 \ne 0$ of degree $< n$.
$A_3(g, g_2) = \#\{u : u, u+g, u+g_2 \text{ irr}\}$, $\mathrm{HL}_3 = I^3 N^{-2} S_3(g, g_2)$,
$e_3(g, g_2) = A_3/\mathrm{HL}_3 - 1 - \varepsilon(g) - \varepsilon(g_2) - \varepsilon(g_2 - g)$ (connected part; $e_3 := 0$
where $S_3 = 0$, and there $A_3 = 0$ exactly). For the parallelogram $(u, u+g, u+g_2, u+g+g_2)$, with X33's
$\rho(g) = nd - hl - lin$ (four-point count minus HL4 minus pair superposition, per $g$):

$$\rho(g) = \rho_3(g) + \rho_4(g), \qquad \rho_3(g) = \sum_{g_2} \mathrm{HL}_4(g, g_2)\,[e_3(g,g_2) + e_3(g, g+g_2) + e_3(g_2, g+g_2) + e_3(g_2 - g, g_2)],$$

the four triples of the parallelogram weighted by the four-point HL density; $\rho_4$ is the connected four-point term by
definition. $\mathrm{pin}(g) = \sum_{g_2} \mathrm{HL}_3\, e_3(g, g_2)$ is the triple-pinning sum. Units as in DEEPEN:
$\varphi = -\sum \rho / \sum \mathrm{base}\, S(g)$ (Poisson units), 64 hash blocks for the errors.

**Gates (computed).** $\sum_{g_2 \ne g} A_3 = I(I-1)(I-2)$ exactly at $n = 7$ and $9$; $\sum_g S_2 = N - n - 3/2$ to
$2 \cdot 10^{-4}$; $\sum_g \rho$ reproduces `fqr.c`'s $r_K = -0.798008$ at $(3,7)$, and the per-$g$ rows ($\rho$, $hl$, $lin$
of `rows_3_7.txt`) to all printed digits.

## 1. The 27 x 27 table: $e_3$ has no class structure (computed)

At $(3,7)$, all 4,776,410 pairs: the HL$_3$-weighted mean of $e_3$ is below $2 \cdot 10^{-5}$ in every one of the 729 cells
(and below $2 \cdot 10^{-4}$ in the 16 cells grouped by $(k_{lin}(g), k_{lin}(g_2))$, the largest being $-1.7 \cdot 10^{-4}$ at
$(3,3)$); the total $\sum \mathrm{HL}_3 e_3 = 51$ against $\sum \mathrm{HL}_3 = 3.0 \cdot 10^7$. The connected triple term
averages to zero on every residue pattern modulo the linear primes, far below the statistical resolution of a cell (mean
$A_3 = I^3/N^2 = 6.35$ per pair, 6,000 pairs per cell: $5 \cdot 10^{-3}$). That is not luck but an identity (proved for odd
$n$): $\sum_{g_2 \equiv b} A_3(g, g_2) = \sum_{u, u+g \text{ irr}} \#\{v \text{ irr}, v \equiv u + b \bmod (t^3 - t)\}$ minus the
two excluded points, and at odd $n$ the irreducibles of degree $n$ are exactly equidistributed over the residue classes
modulo each linear prime (monograph check, layer 1), so each cell sum is fixed by the pair level; the same holds for the
HL side. The linear-prime classes therefore cannot carry a connected triple term at odd $n$ (at even $n$ they can:
$[0, 56, 60]$ at $(3,6)$).

## 2. The triple and four-point shares of the residual (computed)

$(3,7)$, all $g$:

| $k_{lin}(g)$ | $\#g$ | $\varphi$ (residual) | $\varphi_3$ (triple) | $\varphi_4$ (connected four) | pin$/\sum \mathrm{base}S$ | HL4 share |
|---|---|---|---|---|---|---|
| 0 | 648 | $+0.027(12)$ | $-0.046(6)$ | $+0.073(13)$ | $+0.001(7)$ | 0.037 |
| 1 | 972 | $+0.031(8)$ | $-0.029(6)$ | $+0.061(10)$ | $-0.001(3)$ | 0.224 |
| 2 | 486 | $-0.013(10)$ | $+0.024(8)$ | $-0.036(12)$ | $-0.002(4)$ | 0.450 |
| 3 | 80 | $+0.100(28)$ | $-0.106(35)$ | $+0.206(49)$ | $+0.033(7)$ | 0.289 |
| all | 2186 | $+0.0226$ | $-0.0209$ | $+0.0435$ | $+0.003$ | 1 |

$(3,9)$, all $19{,}682$ shifts (13 min; the class residuals $\varphi$ reproduce `deepen_cls.py`'s $0.023, 0.035, 0.018, 0.048$):

| $k_{lin}(g)$ | $\#g$ | $\varphi$ (residual) | $\varphi_3$ (triple) | $\varphi_4$ (connected four) | pin$/\sum \mathrm{base}S$ | $\rho_4/\rho_3$ |
|---|---|---|---|---|---|---|
| 0 | 5832 | $+0.023(6)$ | $-0.025(5)$ | $+0.048(7)$ | $-0.000(8)$ | $-1.9$ |
| 1 | 8748 | $+0.035(4)$ | $-0.018(6)$ | $+0.053(7)$ | $-0.000(5)$ | $-2.9$ |
| 2 | 4374 | $+0.018(6)$ | $+0.018(9)$ | $-0.000(11)$ | $-0.000(4)$ | $0.0$ |
| 3 | 728 | $+0.048(6)$ | $-0.098(26)$ | $+0.146(27)$ | $+0.003(1)$ | $-1.5$ |
| all | 19682 | $+0.0285$ | $-0.0155$ | $+0.0440$ | $+0.0003$ | $-2.8$ |

(A first pass over the 1,199 shifts of degree $\le 6$ gave the opposite split; a low-degree subset is not representative.)

What the two complete points say. (i) The sign pattern is the same at $n = 7$ and $9$: in the classes $k_{lin} = 0, 1, 3$
the connected triples *raise* the four-point count ($\varphi_3 < 0$, 3 to 5 sd at $n = 9$) and the connected four-point
term lowers it by about twice as much; in class 2 the roles flip at $n = 7$ and $\rho_4$ vanishes at $n = 9$. (ii) The
totals are flat in $n$: $\varphi_4 = +0.0435, +0.0440$ and $\varphi_3 = -0.021, -0.016$ at $n = 7, 9$; the residual
$\varphi = \varphi_3 + \varphi_4$ is the difference of two terms each larger than itself, anticorrelated per $g$
($r = -0.79, -0.90$). (iii) The ratio $\rho_4/\rho_3$ is not a constant ($-1.5$ to $-2.9$ by class, $0$ in class 2), so
"$\rho_4 \approx -2\rho_3$" is a rough description of three classes, not a law. (iv) Triple pinning holds in every class
at $n = 9$ (pin $\le 0.003$); the $+0.033$ of class 3 at $n = 7$ was the excluded 3-AP term at small $n$.

## 3. The section-5 mechanism, tested (computed; refuted)

The guessed contribution is $\sum_{\text{cells}} (\sum \mathrm{HL}_3 e_3)_{\text{cell}} \cdot f_{lin}(\text{cell}) \cdot 4I/N$
with $f_{lin} = \prod_{P \text{ linear}} (1 - \nu_4/3)/((1 - \nu_3/3)(1 - 1/3))$ the fourth point's local factor. From the
table of section 1 it is $-17$ at $n = 7$, against the measured $\rho_3 = +2023$: less than 1 % and of the wrong sign.
The covariance of $e_3$ with the HL4 weight that produces $\rho_3$ runs *inside* the cells, through the primes of degree
$\ge 2$ and through the arithmetic of the individual triples, not through the linear primes. The three properties it was built to explain are not a signature of the triple term. Status of section 5 of DEEPEN: **refuted** as stated.

## Verdict

- Proved (exact identities, checked): $\rho = \rho_3 + \rho_4$ is a decomposition of X33's residual; $\rho(g)$ itself is
  fixed by pair data and $T_3(g)$ (X33 section 2.3), so the split is interpretive, not an extra measurement.
- Computed: $e_3$ has zero mean in all 729 residue cells at $n = 7$ and $n = 9$ (an identity at odd $n$, section 1); the
  connected four-point term is $\varphi_4 = +0.044$ at both $n$, the triple share $\varphi_3 = -0.02$ (opposite sign) in
  the classes $k_{lin} = 0, 1, 3$ and reversed in class 2; the ratio $\rho_4/\rho_3$ varies from $0$ to $-2.9$ by class.
- Refuted: the residual as a covariance of $e_3$ with the linear-prime factor of the fourth point ($< 1$ %, wrong sign).
- Heuristic, next: the stable number is $\varphi_4 = 0.044$, a connected four-point term flat in $n$ and $1.5\times$ the
  residual, partly cancelled by connected triples. What is left to derive is this pair: the within-cell covariance of
  $A_3$ and $P_4$, i.e. the three- and four-point zero correlations of the family (the object the Linnik cumulants are
  made of, w10a_third/DEEPEN_21DEC.md), with class 2 (shifts with exactly two linear factors, the class that carries all
  the pair excess) as the case where the four-point term vanishes.
