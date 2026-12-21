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
of `rows_3_7.txt`) to all printed digits. (A first version summed the tail $\prod_{\deg P \ge n}$ with plain `log`; the
cancellation at $|P| > 10^{13}$ shifted every $S$ by 8 %. The tail is now $\sum_{j \ge 2}(k - k^j)/(jP^j)$.)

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

$(3,9)$, cells over all $1.9 \cdot 10^8$ pairs (exact), per-$g$ sums only for $g < 1200$ (6 % of the shifts, degrees
$\le 6$ of 8; the residual of that subset is $\varphi = 0.017$ against $0.0285$ for all $g$, so the subset is not
representative and its errors are 2 to 4 times those of $n = 7$):

| $k_{lin}(g)$ | $\#g$ | $\varphi$ (residual) | $\varphi_3$ (triple) | $\varphi_4$ (connected four) | pin$/\sum \mathrm{base}S$ |
|---|---|---|---|---|---|
| 0 | 355 | $-0.093(28)$ | $-0.081(25)$ | $-0.012(42)$ | $+0.004(26)$ |
| 1 | 535 | $+0.079(12)$ | $+0.045(22)$ | $+0.034(23)$ | $-0.002(18)$ |
| 2 | 265 | $-0.010(28)$ | $+0.015(39)$ | $-0.025(42)$ | $-0.002(15)$ |
| 3 | 44 | $+0.017(29)$ | $+0.078(152)$ | $-0.062(151)$ | $-0.002(6)$ |
| all | 1199 | $+0.017$ | $+0.022$ | $-0.005$ | $-0.001$ |

What the two points say together. (i) At $n = 7$ (complete) the triple share has the opposite sign to the residual in
every class and the connected four-point term is about twice it with the other sign ($\rho_4 \approx -2\rho_3$, per-$g$
correlation $-0.79$); at $n = 9$ (subset) the triple share carries the whole residual and $\rho_4$ is consistent with 0.
The split of the residual into "triple" and "four-point" is therefore **not stable** between the two points: each share
is as large as the residual or larger, they are anticorrelated per $g$, and only their sum is pinned. No claim about the
ratio survives. (ii) Triple pinning holds per class ($\mathrm{pin}$ consistent with 0) except at $k_{lin} = 3$, $n = 7$
($+0.033 \pm 0.007$), where the excluded 3-AP term $g_2 = 2g$ ($A_3 = T_3(g)$, all three points in one residue class)
is of that size; at $n = 9$ the class-3 subset has 44 shifts and says nothing.

## 3. The section-5 mechanism, tested (computed; refuted)

The guessed contribution is $\sum_{\text{cells}} (\sum \mathrm{HL}_3 e_3)_{\text{cell}} \cdot f_{lin}(\text{cell}) \cdot 4I/N$
with $f_{lin} = \prod_{P \text{ linear}} (1 - \nu_4/3)/((1 - \nu_3/3)(1 - 1/3))$ the fourth point's local factor. From the
table of section 1 it is $-17$ at $n = 7$, against the measured $\rho_3 = +2023$: less than 1 % and of the wrong sign.
The covariance of $e_3$ with the HL4 weight that produces $\rho_3$ runs *inside* the cells, through the primes of degree
$\ge 2$ and through the arithmetic of the individual triples, not through the linear primes. The three properties the
mechanism was built to explain (one power of $S$, $(q-1)^{-2}$ scaling, linear primes) are therefore not a signature of
the triple term. Status of section 5 of DEEPEN: **refuted** as stated.

## Verdict

- Proved (exact identities, checked): $\rho = \rho_3 + \rho_4$ is a decomposition of X33's residual; $\rho(g)$ itself is
  fixed by pair data and $T_3(g)$ (X33 section 2.3), so the split is interpretive, not an extra measurement.
- Computed: $e_3$ has zero mean in all 729 residue cells at $n = 7$ and $n = 9$ (an identity at odd $n$, section 1); the
  triple and four-point shares of the residual are each of its size or larger, of unstable sign between $n = 7$ (full)
  and $n = 9$ (subset), anticorrelated per $g$; only the sum is pinned.
- Refuted: the residual as a covariance of $e_3$ with the linear-prime factor of the fourth point ($< 1$ %, wrong sign).
- Heuristic, next: the residual cannot be assigned to "the triple term" or "the four-point term" by this decomposition;
  what is left to derive is the within-cell variance structure of $A_3$ and $P_4$ jointly, i.e. the three- and four-point
  zero correlations of the family (the object the Linnik cumulants are made of, w10a_third/DEEPEN_21DEC.md). A full-$g$
  run at $n = 9$ (about 20 minutes with `triple 3 9 g cells` and no `maxg`) would settle whether the $n = 7$ ratio $-2$ is
  real at all; it was not run tonight (two cores shared).
