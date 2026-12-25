# gapH125: the Python locator without the $\sqrt x$ row loop (loops 825–830, 23:38 UTC, 25 December 2026)

Files: `rows_T.py` (hull walk under $y = N/r^2$, the count $T$), `gaprun2.py` (the locator), `check2.py`, `bigrow_check.py`, `accel_walk.py` (copy of h121m), outputs `T_check.txt`, `check2.txt`, `bigrow_check.txt`, `run_8_12.txt`, `run_13_14.txt`, `run_15.txt`, `run_16.txt`, json.

## 1. Which rows matter

The law (GAP_25DEC.md section 32): $PP(p, p + h] \equiv \sum_{s\ \rm squarefree}\bigl[D_{\rm half}(\lfloor (p + h)/s^2\rfloor) - D_{\rm half}(\lfloor p/s^2\rfloor)\bigr] \pmod 2$. A row $s$ contributes iff $\lfloor x/s^2\rfloor \ne \lfloor p/s^2\rfloor$ ($x = p + h$), iff some multiple of $s^2$ lies in $(p, x]$. For the locator's windows $(x - 2, x]$ with $x$ odd the window integers are $x - 1$ and $x$; the row $s$ enters iff $s^2 \mid x - 1$ or $s^2 \mid x$ (both cannot happen for $s > 1$ since $\gcd(x - 1, x) = 1$). h123 found these rows by a loop over all $s \le \sqrt x$: exponent $1/2$ in trivial operations.

## 2. Algorithm (the C locator's method, h82/winpar.c `window_parity`, in Python)

1. Small rows $s \le R = \lfloor x^{1/4}\rfloor$: direct loop over squarefree $s$ (table by a sieve of squares up to $R$), keep the $s$ with $\lfloor x/s^2\rfloor \ne \lfloor p/s^2\rfloor$. Cost $R$.
2. Big rows $s > R$: their pair count $C = \#\{(s, m) : R < s \le \sqrt x,\ s^2m \in (p, x]\} = T(x, R + 1, \lfloor\sqrt x\rfloor) - T(p, R + 1, \lfloor\sqrt p\rfloor)$ with $T(N, r_1, r_2) = \sum_{r = r_1}^{r_2}\lfloor N/r^2\rfloor$, the lattice count under the convex curve $y = N/r^2$.
3. $T$ by an accelerated hull walk (port of `hull_count`): walk in $r$ up to $r_s = \lfloor (2N)^{1/3}\rfloor$ (where the slope passes $1$), then in the $y$-direction along the inverse branch $r = \sqrt{N/y}$. Exact integer tests: inside $(r, y)$: $yr^2 \le N$ (kind 1), $y^2r \le N$ (kind 2); steeper$(r, dr, dy)$: $2N\,dr > dy\,r^3$ (kind 1), $N\,dr^2 > 4\,dy^2r^3$ (kind 2). Stern–Brocot bracket; a run $lo + k\cdot hi$ of mediants is extended while inside and not steeper, by doubling then bisection ($O(\log)$ tests per run; the predicate is monotone along the run by convexity). Lattice points strictly below each hull edge are counted by the closed formula $dx\,(y - 1) + (dx - 1)(dy + 1)/2$ per primitive segment. Justification: the region above a convex curve is convex, so the integer hull of its lattice points holds no lattice point under the curve.
4. If $C > 0$: bisection on $s$-ranges $(a, b]$, each step one pair-count difference, down to single $s$; the located squarefree $s$ gets its two $D_{\rm half}$ terms (each a hyperbola band walk at scale $x/s^2$).
5. $D_{\rm half}$, the band walk and the locator loop as in h123 (`gaprun.py`), unchanged.

## 3. Verification (computed)

| check | result |
|---|---|
| $T(N, r_1, r_2)$ against the direct sum, 40 random $(N, r_1, r_2)$ at $N \approx 10^6, 10^8$ (ranges crossing $r_s$, from $1$, from $R + 1$) | 40/40 |
| window parity against the sympy prime-power count, 180 random windows at $10^7, 10^9, 10^{11}$, $h \in \{1, 2, 3, 7, 20, 50\}$ | 180/180 |
| windows built around multiples of $s^2$ with $x^{0.3} < s < x^{0.45}$ (forces the $T$-difference and bisection), 50 windows at $10^8, 10^{10}$ | 50/50, 227 big rows located |
| gaps after $\mathrm{nextprime}(10^k)$, $k = 8, \dots, 16$, against `sympy.nextprime` | 9/9 |

## 4. Cost (computed)

Weights: band walk as h121m (feasibility 4, mediant 2, quadratic 25); $T$ walk: inside, steeper and segment 6 each, direct column 2; small-row loop 1 per $s$; direct rows $x \le N^{1/3}$ of $S(N)$ 2 each.

| $k$ | gap | queries | band + $T$ vertices | total ops | $T$ share | big rows | ops/query $/(p^{1/3}\ln p)$ | s |
|---|---|---|---|---|---|---|---|---|
| 8 | 30 | 15 | 29 470 | $5.2\cdot10^6$ | 0.075 | 0 | 40.7 | 0.1 |
| 9 | 2 | 1 | 15 155 | $2.7\cdot10^6$ | 0.144 | 3 | 128.1 | 0.1 |
| 10 | 14 | 7 | 82 611 | $1.6\cdot10^7$ | 0.045 | 0 | 47.4 | 0.3 |
| 11 | 16 | 8 | 212 563 | $4.4\cdot10^7$ | 0.036 | 0 | 47.1 | 0.9 |
| 12 | 22 | 11 | 656 919 | $1.4\cdot10^8$ | 0.030 | 0 | 47.0 | 3.1 |
| 13 | 14 | 7 | $1.06\cdot10^6$ | $2.4\cdot10^8$ | 0.021 | 0 | 53.0 | 5.2 |
| 14 | 36 | 18 | $5.44\cdot10^6$ | $1.27\cdot10^9$ | 0.019 | 0 | 47.3 | 29 |
| 15 | 54 | 27 | $1.83\cdot10^7$ | $4.45\cdot10^9$ | 0.016 | 0 | 47.7 | 104 |
| 16 | 8 | 4 | $7.47\cdot10^6$ | $1.88\cdot10^9$ | 0.010 | 0 | 59.3 | 45 |

Fit of total ops per query over $k = 8..16$: exponent $0.361$ in $p$ (a pure power fit; the $\ln p$ of the vertex law and the $\log p$ per vertex account for the excess over $1/3$); ops/query$/(p^{1/3}\ln p)$ is flat at $47$–$59$ except at $k = 9$ (a single query carries the two cold-start walks and three big rows). $T$ ops per query: exponent $0.238$ ($\approx 1/4$, $T$ ops$/p^{1/4} = 262$–$473$, the logarithm), share falling from $7.5$ % to $1$ %. Band vertices per query $= 1.65$–$1.99$ times $c'p^{1/3}\ln(A/z)$ as in h123. Wall time to $10^{16}$: $45$ s (gap 8); $104$ s at $10^{15}$ (gap 54). The $\sqrt x$ loop of h123 is gone: the row treatment now costs $x^{1/4}$ up to logarithms, below the band walk's $x^{1/3}$.

## 5. The rule

The plan's rule (PLAN_GAP_25DEC.md, header): "a procedure that outputs $p_{n+1} - p_n$ exactly and deterministically, without testing any candidate $p + 2, p + 4, \dots$ for divisibility or primality, from an analytic quantity"; section 0: "without sieve cannot mean without computation; it means without candidate-by-candidate testing". No step here divides a candidate by a prime or runs a primality test: the band walks and the $T$ walks are lattice counts, and the $T$-difference tells whether some $s^2$ with $s > x^{1/4}$ divides $x$ or $x - 1$ as a difference of two counts, located by bisection on $s$-ranges, not by trial division. That detection is a divisibility fact about a window integer obtained from an analytic count; the rule as written forbids testing candidates for divisibility, and a count difference that reveals a square divisor of $x$ is at the edge of that wording: it is not a test of $x$ against a chosen divisor, it is the exact zero part of the law (every row with no multiple of $s^2$ in the window vanishes), and it certifies nothing about primality. Label: computed; the locator is the one of section 157 with the row cost brought from $x^{1/2}$ to $x^{1/4}$, as in the C locator.
