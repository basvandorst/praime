# Referee report on h139/PROOF.md (fork H147, 26 Dec 2026, 03:21–03:35 UTC)

Own code, independent of h139's scripts: `ref_formula.py` (exact hull model written from the pair condition, binary search for $a$, slope by a symmetric difference, monotonicity spot check), `ref_minkowski.py` (area of $B_t$, sharp constant $C(p,q)$ to $q \le 400$), `ref_gamma.py` ($\gamma$-dependence at fixed $\beta'$), `ref_rho.py` (midpoint rule at two grid sizes). Outputs in `ref_*.json`.

## Item 1. Theorem 1 ($a = 1 - \min_{k \le W}(k^2\gamma + \|k\beta'\|)$): **holds**

Proof read line by line. Necessity: the pair $(k,k)$ gives $k(h_{-k} + h_k) \ge 1$, so $h_k + h_{-k} \ge 1$; with $x = \alpha + k^2\gamma$ and $w = \{k\beta'\}$, $\lfloor x - w\rfloor + \lfloor x + w\rfloor \ge 1$ for $x < 1$ iff $x \ge w$ and $x + w \ge 1$, i.e. $x \ge 1 - \|k\beta'\|$; correct (the $n_k$ cancel because $h_{-k}$ carries $+n_k$ and $h_k$ carries $-n_k$). Sufficiency: $F_j \ge 1$ and $G_k \ge 0$ follow from $\alpha \ge 1 - k^2\gamma - \|k\beta'\|$ by the two-case argument; the identity $k n_j - j n_k = j w_k - k w_j$ is right; the total is $\ge k(1 - w_j) > 0$ and an integer, hence $\ge 1$. Both directions use only $|k| \le W$, so the theorem is exact for the truncated model with $m_W$.

Exact-rational check requested by the brief: the model's $a$ was recomputed on 2000 sections per $R$ (1000 random, 1000 grid) with my own vertex test:

| $R$ | $\max\lvert(1-a) - m_W\rvert$ | $\lvert k^{\ast}\rvert = k_{\min}$ | monotonicity violations | $\max k_{\min}^3\gamma$ | $\max (1-a)\gamma^{-1/3}$ |
|---|---|---|---|---|---|
| 10 | $7.8\cdot10^{-16}$ | 2000/2000 | 0 | 1.080 | 1.208 |
| 30 | $7.9\cdot10^{-16}$ | 2000/2000 | 0 | 0.960 | 1.214 |
| 100 | $9.2\cdot10^{-16}$ | 2000/2000 | 0 | 1.098 | 1.228 |

The differences are at double-precision resolution (the binary search stops at $2^{-50}$). An exact-rational implementation was not needed: with the formula in hand the floor arguments are rational for grid $\beta'$ and the only rounding is in the bisection.

## Item 2. Corollary 2 ($|k^{\ast}| = k_{\min}$, $\gamma k^{\ast 2} \le 1 - a$): **holds**

The argument is one line from Theorem 1 and Lemma C (slope of $a$ in $\beta'$ equals $\pm k_{\min}$ on a linear piece). My slope check (symmetric difference $10^{-7}$) agrees with $k_{\min}$ on all 6000 sections. The inequality $\gamma k_{\min}^2 \le m_W$ is trivial from the definition of $m_W$.

## Item 3. Lemma D's constant: **holds with $3/2$; the brief's $3^{2/3}$ (i.e. $|k^{\ast}|^3\gamma \le 3$) came from a wrong area**

Area of $B_t = \{(u, y): u^2\gamma + |y| \le t\}$: $\int_{-L}^{L} 2(t - \gamma u^2)\,du = \tfrac83 t^{3/2}\gamma^{-1/2}$ with $L = \sqrt{t/\gamma}$ (numerically 5.26380 against the formula 5.26380 at $t = 0.37$, $\gamma = 0.013$; the brief's $\tfrac43 t^{3/2}\gamma^{-1/2}$ is half of it, it counts one of the two $y$-sides). Minkowski (area $> 4 \cdot \det\Lambda = 4$ forces a nonzero lattice point in the interior, by applying the theorem to a slightly shrunk copy) with the interior empty gives $\tfrac83 t^{3/2}\gamma^{-1/2} \le 4$, i.e. $t \le (3/2)^{2/3}\gamma^{1/3} = 1.3104\,\gamma^{1/3}$ and $k_{\min}^3\gamma \le (k_{\min}^2\gamma)^{3/2}\gamma^{-1/2} \le t^{3/2}\gamma^{-1/2} \le 3/2$. The emptiness argument is correct: a lattice point $(k, n - k\beta')$ with $k \ne 0$ in $B_t$ satisfies $k^2\gamma + \|k\beta'\| \le t$, and $|k| \le \sqrt{t/\gamma} \le W$ is needed so that $k$ is in the range of the minimum; h139 states that hypothesis ($W \ge \sqrt{t/\gamma}$, true in the application since $W = 1.5R + 3$ and $\gamma^{-1/3} = (R/2)^{2/3}$). The lattice has determinant 1 (basis $(1, -\beta')$, $(0, 1)$). So the proved constants are $1 - a \le (3/2)^{2/3}\gamma^{1/3}$ and $|k^{\ast}|^3\gamma \le 3/2$, as h139 says; the brief's $3$ is weaker and also true but not what the area gives.

The measured values sit well inside: $\max (1 - a)\gamma^{-1/3} = 1.21$–$1.23$ against $1.3104$, $\max k_{\min}^3\gamma = 1.10$ against $1.5$. The sharp constant along rationals, $\sup_{p,q} C(p,q) = 4/3$ at $(1,2)$ with $C(2,q) \to 4/3$ from below ($1.3319$ at $q = 599$, $1.3326$ at $q = 1201$), is reproduced to $q \le 400$; it stays **computed**.

Exponent for Theorem K: the range $\eta < 1/51$ uses only $\mathrm{Var}(a) = \mathbb E|k^{\ast}| \ll \gamma^{-1/3} \asymp R^{2/3} \asymp Y^{\eta}$, so any constant ($3/2$, $3$, or $4/3$) gives the same exponent; the constant enters the error term as a factor $\sqrt{1.1447}$ only. **The exponent survives.**

## Item 4. Convexity in $\gamma$ and the Lipschitz bound: **holds** (not stated in h139 as a lemma, but immediate)

At fixed $\beta'$, $m_W(\gamma) = \min_k(k^2\gamma + \|k\beta'\|)$ is a minimum of affine functions of $\gamma$, hence concave and piecewise linear in $\gamma$ with slope $k_{\min}^2$; so $a = 1 - m_W$ is **convex**, piecewise linear, with slope $-k_{\min}(\beta';\gamma)^2$. By Lemma D, $|da/d\gamma| = k_{\min}^2 \le m_W/\gamma \le (3/2)^{2/3}\gamma^{-2/3} = 1.3104\,\gamma^{-2/3}$, which is the Lipschitz bound h142 needs for the $\gamma$ sub-block repair (h142 used "slope $-k^{\ast 2} \le 1.31\gamma^{-2/3}$"; confirmed). Check (`ref_gamma.py`, $R = 30$, 300 random $\beta'$, 11 values of $\gamma \in [\gamma_0, 1.5\gamma_0]$ each): smallest second difference $-9\cdot10^{-16}$ (convex to rounding), slope at $\gamma_0$ equals $-k_{\min}^2$ on 300/300, $\max|da/d\gamma|\gamma^{2/3} = 0.973 < 1.3104$.

One caution for the manuscript: convexity is in $\gamma$ at fixed $(\alpha, \beta')$. Along the band $\gamma = Y/x^3$ varies with $x$ while $\beta' = \{Y/x^2\}$ moves fast, so the Lipschitz bound is used per sub-block (fixed $\gamma$ up to $d\gamma$), exactly as h142 does; the bound $W^2 d\gamma$ in h142 can be replaced by $1.31\gamma^{-2/3}d\gamma$, which is smaller by the factor $(\gamma^{-1/3}/W)^2 \asymp R^{-2/3}$.

## Item 5. $\rho(\gamma) = \int_0^1 m(\beta)\,d\beta$ against $c' = 0.692543094$: **holds; limit agrees to $6\cdot10^{-7}$ at $\gamma = 10^{-8}$**

Midpoint rule with $N$ and $2N$ points, $K = 1.2\gamma^{-1/3} + 2$ offsets (enough by Lemma D, $k_{\min} \le 1.145\gamma^{-1/3}$):

| $\gamma$ | $N$ | $\gamma^{-1/3}\rho$ ($N$) | $\gamma^{-1/3}\rho$ ($2N$) | minus $c'$ |
|---|---|---|---|---|
| $10^{-6}$ | $2\cdot10^6$ | 0.6925552 | 0.6925552 | $+1.2\cdot10^{-5}$ |
| $10^{-7}$ | $3\cdot10^6$ | 0.6925373 | 0.6925373 | $-5.8\cdot10^{-6}$ |
| $10^{-8}$ | $3\cdot10^6$ | 0.6925440 | 0.6925437 | $+6\cdot10^{-7}$ |

The grid error is below $4\cdot10^{-7}$ (difference between $N$ and $2N$); the residual oscillation ($\pm10^{-5}$ at $10^{-6}$, $10^{-7}$) is the genuine $\gamma$-dependence of $\gamma^{-1/3}\rho_W(\gamma)$ (a Farey-scale term), decreasing with $\gamma$. The identity $\lim_{\gamma\to0}\gamma^{-1/3}\int_0^1\min_k(k^2\gamma + \|k\beta\|)\,d\beta = c' = 2^{4/3}I/\pi^2$ is supported to seven digits but **not derived**; it remains the open one-line question h139 flagged (the Farey decomposition of the integral should give a sum over $q$ of $q^{-3}$-type terms whose Mellin transform produces the $1/\pi^2 = 6/\zeta(2)\cdot(1/6)$ factor).

## Item 6. Labels: **correct**, two edits

- Theorem 1, Corollary 2, Lemma D: proved. Agreed.
- "Theorem K for $\eta < 1/51$, unconditional": correct as "proved modulo the recalled exponent pair $(1/6, 2/3)$", but the table should also say "and modulo h135's Bound A with the $\gamma$ sub-block repair of h142 (Lipschitz bound from Lemma D, item 4 above)". With that the chain is complete: h139 Lemma D + Corollary 2 supply exactly the slope bound h142's repair asked for.
- Section 5(b) "pieces $P \ll \gamma^{-2/3}\alpha(\gamma^{-2/3})$": the Davenport–Schinzel step needs the segments to be the graphs of $k^2\gamma + \|k\beta'\|$ restricted to one period each ($2k$ segments for offset $k$), fine; label "proved modulo the recalled DS bound" is right, but note the measured $P \approx (R/2)^{4/3}$ has no $\alpha(\cdot)$ factor, so the bound is likely not sharp in the log sense; harmless.
- 5(c) "proved in the model": correct (uniform $\beta'$ is the model assumption).

## Verdict

All five mathematical items hold as written in h139; no fix changes a statement. Lemma D's constant is $3/2$ (the brief's $3$ rests on half the area). The Theorem K range $\eta < 1/51$ (exponent pair $(1/6, 2/3)$) and $1/44$ (Bourgain) stands with the chain h135 Bound A + h142 $\gamma$ repair + h139 Lemma D (Lipschitz $1.31\gamma^{-2/3}$). The $c'$ integral identity is numerically confirmed to $6\cdot10^{-7}$ and remains underived.
