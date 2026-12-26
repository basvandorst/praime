# The deciding offset: exact formula for the vertex interval, $|k^{\ast}| = k_{\min}(\beta')$, and the bound $|k^{\ast}|^3\gamma \le 3/2$ (fork h139, loops 903–908, 26 Dec 2026)

Files: `kstar_scan.py` (exact $a(\beta')$ and $k^{\ast}$ on grids and near rationals; `kstar_R*.json`), `rational_probe.py` (rationals $p/q$ with $q$ near $\gamma^{-1/3}$; `rational_R300_q26_34.json`, `rational_R1000_q60_72.json`), `diag.py` (hull before/after the deciding jump), `ratio.py` (ratios $\gamma k^{\ast 2}/(1-a)$, $(1-a)/m$; `ratio_R*.json`), `verify_formula.py` (Theorem 1 and Corollary 2 against the exact model on $8000$ sections per $R$; `verify_R*.json`), `supC.py` (sharp constant over rationals; `supC_Q600.json`), `rho_formula.py` (the vertex probability from Theorem 1; `rho_formula.json`).

Setting (h133 Lemma 1, h135): heights $h_k = \lfloor\alpha + c_k\rfloor$, $c_k = -k\beta' + k^2\gamma$, $|k| \le W$, $h_0 = 0$ for $\alpha \in [0, 1)$. The point $0$ is a strict vertex of the lower hull iff $k\,h_{-j} + j\,h_k \ge 1$ for all $1 \le j, k \le W$ (the chord from $(-j, h_{-j})$ to $(k, h_k)$ passes strictly above $(0, 0)$). By Lemma I (h134, h135) the vertex set in $\alpha$ is $[a(\beta'), 1)$; the deciding offset $k^{\ast}$ is the index whose threshold $t_k = 1 - \{c_k\}$ equals $a$, and $a' = k^{\ast}$ on each linear piece (Lemma C).

## 1. The brief's lemma is false as stated; the right statement

The brief asked for $|k^{\ast}| \le \gamma^{-1/3} + 1$. **Refuted:** at $R = 300$ ($\gamma = 4/R^2$, $\gamma^{-1/3} = 28.23$) the exact scan finds $|k^{\ast}| = 30$ at $\beta' = 7/30$ (h135's grid-slope method gave $29$ because it reads $k^{\ast}$ from finite differences); at $R = 1000$ ($\gamma^{-1/3} = 63.0$) $|k^{\ast}| = 69$ at $\beta' = 2/69$. The maxima sit at rationals $\beta' = p/q$ with $|k^{\ast}| = q$ and $q^3\gamma$ up to $1.2$ ($R = 300$) and $1.314$ ($R = 1000$); the next denominators ($q^3\gamma = 1.324$, $1.372$) are never deciding. The correct form is a bound on $|k^{\ast}|^3\gamma$, proved below with constant $3/2$, sharp constant $4/3$ (computed).

## 2. Theorem 1 (exact vertex interval; proved)

Let $m_W(\beta') = \min_{1 \le k \le W}\bigl(k^2\gamma + \|k\beta'\|\bigr)$, $\|\cdot\|$ the distance to the nearest integer. Then for every $\beta'$ and every $\gamma > 0$,
$$a(\beta') = 1 - m_W(\beta'),\qquad\text{i.e. the vertex set in } \alpha \text{ is } [\,1 - m_W(\beta'),\ 1).$$
(Since $m_W \le \gamma + \|\beta'\| \le \gamma + 1/2 < 1$ for $\gamma < 1/2$, the interval is never empty.)

*Proof.* Write $w_k = \{k\beta'\}$, $n_k = \lfloor k\beta'\rfloor$, so $h_k = \lfloor\alpha + k^2\gamma - w_k\rfloor - n_k$ and $h_{-k} = \lfloor\alpha + k^2\gamma + w_k\rfloor + n_k$.

*Necessity.* The pair $(k, k)$ requires $h_k + h_{-k} \ge 1$, i.e. $\lfloor x - w_k\rfloor + \lfloor x + w_k\rfloor \ge 1$ with $x = \alpha + k^2\gamma$ (the $n_k$ cancel). For $x < 1$ the first floor is $0$ iff $x \ge w_k$ (else $-1$) and the second is $1$ iff $x + w_k \ge 1$ (else $0$), so the sum is $\ge 1$ iff $x \ge \max(w_k, 1 - w_k) = 1 - \|k\beta'\|$; for $x \ge 1$ the condition holds and so does $x \ge 1 - \|k\beta'\|$. Hence a vertex at $\alpha$ forces $\alpha \ge 1 - k^2\gamma - \|k\beta'\|$ for every $k \le W$, i.e. $\alpha \ge 1 - m_W$.

*Sufficiency.* Let $\alpha \ge 1 - m_W$, so $\alpha \ge 1 - k^2\gamma - \|k\beta'\|$ for all $k \le W$. Put $F_j = \lfloor\alpha + j^2\gamma + w_j\rfloor$ and $G_k = \lfloor\alpha + k^2\gamma - w_k\rfloor$. If $w_j \le 1/2$ then $\|j\beta'\| = w_j$ and $\alpha + j^2\gamma + w_j \ge 1$; if $w_j > 1/2$ then $\|j\beta'\| = 1 - w_j$ and $\alpha + j^2\gamma + w_j \ge 2w_j > 1$: so $F_j \ge 1$. Likewise $\alpha + k^2\gamma - w_k \ge 1 - 2w_k \ge 0$ (case $w_k \le 1/2$) or $\ge 0$ (case $w_k > 1/2$): so $G_k \ge 0$. Now
$$k\,h_{-j} + j\,h_k = kF_j + jG_k + (k\,n_j - j\,n_k) = kF_j + jG_k + j\,w_k - k\,w_j \;\ge\; k(1 - w_j) + j\,w_k \;>\; 0,$$
using $k n_j - j n_k = k(j\beta' - w_j) - j(k\beta' - w_k) = j w_k - k w_j$. An integer $> 0$ is $\ge 1$, so every pair passes and $0$ is a strict vertex. $\square$

**Checks** (`verify_formula.py`, $4000$ grid + $4000$ random $\beta'$ per $R$, exact model with the binary search of h135): $\max|(1 - a) - m_W| = 1\cdot10^{-16}, 4\cdot10^{-16}, 6\cdot10^{-15}, 6\cdot10^{-14}$ at $R = 10, 30, 100, 300$ (floating-point noise). Also `ratio.py`: $(1 - a)/m = 1.000\,000\,000\,000$ on $3 \times 8000$ grid points.

Lemma I and Lemma C of h134/h135 are immediate corollaries ($a$ is $1$ minus a minimum of finitely many continuous piecewise-linear functions with slopes $\pm k$).

## 3. Corollary 2 (the deciding offset; proved)

On a linear piece of $a$, $a(\beta') = 1 - k_0^2\gamma - \|k_0\beta'\|$ for the minimising $k_0 = k_{\min}(\beta')$, so $a' = \pm k_0$ and, by Lemma C, $|k^{\ast}| = k_{\min}(\beta')$: **the deciding offset is the minimiser of $k^2\gamma + \|k\beta'\|$** (at a tie, the smallest). Check: $|k^{\ast}| = k_{\min}$ on all $32\,000$ sections of `verify_formula.py` ($0$ mismatches at $R = 10, 30, 100, 300$).

Consequently, for every $\beta'$:
$$\gamma\,k^{\ast 2} \le \gamma k_{\min}^2 + \|k_{\min}\beta'\| = m_W(\beta') = 1 - a(\beta').$$
(`ratio.py`: $\max_{\beta'}\gamma k^{\ast 2}/(1 - a) = 0.9992, 0.9991, 0.9981$ at $R = 30, 100, 300$, approached at the symmetric configurations $\beta' \approx p/q$, edge $(-q, q)$ through $0$.)

## 4. Lemma D (deterministic bound; proved) and the sharp constant (computed)

**Lemma D.** For every $\beta'$ and $\gamma \in (0, 1/2)$: $\;1 - a(\beta') = m_W(\beta') \le (3/2)^{2/3}\gamma^{1/3} = 1.3104\,\gamma^{1/3}$ and
$$|k^{\ast}| \le \sqrt{m_W(\beta')/\gamma} \le (3/2)^{1/3}\gamma^{-1/3} = 1.1447\,\gamma^{-1/3},\qquad\text{i.e. } |k^{\ast}|^3\gamma \le 3/2 .$$

*Proof.* Let $t = m_W(\beta')$ and suppose first $W \ge \sqrt{t/\gamma}$ (true whenever $W \ge (3/2)^{1/3}\gamma^{-1/3}$; in the application $W = 1.5R + 3 \gg \gamma^{-1/3}$). The lattice $\Lambda = \{(k, n - k\beta') : k, n \in \mathbb Z\}$ has determinant $1$ and the body $B_t = \{(k, y) : k^2\gamma + |y| \le t\}$ is convex and symmetric with area $\int_{-\sqrt{t/\gamma}}^{\sqrt{t/\gamma}}2(t - k^2\gamma)\,dk = \tfrac83\,t^{3/2}\gamma^{-1/2}$. A nonzero lattice point in $B_t$ has $k \ne 0$ (for $k = 0$, $|n| \le t < 1$ forces $n = 0$) and $|n - k\beta'| \ge \|k\beta'\|$, so $k^2\gamma + \|k\beta'\| \le t$ with $|k| \le \sqrt{t/\gamma} \le W$; by the definition of $t$ as the minimum this is possible only with equality, so the interior of $B_t$ contains no nonzero lattice point. Minkowski's theorem then gives $\mathrm{area}(B_t) \le 4$, i.e. $t \le (3/2)^{2/3}\gamma^{1/3}$. The bound on $k^{\ast}$ follows from Corollary 2. $\square$

**Sharp constant (computed).** At $\beta' = p/q$ the deciding offset is $q$ iff $q^2\gamma \le k^2\gamma + \|kp/q\|$ for all $k < q$, i.e. $\gamma \le C(p, q)/q^3$ with $C(p, q) = \min_{1 \le k < q}\mathrm{dist}_q(kp)/(1 - k^2/q^2)$, $\mathrm{dist}_q(x) = \min(x \bmod q, q - x \bmod q)$. `supC.py` over all $q \le 600$: $\sup C(p, q) = 4/3$, attained at $(p, q) = (1, 2)$ and approached from below along $p = 2$: $C(2, q) = 1.33185$ at $q = 599$. So $\sup_{\beta', \gamma}|k^{\ast}|^3\gamma = 4/3$ along rationals (the grid and random scans never exceed the rational maxima: $1.08, 0.96, 1.098, 1.2$ at $R = 10, 30, 100, 300$; $1.314$ at $R = 1000$ via $q = 69$). In lattice terms $4/3 = 1/\Delta$ with $\Delta = 3/4$ the critical determinant of $\{(x, y) : |y| \le 1 - x^2\}$ restricted to the family $\Lambda_{\beta'}$; Minkowski's $2/3$ gives $3/2$. The value $4/3$ is **computed, not proved**; everything below uses the proved $3/2$.

## 5. Consequences

**(a) Theorem K, unconditional range.** $\mathrm{Var}(a) = \mathbb E_{\beta'}|k^{\ast}| = \mathbb E_{\beta'}k_{\min}(\beta') \le (3/2)^{1/3}\gamma^{-1/3} = 1.1447\,(R/2)^{2/3}$ for every $\gamma$, deterministic (h135's open reading 2, now with constant $1.1447$ instead of $1$). With h135's Bound A (strips), error $\le 2N\sqrt{\mathrm{Var}(a)D_N} \ll X\,Y^{\eta/2}\,Y^{-\delta(\eta)/2}$ at $X = Y^{1/3 + \eta}$ ($R \asymp Y^{3\eta/2}$), which is $o(Y^{1/3})$ iff $3\eta < \delta(\eta)$: with the pair $(1/6, 2/3)$, $\delta = 1/21 + 4\eta/7$, the range is $\eta < 7/357 = 1/51$; with Bourgain's pair ($\delta = 0.0550 + 0.567\eta$) $\eta < 0.0226 = 1/44$. **Theorem K now holds unconditionally (modulo the recalled exponent pair) for $0 \le \eta < 1/51$**, replacing h135's proved $1/61.5$ and its conditional $1/51$. The bottom block ($\eta = 0$, $R = 2$, $\gamma = 1$: $\mathrm{Var}(a) \le 1.145$) keeps the error $Y^{1/3 - 1/42 + \varepsilon}$.

The measured mean is far below the maximum: $\mathbb E\,k_{\min}\,\gamma^{1/3} = 0.441, 0.414, 0.409, 0.408$ at $R = 10, 30, 100, 300$ (`verify_formula.py`), consistent with h135's $\mathrm{Var}(a) = 0.25$–$0.28\,R^{2/3} = 0.40$–$0.44\,\gamma^{-1/3}$.

**(b) The number of linear pieces of $a$.** $a = 1 - \min_{k \le K_0}(k^2\gamma + \|k\beta'\|)$ with $K_0 = (3/2)^{1/3}\gamma^{-1/3}$ (larger $k$ never attain the minimum by Lemma D), a lower envelope of $\sum_{k \le K_0}2k \asymp K_0^2 \asymp \gamma^{-2/3}$ linear segments; by the Davenport–Schinzel bound for lower envelopes of segments (order $3$, $\lambda_3(n) = O(n\,\alpha(n))$, recalled) the number of pieces is $P \ll \gamma^{-2/3}\alpha(\gamma^{-2/3}) = (R/2)^{4/3}\alpha(\cdot)$, matching the measured $P \approx (R/2)^{4/3}$ (h135: $13, 43, 235, 1011$). Bound B of h135 then also gives $\eta < 1/51$.

**(c) The vertex probability in closed form (model theorem, new).** Since the vertex set at fixed $\beta'$ has length $m_W(\beta')$, the vertex probability of the local model is exactly
$$\rho_W(\gamma) = \int_0^1\min_{1 \le k \le W}\bigl(k^2\gamma + \|k\beta\|\bigr)\,d\beta,$$
and the vertex law's constant is $c' = \lim_{\gamma \to 0}\gamma^{-1/3}\int_0^1\min_{k \ge 1}(k^2\gamma + \|k\beta\|)\,d\beta$. `rho_formula.py`: $\gamma^{-1/3}\rho = 0.69409, 0.69242, 0.69233, 0.69257, 0.692555, 0.692537$ at $\gamma = 10^{-2}, \dots, 10^{-7}$ (grid integration; the last two have grid error $\approx 10^{-5}$), against $c' = 0.692543$ of the vertex manuscript. This is an elementary expression for $c'$ (an integral over the Farey structure of $\beta$: near $p/q$ the minimum is $q^2\gamma + q|\beta - p/q|$ or the next convergent's value); whether it reproduces the manuscript's $c'$ in terms of $I$ exactly is a one-line numerical question left to the main session (out of scope here, flagged).

**(d) h135's observation "deciding offsets mostly odd" is not addressed** (it is a statement about the distribution of $k_{\min}(\beta')$; outside the brief).

## 6. Status

| statement | label |
|---|---|
| Theorem 1: $a(\beta') = 1 - \min_{k \le W}(k^2\gamma + \|k\beta'\|)$ | proved; exact to $10^{-14}$ on $32\,000$ sections |
| Corollary 2: $\lvert k^{\ast}\rvert = k_{\min}(\beta')$; $\gamma k^{\ast 2} \le 1 - a$ | proved; $0$ mismatches |
| Lemma D: $1 - a \le (3/2)^{2/3}\gamma^{1/3}$, $\lvert k^{\ast}\rvert^3\gamma \le 3/2$ | proved (Minkowski) |
| sharp constant $\sup\lvert k^{\ast}\rvert^3\gamma = 4/3$ | computed (rationals to $q = 600$, grids to $R = 1000$); not proved |
| brief's form $\lvert k^{\ast}\rvert \le \gamma^{-1/3} + 1$ | refuted ($30 > 29.2$ at $R = 300$; $69 > 64.0$ at $R = 1000$) |
| Theorem K for $\eta < 1/51$ ($1/44$ Bourgain), unconditional | proved modulo the recalled exponent pair, via h135 Bound A |
| pieces $P \ll \gamma^{-2/3}\alpha(\gamma^{-2/3})$ | proved modulo the recalled Davenport–Schinzel bound |
| $\rho_W(\gamma) = \int_0^1 m_W\,d\beta$; $c' = \lim\gamma^{-1/3}\int m\,d\beta$ | proved in the model; numerics agree with $c' = 0.692543$ to $10^{-5}$ |
