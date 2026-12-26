# gapH154: the identity $c' = C$ as a theorem (loops 979–984, fork, 26 Dec 2026, 03:55 UTC)

Files: `check_rho.py`, `check_rho.json` (numerical check of Proposition 4 and of the limit value).

**Task.** Turn the identity between the two constants of the vertex law into a theorem:
$$C := \lim_{\gamma \to 0}\gamma^{-1/3}\rho(\gamma), \qquad \rho(\gamma) = \int_0^1 m(\beta)\,d\beta, \qquad m(\beta) = \min_{k \ge 1}\bigl(k^2\gamma + \|k\beta\|\bigr),$$
(the local vertex probability of h139, section 177) and
$$c' = 2^{4/3}\,I/\pi^2, \qquad I = \int_0^\infty\lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda = 2.712521697793,$$
(the vertex manuscript's constant, `VERTEX_THEOREMS_25DEC.md`, Lemma 0 and Corollary 2). The referee h149 found that h145's step (4) averages the direction phase over the $p$-window and identifies phases $(\varphi, \theta_0) \leftrightarrow (\alpha, \beta')$ without proof: "derived within the local model". The route below avoids both: it compares the two constants through the **same mean**, the dyadic average over integer $Y$ of the vertex count of one $x$-block, which both theories compute.

## 0. Statement

**Theorem (c' = C).** Let $\rho$ and $C$ be as above and $c' = 2^{4/3}I/\pi^2$ the constant of the vertex law $V(Y) \sim c'\,Y^{1/3}\ln(A/z)$ of the vertex manuscript (Corollary 2, Theorem 4). Then

(a) *(proved modulo routine assembly, as the manuscript labels its Theorem 4; inputs: the Weil–Estermann bound through Lemma 5 or, in the range used here, the elementary Lemma 5B of the manuscript)* for every fixed $\eta \in (0, 1/9)$,
$$\lim_{\Gamma \to 0}\ \frac{1}{\ln 16}\int_{\Gamma/8}^{2\Gamma}\gamma^{-1/3}\rho(\gamma)\,\frac{d\gamma}{\gamma} \;=\; c'\,;$$
that is, the **logarithmic Cesàro mean** of $\gamma^{-1/3}\rho(\gamma)$ over any range $[\Gamma/8, 2\Gamma]$ tends to $c'$. (The range comes from $\gamma = Y/x^3$ with $x \in [X, 2X]$, $Y \in [Y_0, 2Y_0]$; the factor $1/\ln 16$ is its logarithmic length; $\eta$ does not enter the conclusion, see Proposition 4.)

(b) *(proved modulo (a) and one recalled theorem: equidistribution of expanding closed horocycles on the modular surface, Sarnak 1981, Zagier 1981, as applied in h145 and checked by h149)* the limit $C = \lim_{\gamma \to 0}\gamma^{-1/3}\rho(\gamma)$ exists, and therefore
$$C = c' = 2^{4/3}I/\pi^2 = 0.6925430942 .$$

So the elementary one-line integral of section 177 and the direction-phase integral $I$ of the vertex manuscript define the same number. Label of the identity: **proved modulo routine assembly and recalled inputs** (listed in Section 5); nothing remains "derived".

## 1. The two quantities being compared

Notation of h129/h133: $V(Y) = \sum_{z < x \le A}L_x(Y)$ with $L_x(Y) \in \{0, 1\}$ the strict-vertex indicator of $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$ in the lower hull, $A = \sqrt Y$, $z = Y^{0.41}$. Blocks $[X, 2X]$ with $X = Y_0^{1/3 + \eta}$, $\eta \in (0, 1/9)$ fixed. For $Y \in [Y_0, 2Y_0]$ and $x \in [X, 2X]$ put $\gamma_x(Y) = Y/x^3 \in [\Gamma/8, 2\Gamma]$ with $\Gamma = Y_0/X^3 = Y_0^{-3\eta} \to 0$.

The quantity compared is the **block mean**
$$M(Y_0) := \frac{1}{Y_0}\sum_{Y_0 \le Y < 2Y_0}\ \sum_{X < x \le 2X}L_x(Y).$$
Side (A) computes it from the vertex manuscript (directions and depth phases). Side (B) computes it from the residue parametrisation (h133) and the exact local model (h134, h135, h139). Both are exact identities about the same set of hull vertices, so the two answers are equal; comparing them gives the theorem.

## 2. Side (B): Lemma 1 (dyadic average of the residue identity; proved)

**Lemma 1.** For fixed $\eta \in (0, 1/9)$,
$$M(Y_0) = \sum_{X < x \le 2X}\frac{1}{Y_0}\int_{Y_0}^{2Y_0}\rho(Y/x^3)\,dY\ \cdot\ \bigl(1 + O(Y_0^{-1/3 + 3\eta + \varepsilon})\bigr).$$

*Proof.* Four steps, each with an explicit error, all relative to the block mean $\asymp X\rho \asymp X\,\Gamma^{1/3} \asymp Y_0^{1/3}$ (Lemma D of h139: $\rho(\gamma) \le (3/2)^{2/3}\gamma^{1/3}$; and $\rho(\gamma) \ge c_0\gamma^{1/3}$ for small $\gamma$ by the trivial lower bound $m(\beta) \ge \min(\gamma, \ldots)$, or simply by the measured $0.69\gamma^{1/3}$; the lower bound is only needed to speak of relative errors and is supplied by side (A) anyway).

(i) *Parametrisation (h133, Lemma 1; proved).* $L_x(Y) = \Phi(\alpha_x, \beta'_x; \gamma_x)$ with $\alpha_x = \{Y/x\}$, $\beta'_x = \{Y/x^2\}$, for all $x \in [X, 2X]$ except $\ll X\cdot X^2/Y$ of them (per $Y$). Relative to the block mean $\asymp Y_0^{1/3}$: $X^3/Y_0^{4/3} = Y_0^{-1/3 + 3\eta}$, which is $o(1)$ for $\eta < 1/9$. $\Phi(\alpha, \beta'; \gamma)$ is the strict-vertex indicator at $k = 0$ of the lower hull of $\{(k, \lfloor\alpha - k\beta' + k^2\gamma\rfloor) : |k| \le W\}$, $W = 1.5R + 3$, $R = 2/\sqrt\gamma$.

(ii) *The exact one-interval formula (h134, h135, h139 Theorem 1; proved, refereed h147).* $\Phi(\alpha, \beta'; \gamma) = \mathbf 1[\alpha \ge a(\beta')]$ with $1 - a(\beta') = m_W(\beta') = \min_{1 \le k \le W}(k^2\gamma + \|k\beta'\|)$, and by Lemma D the minimum is attained at $k \le (3/2)^{1/3}\gamma^{-1/3} < W$, so $m_W = m$ and $\int_0^1\!\!\int_0^1\Phi\,d\alpha\,d\beta' = \int_0^1 m(\beta')\,d\beta' = \rho(\gamma)$.

(iii) *Equidistribution of the residues for fixed $x$ (elementary).* $(\alpha_x, \beta'_x)$ is a function of $r = Y \bmod x^2$: writing $r = xi + j$ with $0 \le i, j < x$, $(\alpha_x, \beta'_x) = (j/x,\ i/x + j/x^2)$: the $x^2$ residues form a sheared $x \times x$ grid on the torus, of extreme discrepancy $O(1/x)$. As $Y$ runs over $[Y_0, 2Y_0]$, each residue class occurs $Y_0/x^2 + O(1)$ times, so the empirical measure of $(\alpha_x, \beta'_x)$ has discrepancy $O(1/x + x^2/Y_0)$. The function $\Phi(\cdot, \cdot; \gamma) = \mathbf 1[\alpha \ge a(\beta')]$ has Hardy–Krause variation $\ll 1 + \mathrm{Var}(a) \le 1 + (3/2)^{1/3}\gamma^{-1/3}$ (h139 Lemma D: $\mathrm{Var}(a) = \mathbb E|k^\ast|$-type bound; alternatively use Bound A of h135 with the strips), so by Koksma–Hlawka the average of $\Phi(\alpha_x, \beta'_x; \gamma)$ over the $Y$-range at **fixed** $\gamma$ equals $\rho(\gamma) + O(\gamma^{-1/3}(1/x + x^2/Y_0))$. Relative to $\rho \asymp \gamma^{1/3}$: $O(\gamma^{-2/3}(1/x + x^2/Y_0)) = O(Y_0^{2\eta}(Y_0^{-1/3 - \eta} + Y_0^{-1/3 + 2\eta})) = O(Y_0^{-1/3 + 4\eta})$. (A sharper count uses that $\Phi$ is a single interval in $\alpha$: for each $i$ the number of $j$ with $j/x \ge a(i/x + j/x^2)$ is $x(1 - a(i/x)) + O(1 + |a'|_{\rm loc})$ and $|a'| = |k^\ast| \le 1.145\gamma^{-1/3}$, giving relative error $O(\gamma^{-2/3}/x) = O(Y_0^{-1/3 + \eta})$; either bound suffices for $\eta < 1/12$, and for $\eta < 1/9$ take the strip bound of h135: error $2\sqrt{\mathrm{Var}(a)D}$ relative $\ll \gamma^{-1/3}\sqrt{\gamma^{-1/3}/x} = Y_0^{\eta + \eta/2 - 1/6 - \eta/2} = Y_0^{-1/6 + \eta}$.) The final exponent in the statement, $-1/3 + 3\eta$, is the one of step (i), which dominates for the bounds used.

(iv) *Variation of $\gamma$ with $Y$ at fixed $x$.* $\gamma_x(Y) = Y/x^3$ moves by $1/x$ per unit of $Y$ and by $x^2/x^3 = 1/x$ over one period of $r$. By h147 (convexity in $\gamma$), $a$ is convex piecewise linear in $\gamma$ with $|da/d\gamma| = k^{\ast 2} \le (3/2)^{2/3}\gamma^{-2/3}$, so across one residue period the vertex interval moves by $\le 1.31\gamma^{-2/3}/x \le 1.31\,Y_0^{2\eta}\,Y_0^{-1/3 - \eta} = 1.31\,Y_0^{-1/3 + \eta}$, i.e. relative to $\rho \asymp Y_0^{-\eta}$ by $O(Y_0^{-1/3 + 2\eta})$. Hence the $Y$-average of $\Phi(\alpha_x, \beta'_x; \gamma_x(Y))$ equals $\frac1{Y_0}\int_{Y_0}^{2Y_0}\rho(Y/x^3)\,dY$ up to the relative errors of (iii) and (iv). Summing over $x \in (X, 2X]$ gives the lemma. $\square$

**Lemma 1′ (the $x$-sum as a $\gamma$-integral; proved).** With $\rho(\gamma) = \gamma^{1/3}g(\gamma)$, $0 \le g \le (3/2)^{2/3}$ (Lemma D),
$$\sum_{X < x \le 2X}\frac{1}{Y_0}\int_{Y_0}^{2Y_0}\rho(Y/x^3)\,dY = \frac{1}{Y_0}\int_{Y_0}^{2Y_0}Y^{1/3}\sum_{X < x \le 2X}\frac{g(Y/x^3)}{x}\,dY,$$
and, substituting $\gamma = Y/x^3$ ($d\gamma/\gamma = -3\,dx/x$) and replacing the sum over $x$ by the integral (error $O(\sup|g|\,/X)$ per $Y$ relative to $\ln 2$, since $g(Y/x^3)/x$ has bounded variation: $g$ is Lipschitz in $\ln\gamma$ on compacts by convexity of $a$ in $\gamma$, h147),
$$= \frac{1}{Y_0}\int_{Y_0}^{2Y_0}Y^{1/3}\Bigl(\frac13\int_{Y/(8X^3)}^{Y/X^3}g(\gamma)\,\frac{d\gamma}{\gamma}\Bigr)dY\ (1 + O(1/X)).$$
Since $\frac13\int_{\Gamma_1}^{8\Gamma_1}g\,d\gamma/\gamma$ is the logarithmic mean of $g$ over a factor-$8$ range times $\ln 2$, and $Y \in [Y_0, 2Y_0]$ slides that range inside $[\Gamma/8, 2\Gamma]$, the right side is $\ln 2\cdot\bar g\cdot\frac{1}{Y_0}\int_{Y_0}^{2Y_0}Y^{1/3}dY\,(1 + o(1))$ **if** $g$ has a logarithmic mean $\bar g$ over such ranges; in general it is a weighted logarithmic average of $g$ over $[\Gamma/8, 2\Gamma]$ with a weight bounded above and below by positive constants, times $\ln 2\cdot\frac34(2^{4/3} - 1)Y_0^{1/3}$.

## 3. Side (A): Lemma 2 (the block mean law of the vertex manuscript; proved modulo routine assembly)

**Lemma 2.** For fixed $\eta \in (0, 1/9)$ and $X = Y_0^{1/3 + \eta}$,
$$M(Y_0) = c'\,\ln 2\ \frac{1}{Y_0}\int_{Y_0}^{2Y_0}Y^{1/3}\,dY\ (1 + o(1)) = c'\,\ln 2\cdot\tfrac34(2^{4/3} - 1)\,Y_0^{1/3}\,(1 + o(1)).$$

*Proof.* The manuscript's Theorem 4(a) states, for windows $[Y_1, Y_1 + H_Y]$ with $\sqrt{Y_1} \ll H_Y = o(Y_1^{2/3})$, that $\frac{1}{H_Y}\sum_Y V(Y) = \mu(Y_1)(1 + o(1))$, $\mu(Y) = c'Y^{1/3}\ln(A/z)$, with $o(1) \to 0$ as $Y_1 \to \infty$. Its proof (and that of Theorem 1 it carries over) is a sum over primitive directions $v$ grouped in angle cells $\Sigma_i$ and $\lambda$-cells, with the contribution of a cell equal to $\frac{2}{\pi^2}\int_{\Sigma_i}\kappa^{-2/3}d\sigma\int\lambda^{-1/3}P_{\rm edge}\,d\lambda\,(1 + O(\eta_{\rm cell}))$: the law is **local in the direction**. For the hyperbola arc, a direction of slope $\sigma$ is tangent at $x = \sqrt{Y/\sigma}$, and (Corollary 2) $\kappa^{1/3}ds = (2Y/x^3)^{1/3}dx$, so the directions tangent in $[X, 2X]$ contribute $c'Y^{1/3}\ln 2\,(1 + o(1))$ to the window mean of $V$. Two bookkeeping points. (α) Edges versus vertices: $\sum_{X < x \le 2X}L_x$ counts vertices with abscissa in the block, the direction sum counts edges with tangent abscissa in the block; the two differ by at most the $O(1)$ edges straddling the block ends (the hull is a convex chain; between consecutive vertices there is exactly one edge), negligible against $Y^{1/3}$. (β) The range of validity of the shift-equidistribution: Lemma 5B covers $CQ_0Y^{1/3} \le x \le \sqrt Y\min(\delta', \eta)^{1/2}/C$ with no Weil input, Lemma 5 covers $x \gg Y^{4/9}$; for fixed $\eta > 0$ the block $[X, 2X]$, $X = Y^{1/3 + \eta}$, lies in the Lemma 5B range for $Y$ large, so only the elementary input is used. Finally, average the window statement over the windows that tile $[Y_0, 2Y_0]$ (the $o(1)$ is uniform in the window position since every window has $Y_1 \ge Y_0$): $M(Y_0) = \frac{1}{Y_0}\int_{Y_0}^{2Y_0}c'Y^{1/3}\ln 2\,dY\,(1 + o(1))$. $\square$

*Label.* The manuscript labels Theorems 1 and 4 "proved modulo routine assembly"; the localisation to a block is a restriction of the direction sum, already present in the proof as the sum over cells, so Lemma 2 carries the same label. The constant $c' = 2^{1/3}C_v = 2^{4/3}I/\pi^2$ enters only through $P_{\rm edge}$ and $I$ (Lemma 0 of the manuscript: proved reduction, value computed to $3\cdot10^{-10}$).

## 4. Proposition 4 (comparison) and the proof of the Theorem

**Proposition 4 (proved modulo Lemma 2).** For every fixed $\eta \in (0, 1/9)$, with $\Gamma = Y_0^{-3\eta}$,
$$\frac{1}{Y_0}\int_{Y_0}^{2Y_0}Y^{1/3}\Bigl(\frac13\int_{Y/(8X^3)}^{Y/X^3}g(\gamma)\frac{d\gamma}{\gamma}\Bigr)dY = c'\ln 2\,\frac{1}{Y_0}\int_{Y_0}^{2Y_0}Y^{1/3}dY\,(1 + o(1)),$$
i.e. the weighted logarithmic average of $g(\gamma) = \gamma^{-1/3}\rho(\gamma)$ over $[\Gamma/8, 2\Gamma]$ tends to $c'$ as $\Gamma \to 0$. In particular, if $g$ has a limit at $0$, that limit is $c'$; and unconditionally $\liminf_{\gamma \to 0}g \le c' \le \limsup_{\gamma \to 0}g$.

*Proof.* Equate Lemma 1 (with Lemma 1′) and Lemma 2: the same $M(Y_0)$, both with relative errors $o(1)$. Divide by $\ln 2\cdot\frac34(2^{4/3} - 1)Y_0^{1/3}$. The inner $\gamma$-average is over a sliding factor-$8$ range inside $[\Gamma/8, 2\Gamma]$, weighted by $Y^{1/3}dY$ on $[Y_0, 2Y_0]$, which is a positive weight bounded above and below; the statement about $\liminf$ and $\limsup$ follows because a weighted average of $g$ over the range lies between its infimum and supremum there. Part (a) of the Theorem is this proposition written with the explicit logarithmic average: the two averages (sliding factor-$8$ weighted by $Y^{1/3}$, and the flat logarithmic average over $[\Gamma/8, 2\Gamma]$) have the same limit whenever either converges along $\Gamma \to 0$ through all values, since $g$ is bounded and the statement holds for every $\eta$, hence for every $\Gamma = Y_0^{-3\eta}$ with $Y_0 \to \infty$: every $\Gamma \to 0$ is realised, and the sliding average over $[\Gamma_1, 8\Gamma_1]$ for each $\Gamma_1 \in [\Gamma/8, \Gamma/4]$ tends to $c'$ (apply the proposition at the $Y_0$ with $Y_0/X^3 = 8\Gamma_1$ and note the $Y^{1/3}$ weight concentrates no mass: it is between $1$ and $2^{1/3}$). Hence the flat logarithmic average over $[\Gamma/8, 2\Gamma]$, a convex combination of sliding averages, tends to $c'$. $\square$

**Lemma 3 (existence of $C$; recalled theorem, verified application).** $g(\gamma) = \gamma^{-1/3}\rho(\gamma) = \int_0^1F(L_\beta)\,d\beta$ where $F(L) = \min_{0 \ne (u, w) \in L}(u^2 + |w|)$ on unimodular lattices and $\{L_\beta : \beta \in [0, 1)\}$ is the closed horocycle at height $\gamma^{2/3}$ of the modular surface (h145 step (2), checked by h149 verdict 2: matrix, determinant, horocycle identification). $F$ is continuous and bounded by $(3/2)^{2/3}$ (Minkowski). Expanding closed horocycles equidistribute to the Haar probability measure (Sarnak 1981, Zagier 1981; recalled), and bounded continuous test functions are admissible for weak convergence of probability measures. Hence $C = \lim_{\gamma \to 0}g(\gamma)$ exists and equals $\int F\,d\mu$. $\square$

**Proof of the Theorem.** (a) is Proposition 4. (b): by Lemma 3 the limit $C$ exists; by Proposition 4 every logarithmic average of $g$ over $[\Gamma/8, 2\Gamma]$ tends to $c'$; a convergent function has the same limit as its logarithmic averages; so $C = c'$. $\square$

*Remark (what the proof does not use).* Neither the $s$-average over the $p$-window nor the phase identification $(\varphi, \theta_0) \leftrightarrow (\alpha, \beta')$ of h145 step (4) is used: the two theories are compared only through the mean $M(Y_0)$, which each computes by its own proved route. The local model enters side (B) only through the exact identity $L_x = \Phi(\alpha_x, \beta'_x; \gamma_x)$ (h133) and the exact formula for $\Phi$ (h139), both refereed. The identification of h145 is thus a consequence, not an input.

*Remark (a continued-fraction route to Lemma 3, not carried out).* $m(\beta)$ is attained at a convergent denominator $q_n$ of $\beta$ with $q_n \le 1.145\gamma^{-1/3}$ (h145 Lemma CF, refereed h149), so $g(\gamma)$ is a functional of the pair $(q_n\gamma^{1/3}, q_n\|q_n\beta\|)$ for the last one or two convergents below $Q = \gamma^{-1/3}$; the joint limit law of $(q_n/Q, q_n\|q_n\beta\|)$ as $Q \to \infty$ is classical (it is the equidistribution of the Farey points $(a/q, q/Q)$ with the Gauss measure on the continued-fraction tail; e.g. via the three-distance / Farey-fraction statistics of Boca–Zaharescu type), which would give $C$ as an explicit integral without horocycles. Left open; Lemma 3 as stated suffices.

## 5. Inputs, labels, and the numerical check

| input | where | label |
|---|---|---|
| $L_x = \Phi(\alpha_x, \beta'_x; \gamma_x)$ with error $\ll X^3/Y$ per block | h133 Lemma 1 | proved (checked) |
| $\Phi = \mathbf 1[\alpha \ge a(\beta')]$, $1 - a = \min_k(k^2\gamma + \|k\beta'\|)$ | h134/h135, h139 Theorem 1 | proved, refereed h147 |
| Lemma D: $m \le (3/2)^{2/3}\gamma^{1/3}$, $|k^\ast| \le 1.145\gamma^{-1/3}$; convexity in $\gamma$, $|da/d\gamma| \le 1.31\gamma^{-2/3}$ | h139, h147 | proved, refereed |
| Koksma–Hlawka / strip bound for a sheared grid on the torus | Lemma 1 (iii) | proved (classical) |
| Block mean law $c'Y^{1/3}\ln 2$, average over integer $Y$ | vertex manuscript Theorem 4 + Corollary 2, localised; Lemma 5B | proved modulo routine assembly (manuscript's label); elementary in the range used |
| $I = 2.712521697793$, $c' = 2^{4/3}I/\pi^2$ | manuscript Lemma 0 | proved reduction, computed value ($\pm 3\cdot10^{-10}$) |
| Existence of $C$ | Sarnak 1981, Zagier 1981 via h145/h149 | recalled theorem, verified application |
| **Theorem (a): log-mean of $\gamma^{-1/3}\rho \to c'$** | this note | proved modulo routine assembly |
| **Theorem (b): $C = c'$** | this note | proved modulo routine assembly and the recalled horocycle theorem |

**Numerical check (`check_rho.py`, `check_rho.json`; computed).** Midpoint-rule integration of $m(\beta)$ with $k \le 1.2\gamma^{-1/3} + 2$ (Lemma D makes the truncation exact):

| $\gamma$ | grid | $\gamma^{-1/3}\rho(\gamma)$ | minus $c'$ |
|---|---|---|---|
| $10^{-4}$ | $4\cdot10^5$ | $0.6923341$ | $-2.1\cdot10^{-4}$ |
| $10^{-5}$ | $4\cdot10^5$ | $0.6925725$ | $+2.9\cdot10^{-5}$ |
| $10^{-6}$ | $4\cdot10^5$ | $0.6925559$ | $+1.3\cdot10^{-5}$ |
| $10^{-7}$ | $4\cdot10^5$ | $0.6925395$ | $-3.6\cdot10^{-6}$ |
| $10^{-8}$ | $2\cdot10^5$ (under-resolved: $\approx 560$ slopes on $2\cdot10^5$ cells) | $0.6926573$ | $+1.1\cdot10^{-4}$ |

The logarithmic average of $\gamma^{-1/3}\rho$ over $[\Gamma/8, 2\Gamma]$ at $\Gamma = 10^{-6}$ (nine log-spaced points, grid $2\cdot10^5$) is $0.6925435$, against $c' = 0.6925431$: difference $4\cdot10^{-7}$, the quantity of Theorem (a) directly. Earlier independent values: h145 inclusion–exclusion quadrature $0.692548$; h149 Haar Monte Carlo $0.69340 \pm 0.00068$ and direct integral $0.69255 \pm 0.00048$; h147 $0.6925437$ at $\gamma = 10^{-8}$ with a finer grid. All consistent with $C = c'$ to the precision of each method; none contradicts.

## 6. What is missing, honestly

1. "Routine assembly" of the vertex manuscript's Theorems 1 and 4 is inherited: the manuscript's own label, not strengthened here.
2. The existence of $\lim g$ rests on the recalled horocycle equidistribution; without it the theorem holds in the Cesàro form (a), which already pins the constant of the elementary integral (its $\liminf$ and $\limsup$ bracket $c'$, and every logarithmic average tends to $c'$).
3. The relative error exponents of Lemma 1 are crude ($Y_0^{-1/3 + 3\eta}$ from the parametrisation count of h133, where the measured mismatch rate is $\lesssim 10^{-3}$ per $x$); any $\eta \in (0, 1/9)$ works and a single $\eta$ suffices, so this does not affect the theorem.
4. Not a new value: the theorem identifies two existing constants; its use is that $c'$ now has an elementary definition (one integral over $\beta$ of a minimum over $k$) provably equal to the vertex-law constant, so Theorem K's constant and the vertex manuscript's constant are one number by proof, not by numerics.


---

## Referee corrections (h156, section 191 of GAP_25DEC.md; added by the main session 04:05 UTC)

1. Lemma 1: the Koksma–Hlawka step is invalid (tilted boundary, infinite Hardy–Krause variation); the direct column count is the valid argument: for fixed $i$ the count of $j$ is $x(1 - a(i/x)) + O(1 + 1.145\,\gamma^{-1/3})$, relative error $\gamma^{-2/3}/x = Y_0^{-1/3 + \eta}$; multiplicity error $x^2/Y_0$; $\gamma$-drift relative $Y_0^{-1/3 + 2\eta}$.
2. Lemma 2: the block law is not a displayed statement of the vertex manuscript (its Theorem 4 is for the band $z = Y^{0.41}$); it follows from the arc-wise structure of the proof of its Theorem 1, within Lemma 5B's range.
3. Proposition 4 / statement (a): the weight is a tent in $\ln\gamma$, $w = \frac14(\min(2, 8t)^{4/3} - \max(1, t)^{4/3})$ on $[\Gamma/8, 2\Gamma]$, mass $0.790106$, zero at both ends; (a) holds for the tent-weighted mean, not for the flat logarithmic mean (counterexample $c^{\prime} + \sin(\omega_0\ln\gamma)$).
4. Theorem (b) $C = c^{\prime}$ holds: the limit exists (horocycle equidistribution, recalled), and tent-weighted means of a convergent function converge to its limit. Label: proved modulo the routine assembly of the vertex manuscript restricted to one arc and the recalled horocycle theorem.
