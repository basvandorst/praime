# h182: referee of Theorem S (h181, section 219)

Fork h182, loops 1118–1121, 26 Dec 2026. Own code: [`ref_S.py`](ref_S.py) (output [`ref_S.json`](ref_S.json), log [`ref_S.log`](ref_S.log)), tent counts [`tents.json`](tents.json). Setting of Part A: the envelope $h_\gamma(\beta) = \min_k(k^2\gamma + \|k\beta\|)$ on a grid of $2^{22}$ points at $\gamma = 10^{-3}, 10^{-4}, 10^{-5}, 10^{-6}$. Part B: $S$ on two blocks at $Y = 10^9$.

**Summary.** The theorem's conclusion, $S = O(Y/X^2 + K_0)$ at every $Y$ modulo Lemma E, holds. Three repairs: Term I uses $\gamma_{\min}$ where $\gamma_{\max}$ (or the integrated form) is needed; Lemma J's proof counts kinks wrongly (measured $3.4$–$3.5$ per tent, not $2$) and is replaced by a periodicity argument with a proved constant $1.22/\gamma$; Lemma E is exactly the statement $|A_\gamma(\beta)| \le (\rho - \gamma)^2/2$, whose right side is attained at the edge of the $k = 1$ cell (proved as a lower bound), so the constant $0.25$ is sharp to $4$ %. An unconditional form without Lemma E, $|S| \le 3.4X^2Y^{-2/3} + O(Y/X^2) + O(1)$, is $o(\mu_{\rm block})$ for $\eta < 1/6$ and $o(\mu_{\rm band})$ by the logarithm.

## 1. Decomposition and wraps (item 1): holds

$\Phi_\gamma = h_\gamma(\{u\}) - \rho(\gamma)$ has mean zero, so $A_\gamma(u) = \int_0^u\Phi_\gamma$ is $1$-periodic and vanishes at integers; $\int_{u_{x+1}}^{u_x}\Phi = A(u_x) - A(u_{x+1})$ across wraps. $h_\gamma(0) = h_\gamma(1^-) = \gamma$, so $h(\{u\})$ is continuous across a wrap; the wrap point $\beta = 0$ is the minimum of the $k = 1$ tooth (a convex kink of jump $2$), counted among the kinks. The sign and the left-rule convention ($\Phi(u_x)$ at the right end of $[u_{x+1}, u_x]$) are consistent. **Proved.**

## 2. Summation by parts (item 2): holds, one constant wrong in direction

Boundary terms: $|A|/\Delta \le c_A\gamma^{2/3}/(2\gamma) = c_A\gamma^{-1/3}/2$: $0.44c_AK_0$ at $x = X$, $0.87c_AK_0$ at $x = 2X$; h181's $1.75c_AK_0$ for both is a valid overcount of the sharp $1.31c_AK_0$.

Term I: $\sum_x|\Delta(1/\Delta_x)| = 1/\Delta_{2X} - 1/\Delta_{X+1} = 3.5X^3/Y$ is right, but $\sup|A_{\gamma_x}| \le c_A\gamma_x^{2/3}$ is largest at $x = X$ ($\gamma_{\max}$), not at $\gamma_{\min}$ as written (the factor $1/4$ goes the wrong way). The integrated form is the right one: $\int_X^{2X}\frac{3x^2}{2Y}\,c_A\frac{Y^{2/3}}{x^2}\,dx = 1.5\,c_AXY^{-1/3} = 1.31\,c_AK_0$, not $0.76c_AK_0$. **Fix.**

Term II: $\partial_\gamma A_\gamma(u) = A'_\gamma(\{u\})$ holds ($\partial_\gamma h = k^{\ast 2}$ a.e., $\rho' = \int k^{\ast 2}$, measured $\rho'\gamma^{2/3} = 0.2284$–$0.2307 \to c'/3$). The sum $\sum_x\frac{3}{2(x-1)} \le 1.05$ is right; with $\sup|A'_{\gamma_x}| \le c_{A'}\gamma_x^{-1/3}$ integrated, $1.5c_{A'}XY^{-1/3} = 1.31c_{A'}K_0$ (h181's $1.83c_{A'}K_0$ is a valid overcount).

Total $|S_A| \le (1.31 + 1.31)c_AK_0 + 1.31c_{A'}K_0 = 0.98K_0$ with $c_A = c_{A'} = 0.25$ (h181: $1.09K_0$; the stated $1.6K_0$ holds either way). **Holds after the fix.**

## 3. Riemann term (item 3): telescoping right, Lemma J's proof wrong, conclusion right

Linear pieces: $R_x = \Delta(\Phi(u_x) - \Phi(u_{x+1}))/2$ exactly; the telescoped part is $\le \frac12(2T_0 + 3T_0\ln2) = 2.05T_0 \le 3T_0$ (with $|h_\gamma - h_{\gamma'}| \le (T_0/\gamma)|\gamma - \gamma'|$ from $k^{\ast 2}\gamma \le h \le T_0$, Lemma D). **Proved.**

Trapezoid error: a hinge of slope jump $j$ at relative position $\theta$ in a step gives exactly $j\Delta^2\theta(1 - \theta)/2 \le j\Delta^2/8$; hinges add. So $|R_x/\Delta_x - \tfrac12(\ldots)| \le (\Delta_x/8)J_x^{\rm step}$. **Proved.** Each kink lies in at most two consecutive steps because crossings move by at most $K_0\cdot3\gamma/x \ll \Delta_x$ per step. So per sweep $|E_{\rm kink}| \le (\gamma_{\max}/4)\cdot2J \le (\gamma J)/2\cdot(\gamma_{\max}/\gamma_{\min})$.

**Lemma J as written is not a proof.** It counts "as many crossings as cells", i.e. $2N$ kinks for $N$ teeth. Measured (own code): kinks $= 127, 623, 2989, 14011$ against $N = \sum_{k \le K_0}\varphi(k) = 42, 180, 882, 3984$: **$3.0$–$3.5$ kinks per tooth**. The teeth are V-pieces on intervals, and the lower envelope of segments has more pieces than teeth (Davenport–Schinzel order $3$). The bound still holds numerically ($J\gamma = 0.866$–$0.886$, i.e. $J = 0.58$–$0.59K_0^3$ against the claimed $1.013K_0^3$) because most crossings have small jumps (mean jump $0.28 \times 2K_0$).

**Repair (proved, no piece count).** $h_\gamma$ is periodic and piecewise linear, so its positive slope jumps and negative slope jumps have equal totals: $J = 2\sum(\text{positive jumps})$. A positive (convex) kink of the envelope can only be a convex kink of the active tooth itself, i.e. a tooth minimum at $j/k$ with jump $2k$ (at a crossing the envelope switches from $f$ to $g$ with $f - g$ increasing, so the slope decreases: concave). Hence
$$J_\gamma \le 2\sum_{k \le K_0}2k\varphi(k) = \frac{8}{\pi^2}K_0^3(1 + o(1)) = 0.81K_0^3 = 1.22/\gamma,$$
and unconditionally (with $\sum_{k \le K}k\varphi(k) \le K^3/3 + K^2/2$) $J_\gamma \le 2/\gamma$ for $K_0 \ge 3$. Measured $0.59K_0^3$ lies inside. Per sweep then $|E_{\rm kink}| \le 0.61(\gamma_{\max}/\gamma_{\min})$ asymptotically, $1.0$ unconditionally; $\sum_{\rm sweeps}(\gamma_{\max}/\gamma_{\min})^{2/3} \le \#\text{sweeps} + 3$ is right ($\prod r_i \le 8$ and $\prod(1 + a_i) \ge 1 + \sum a_i$). So $|E_{\rm kink}| \le 1.0(\tfrac34Y/X^2 + 5)$: h181's constant $1.0$ survives, by a different proof.

## 4. Lemma E (item 4): computed, sharp, exactly the $k = 1$ dip; a route with a logarithm

Own values (grid $2^{22}$): $\sup|A_\gamma|\gamma^{-2/3} = 0.23285, 0.23817, 0.23951, 0.23975$; $\sup|A'_\gamma|\gamma^{1/3} = 0.2339, 0.2361, 0.2373, 0.2365$; $J\gamma = 0.866, 0.871, 0.886, 0.886$; $\mathrm{TV}(h)\gamma^{1/3} = 0.408$–$0.405$. All agree with h181's table.

**Where the sup sits (new).** $\arg\max|A_\gamma| = (0.6824, 0.6902, 0.6921, 0.6925)\gamma^{1/3} = \rho - \gamma$ at all four $\gamma$, and $A_\gamma(\rho - \gamma) = -(\rho - \gamma)^2/2$ to $10^{-10}$: the supremum is the dip of the $k = 1$ cell. Proof of the lower bound: on $[0, \rho]$ the $k = 1$ tooth is active (for $k + 1 < 1.45\gamma^{-1/3}$ the tooth $(k, 1)$ has height $k^2\gamma + 1 - k\beta > \gamma + \beta$ when $\beta \le \rho = 0.69\gamma^{1/3}$; for larger $k$, $k^2\gamma \ge 2.1\gamma^{1/3} > \gamma + \rho$), so $A(\rho - \gamma) = \int_0^{\rho - \gamma}(\gamma + \beta - \rho)\,d\beta = -(\rho - \gamma)^2/2$. Hence **$\sup|A_\gamma| \ge (\rho - \gamma)^2/2 \to (c'^2/2)\gamma^{2/3} = 0.2398\gamma^{2/3}$ (proved)**, and Lemma E's $c_A = 0.25$ is sharp to $4$ %. Lemma E part 1 is therefore the clean statement: $|A_\gamma(\beta)| \le (\rho - \gamma)^2/2$ for all $\beta$ (the running integral of the Farey envelope never leaves the $k = 1$ dip's range). Likewise $\arg\max|A'| = 1.05$–$1.08\gamma^{1/3}$, just past the $k = 1$ cell's edge (half-width measured $1.00$–$1.02\gamma^{1/3}$; the edge is where the tooth $k = \gamma^{-1/3}$ crosses, at $\beta \approx \gamma^{1/3}$), with $|A'| \approx \rho'\cdot\gamma^{1/3} = 0.231\gamma^{-1/3}$: same structure. **Computed; the extremal value proved.**

**Can it be proved?** Trivially $\int_0^1|h - \rho| \le 2\rho$ (since $h \ge 0$), so $\sup|A| \le \rho = 0.69\gamma^{1/3}$ (proved; measured mean absolute deviation $0.259\gamma^{1/3}$, so $\sup|A| \le 0.13\gamma^{1/3}$ computed), a factor $\gamma^{-1/3} = K_0$ above Lemma E. The $\gamma^{2/3}$ needs cancellation between the tops and bottoms of neighbouring cells. Route (derived, not written out): at a cell boundary $A(\beta) = \sum_{\rm cells\ in\ [0,\beta]}(I_{\rm cell} - \rho\,w_{\rm cell})$; in the Farey-interval model of section 197 the excess of a cell of denominator $k$ is $e_k = w_k((k^2\gamma + T_0)/2 - \rho)$ with $w_k = 2(T_0 - k^2\gamma)/k$, and $\#\{j \le \beta k : (j, k) = 1\} = \beta\varphi(k) + O(2^{\omega(k)})$ by Möbius, so $A(\beta) = \beta\sum_k\varphi(k)e_k + O(\sum_{k \le K_0}2^{\omega(k)}|e_k|) = 0 + O(T_0\gamma\sum_k2^{\omega(k)}k) = O(\gamma^{2/3}\log K_0)$. The neighbour overlaps (measure $0.02\gamma^{1/3}$, Farey neighbours only, section 200) need the same count for pairs $(k, k')$. So **Lemma E with a logarithm, $\sup|A_\gamma| \ll \gamma^{2/3}\log(1/\gamma)$, looks provable by elementary Farey counting; the sharp constant does not.** For Theorem S the logarithm is harmless.

**Without Lemma E (proved, crude).** With $\sup|A| \le \rho$, $\sup|A'| \le \rho'$: boundary $\le 1.4X^2Y^{-2/3}$, Term I $\le 1.04X^2Y^{-2/3}$, Term II $\le 0.96X^2Y^{-2/3}$, so $|S_A| \le 3.4X^2Y^{-2/3} = 2.6K_0^2 = 3.4Y^{2\eta}$ at $X = Y^{1/3 + \eta}$. Then $|S| \le 3.4X^2Y^{-2/3} + 1.0(\tfrac34Y/X^2 + 5) + 3T_0$: $o(\mu_{\rm block})$ with saving $Y^{1/3 - 2\eta}$ for $\eta < 1/6$; at the top block ($X = \sqrt Y/2$) it is $0.85Y^{1/3}$ against $\mu_{\rm block} = 0.48Y^{1/3}$, a bounded ratio only; summed over the band $\le 1.1Y^{1/3}$ against $\mu_{\rm band} = c'Y^{1/3}\ln(A/z)$, i.e. $o(\mu_{\rm band})$ by one logarithm. With the computed mean absolute deviation ($\sup|A| \le 0.13\gamma^{1/3}$) the constant $3.4$ becomes $1.1$ and the top block's ratio $0.56$.

## 5. Numbers (item 5)

| block | points | sweeps | $K_0$ | $S$ (own) | $S$ (h181) | h181 bound | bound, fixed constants | bound, no Lemma E | $\mu_{\rm block}$ |
|---|---|---|---|---|---|---|---|---|---|
| $Y = 10^9$, $X = 11220$ | $11220$ | $5.96$ | $12.8$ | $-0.5875$ | $-0.588$ | $32.9$ | $27.5$ | $569$ | $480$ |
| $Y = 10^9$, $X = 31623$ | first $20000$ | $0.62$ | $36.2$ | $+0.1891$ | $+0.189$ | $64.8$ | $42.5$ | $4407$ | $339$ |

$\rho(\gamma_x)$ from exact envelope integrals ($2^{21}$ grid) at $70$ spline nodes per block, held-out error $\le 5.7\cdot10^{-7}$ in $\rho\gamma^{-1/3}$, total $\le 4\cdot10^{-4}$ in $S$. The two $S$ values reproduce h181 to three digits. The "no Lemma E" column uses the directive's cruder $4.4X^2Y^{-2/3}$; with section 4's $3.4$ it is $440$ and $3400$: at the top block the unconditional bound exceeds $\mu_{\rm block}$, as stated.

## 6. Verdict and labels

- Decomposition, summation by parts, telescoping, trapezoid-kink bound: **proved**; Term I constant corrected ($1.31c_AK_0$), final $|S_A| \le 0.98K_0$ with Lemma E.
- Lemma J: conclusion **proved** by the periodicity argument ($J \le 1.22/\gamma$ asymptotically, $2/\gamma$ unconditionally); h181's proof by kink count is wrong (kinks are $3.4$ per tooth, not $2$).
- Lemma E: **computed** at four decades, with the extremal value **proved** ($\sup|A_\gamma| \ge (\rho - \gamma)^2/2$, attained at the $k = 1$ cell); a proof with a logarithm by Farey counting is **derived in outline**, not written.
- Theorem S: **proved modulo Lemma E** with the stated form $|S| \le 1.0(\tfrac34Y/X^2 + 6) + 1.6K_0 + 3T_0$ (the constants survive the fixes). **Unconditionally proved**: $|S| \le 3.4X^2Y^{-2/3} + 1.0(\tfrac34Y/X^2 + 5) + 3T_0$, which is $o(\mu_{\rm block})$ for $\eta < 1/6$ with saving $Y^{1/3 - 2\eta}$ and $o(\mu_{\rm band})$ by one logarithm; only the top dyadic block keeps a bounded ratio ($\le 1.8$, computed $0.56$).
- Section 219's consequence stands: on the band $V - \sum\rho = -C_{\rm tilt} + o(\mu)$ at every $Y$, unconditionally except for the top block's constant, and with Lemma E everywhere.
