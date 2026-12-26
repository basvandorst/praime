# The single-$Y$ fluctuation of the hyperbola vertex count: reduction to one exponential sum (Theorem N)

Consolidated statement of sections 185, 188, 192–194, 201, 204–206 and 213–219 of `GAP_25DEC.md`. Sources: [`../gap/h171/NOTE.md`](../gap/h171/NOTE.md) (the three-term identity), [`../gap/h168/NOTE.md`](../gap/h168/NOTE.md) and [`../gap/h170/REPORT.md`](../gap/h170/REPORT.md) (the marginal part by Huxley's theorem, argument and referee), [`../gap/h163/REPORT.md`](../gap/h163/REPORT.md) (the coherent part by exponent pairs), [`../gap/h176/NOTE.md`](../gap/h176/NOTE.md) and [`../gap/h178/REPORT.md`](../gap/h178/REPORT.md) (where the tilted part lives; the first claim and its correction), [`../gap/h177/PROOF.md`](../gap/h177/PROOF.md) and [`../gap/h179/REPORT.md`](../gap/h179/REPORT.md) (the Fresnel decomposition into Farey cell passages, proof and referee), [`../gap/h180/NOTE.md`](../gap/h180/NOTE.md) (the narrow-passage sum written exactly, Theorem N), [`../gap/h181/PROOF.md`](../gap/h181/PROOF.md) (Theorem S, the smooth-cell piece). Companion manuscript: `THEOREM_K_26DEC.md` (the exact constant at every $Y$ on the bottom of the band).

Labels. *Proved*: complete here or in the cited source. *Proved modulo (named input)*: complete given the named recalled theorem or the named computed lemma. *Derived*: obtained by a valid argument from a statement whose own status is weaker. *Computed*: a number from a named script. *Registered*: predicted in a file with a hash before the data were seen. *Unrefereed*: proved in one fork, not yet read by a second. Which sources were refereed: h168 by h170 (own code, $Y = 10^8$); h177 by h179 (own code, $Y = 10^{11}$) and, for the localisation data, by h178 (own code, $Y = 3\cdot10^8$, $10^9$, registered); h157 (the coherent part) by h163. Unrefereed: h180 (the exact form of the narrow sum; its claims are derivations from the refereed local law plus registered numerics) and h181 (Theorem S).

## 0. Statement

Throughout, $V(Y)$ is the number of strict vertices of the lower convex hull of the points $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$ over the band $z < x \le A$, $z = \lfloor Y^{1/3}\rfloor$, $A = \lfloor\sqrt Y\rfloor$, and $L_x(Y) \in \{0, 1\}$ is the indicator that $b^+(x)$ is such a vertex, so $V(Y) = \sum_{z < x \le A}L_x(Y)$. The vertex law gives the mean $\mu(Y) = c'Y^{1/3}\ln(A/z)$, $c' = 0.692543$, at almost every $Y$ (Theorem P, `LOCATOR_THEOREMS_25DEC.md`, Section 5), with density $c'Y^{1/3}/x$ per unit $x$. A block is $X < x \le 2X$ with $X = Y^{1/3 + \eta}$, $0 \le \eta \le 1/6$; its law mean is $\mu_{\rm block} = c'Y^{1/3}\ln 2 = 0.48\,Y^{1/3}$. Local parameters at $x$: $\alpha_x = \{Y/x\}$, $\beta'_x = \{Y/x^2\}$, $\gamma_x = Y/x^3$ (on a block $\gamma \asymp Y^{-3\eta}$, varying by a factor $8$). The exact boundary function (Theorem 1 of `THEOREM_K_26DEC.md`, h139, refereed h147) is
$$a_x = 1 - h_{\gamma_x}(\beta'_x),\qquad h_\gamma(\beta) = \min_{1 \le k \le W}\bigl(k^2\gamma + \|k\beta\|\bigr),\qquad L_x = \mathbf 1[\alpha_x \ge a_x]$$
off an exceptional set of $x$ that is negligible on every block (Lemma 1 of `THEOREM_K_26DEC.md`). Lemma D (h139, refereed h147): the minimiser $k^{\ast}$ satisfies $k^{\ast} \le K_0 = 1.1447\,\gamma^{-1/3}$ and $h_\gamma \le T_0 = (3/2)^{2/3}\gamma^{1/3} = 1.3104\,\gamma^{1/3}$. The mean of $L_x$ over the torus is $\rho(\gamma) = \int_0^1h_\gamma(\beta)\,d\beta$, and $\rho(\gamma)/\gamma^{1/3} \to c'$ (Theorem C $= c'$, section 189, refereed 191). $\psi(u) = u - \lfloor u\rfloor - 1/2$, $e(t) = \exp(2\pi it)$, $\|t\|$ the distance to the nearest integer.

**What is known.** Theorem P: $V = \mu(1 + o(1))$ at almost every $Y$, hence at almost every prime. Theorem K (`THEOREM_K_26DEC.md`): the block law $\sum_{X < x \le 2X}L_x = \sum_x\rho(\gamma_x)(1 + O(Y^{-\delta'}))$ at *every* integer $Y$ for $0 \le \eta < 1/27$, proved modulo the exponent pair $(1/6, 2/3)$ and Vaaler's construction; this covers $22$ % of the band in logarithmic measure. The present manuscript is about the rest of the band, and in particular its top third $\eta > 1/9$, which no exponent pair reaches on any route (Section 7.6.6 of the companion manuscript).

**Theorem R (the reduction; proved modulo the inputs named in each line).** For every integer $Y$ and every block $X < x \le 2X$ with $(2Y)^{1/3} < X \le \sqrt Y$,
$$\sum_{X < x \le 2X}L_x(Y) - \sum_{X < x \le 2X}\rho(\gamma_x) \;=\; -\,C_{\rm nar}(Y; X) \;+\; E(Y; X),$$
where $C_{\rm nar}$ is the narrow-passage sum of Definition 4.1 below and the error satisfies
$$|E| \;\ll\; Y^{131/416 + \varepsilon} \;+\; 0.36\,Y^{5/12}X^{-1/4} \;+\; 1.0\Bigl(\tfrac34\tfrac Y{X^2} + 6\Bigr) + 1.6\,K_0 + 3\,T_0 \;+\; \#\{\text{passages}\}\cdot O(1),$$
that is, on $X = Y^{1/3 + \eta}$,
$$|E| \ll Y^{1/3 - \min(0.0184,\ \eta/4,\ 2\eta,\ 1/3 - \eta) + \varepsilon} + O(Y^{1/3})\cdot(\text{the } O(1)\text{ per passage, see Remark 4.3}).$$
The four terms come from: (i) $\sum_x\psi(Y/x) \ll Y^{131/416 + \varepsilon}$, the marginal part, *proved modulo Huxley's lattice-point theorem in its general-class form* (fallback exponent $23/73$, certain), refereed (Section 2); (ii) the resolved Fresnel passages, *derived, refereed* (Section 3); (iii) the smooth-cell piece, Theorem S, *proved modulo Lemma E* (two computed envelope constants), *unrefereed* (Section 5); (iv) the Riemann-sum remainder of the passage law, *derived*, see Remark 4.3 for its status. The coherent part of the fluctuation (the response-law sum $R$ of section 188) is not an input here: it is $o(\mu)$ at every $Y$ by classical exponent pairs (h163, section 201) but enters Theorem R only through $C_{\rm nar}$, where its small-$k$ part is the resolved sum of (ii).

**Theorem N (open; the statement equivalent to the exact constant at every $Y$ on the top of the band).** For every integer $Y$ and every block with $Y^{1/3 + \eta} \le X \le \sqrt Y$, $\eta > 0$ fixed,
$$C_{\rm nar}(Y; X) \;=\; \sum_{m \ne 0}\frac{-1}{2\pi im}\ \sum_{k_1 < k \le K_0}\ \sum_{\substack{j \bmod k\\ (j, k) = 1}}\ \sum_{n}\ w_{m,k}(j; n)\;e\bigl(2m\sqrt{Y(nk + j)/k}\bigr) \;=\; o\bigl(Y^{1/3}\bigr),$$
with $k_1 = 0.44\,\gamma^{-1/6}$, $K_0 = 1.14\,\gamma^{-1/3}$, the geometric weights $w_{m,k}(j; n) = \sum_{x \in I_{k,n,j}}e(-mjx/k)$ over the passage set $I_{k,n,j}$ (Definition 3.1), $|w| \le \min(|I|, 1/(2\|mj/k\|))$, $|I| \approx 0.88\,\gamma^{-2/3}/k$, and $n$ over the levels of the block (one or two of them at the top of the band). Any power saving over the trivial bound $\asymp 0.3$–$0.6\,Y^{1/3}\ln^2K_0$ suffices.

**Corollary (what Theorem N would give).** Theorem N on every block of the band implies $V(Y) = \mu(Y)(1 + o(1))$ at *every* integer $Y$, with the exact constant $c'$ and no exceptional set, hence at every prime; with the locator theory of `LOCATOR_THEOREMS_25DEC.md` (Theorem D and Corollary G) this is the every-prime cost law of the locator with its exact constant, the statement called 48 in `PLAN_GAP_25DEC.md`. Conversely, if the exact constant holds at every $Y$ on a block of the top third, then $C_{\rm nar} = o(Y^{1/3})$ there by Theorem R: the two statements are equivalent on the top third modulo the inputs of Theorem R.

**What is new and what is not.** The identity behind Theorem R is elementary (Section 1). The three pieces that are settled at every $Y$ were settled this night: the marginal part by a theorem outside the exponent-pair family (Section 2), the resolved passages by an explicit Fresnel law with the Voronoi phase (Section 3), the smooth-cell piece by summation by parts (Section 5). What is new in kind is the object left over: $C_{\rm nar}$ is a sum of $\asymp Y^{1/3}$ bounded terms whose phases $2m\sqrt{YN/k}$ lie in the *random regime* of exponential sums, where the derivative of the phase exceeds the length of the sum at every order (Section 4.3), weighted by additive characters modulo $k \le Y^{1/6}$. We know no method in print that bounds such a sum at a single $Y$, and Section 4.4 says why each of the standard ones stops. The data (registered, Sections 3.4 and 4.2) show square-root cancellation at every $Y$ tested.

## 1. The three-term identity (proved)

For $\alpha, a \in [0, 1)$, $\mathbf 1[\alpha \ge a] = \lfloor\alpha - a\rfloor - \lfloor\alpha\rfloor + 1 = 1 - a - \psi(\alpha - a) + \psi(\alpha)$ (check the two cases $\alpha \ge a$ and $\alpha < a$). With $a = a_x$ and $\alpha = \alpha_x = \{Y/x\}$, and since $\psi$ is $1$-periodic,
$$L_x = \bigl(1 - a_x\bigr) + \psi(Y/x) - \psi\bigl(Y/x - a_x\bigr).$$
Summing over a block and subtracting $\sum_x\rho(\gamma_x)$:
$$\sum_xL_x - \sum_x\rho(\gamma_x) = \underbrace{\sum_x\bigl[h_{\gamma_x}(\beta'_x) - \rho(\gamma_x)\bigr]}_{S} + \underbrace{\sum_x\psi(Y/x)}_{\text{marginal}} - \underbrace{\sum_x\psi(Y/x - a_x)}_{C_{\rm tilt}}.\tag{1.1}$$
The first term depends on $\beta'_x$ only (the *smooth-cell piece*); the second is the plain hyperbola sawtooth (the *marginal part*: by h152 it is the $r' = 0$ Fourier line of $L_x$, a weighted count of band divisors of $[Y, Y + 1.31Y^{1/3}]$); the third couples $\alpha_x$ and $\beta'_x$ (the *tilted part*). On the cell of $\beta'$ where the minimiser is $k$ with $k\beta' - j$ of sign $s$, $a = 1 - k^2\gamma - s(k\beta' - j)$, so the tilted term is a one-variable sawtooth $\psi(Y(x + sk)/x^2 + k^2\gamma_x)$ restricted to the cell. *Checks* (h171): identity error $6\cdot10^{-17}$ on a grid; the cell form reproduces $\sum L_x$ at $Y = 10^8$, $4000 < x \le 8000$, to $5\cdot10^{-12}$; h179 confirms the identity to $5\cdot10^{-17}$ at $Y = 10^{11}$.

*Why the split is the right one.* $\mathrm{Var}\,C_{\rm tilt} \approx 4\,\mathrm{Var}(V - \mu)$ in windows of consecutive $Y$ and $\mathrm{corr}(\text{marginal}, C_{\rm tilt}) = -0.955$ (h170): the Poisson sawtooth of the divisor count is cancelled by the tilted part, and $V - \mu$ is their small sum. So Theorem R is not a decomposition into small pieces; it isolates, in $C_{\rm nar}$, the only piece for which no bound exists, after proving that the rest is small on its own. At $Y = 10^{11}$, $X = 1.2\cdot10^5$: $V - \sum\rho = -10.5$, $S = +0.42$, marginal $= -213.9$, $C_{\rm tilt} = -203.0$ (h179).

## 2. The marginal part and Huxley's theorem (proved modulo the recalled theorem; refereed)

**Proposition 2.1.** For every integer $Y$ and every block $X \le \sqrt Y$, $\sum_{X < x \le 2X}\psi(Y/x) \ll Y^{131/416 + \varepsilon}$, with an absolute implied constant (depending on $\varepsilon$).

*Input (recalled).* Huxley, *Exponential sums and lattice points III*, Proc. London Math. Soc. (3) 87 (2003), 591–609, gives the lattice-point discrepancy of a smooth convex curve of maximal radius of curvature $R$ as $O(R^{131/208}(\log R)^\Lambda)$, hence $\Delta(Y) \ll Y^{131/416 + \varepsilon}$ for the divisor problem; the method bounds $\sum_{M < m \le M_2 \le 2M}\psi(TF(m/M))$ for $F$ in a class defined by bounds and non-vanishing of the first few derivatives, uniformly over the class, and the divisor-problem proof uses it blockwise with $TM = Y$ on every dyadic block of $x \le \sqrt Y$. The web check of the main session (section 205) confirms the paper and the exponent $131/208$; the general-class form is recalled with confidence $0.9$ by the referee h170, and the 1993 exponent $23/73 = 0.31507$ (papers I–II) is certain. Both are below $1/3$ (savings $0.01843$ and $0.01826$), so nothing below depends on which.

*Use in Theorem R.* In (1.1) the marginal part enters as it stands: one sawtooth sum per block with weights $1$, exactly the object of Huxley's theorem; summing $O(\log Y)$ blocks over the band costs a logarithm. (h168 had reached the same bound through the slice decomposition $M = \sum_x\bar F_{\gamma_x}(1 - \alpha_x)$ of the $r' = 0$ line, with an Abel step in $x$ of total variation $1.80$ per block that the referee h170 wrote out, and an $O(d(Y))$ for the divisors $x \mid Y$; in the three-term form of Section 1 that route is not needed.) **Label: proved modulo Huxley's theorem (general-class form, or the 1993 form with $23/73$).**

*Why exponent pairs do not do this.* A pair $(k, l)$ applied to the Fourier expansion of $\psi(Y/x)$ needs $k + 3l < 2$ to beat $Y^{1/3}$ on the top block; $(1/6, 2/3)$ gives $Y^{5/14}$, and no known pair satisfies the condition (h168). Huxley's method is not an exponent pair; this is the first every-$Y$ result on the band outside that family.

## 3. The Farey cell passages (partition proved; local law proved; closed form derived and confirmed)

### 3.1 The partition (proved as a labelling)

**Definition 3.1.** For $x$ in a block let $k = k_x$ be the minimiser of $k^2\gamma_x + \|k\beta'_x\|$ (ties have measure zero), $j = \mathrm{round}(k\beta'_x) \bmod k$ and $n = \mathrm{round}(Y/x^2 - j/k)$. The *passage* $(k, n, j)$ is the set $I_{k,n,j}$ of all $x$ in the block with this label; its *level* is $L = n + j/k$, its *crossing* is $x_\ast = \sqrt{Y/L}$ (where $Y/x^2 = L$), and $\gamma_\ast = Y/x_\ast^3$. The *passage sum* is $B_{k,n,j} = \sum_{x \in I_{k,n,j}}\psi(Y/x - a_x)$, so that $C_{\rm tilt} = \sum B_{k,n,j}$ exactly (a regrouping; h177 checked $10^{-9}$, h179 $4\cdot10^{-14}$).

A passage is the set of $x$ at which $\{Y/x^2\}$ lies in the Farey cell of $j/k$ at level $K_0$ (the minimiser cell of h159, Section 7.6 of the companion manuscript), which has half-width $(T_0 - k^2\gamma)/k$ in $\beta'$; since $d(Y/x^2)/dx = -2\gamma$, the passage has half-length $T_k \approx (T_0 - k^2\gamma)/(2k\gamma) \approx 0.44\,\gamma^{-2/3}/k$ in $x$ and $|I| \approx 0.88\,\gamma^{-2/3}/k$ points. **The passage sets are not always intervals** (h179): $5$–$10$ % of the labels occur in two or three disjoint runs, because the minimiser set of $k$ near $j/k$ is an intersection of "$k$ beats $k'$" conditions and a larger $k'$ can win on a short sub-run. Everything below treats $I_{k,n,j}$ as a union of at most three intervals.

*Counts.* The number of passages per block is $\sum_{k \le K_0}\varphi(k)$ per sweep of $Y/x^2$ through a unit interval, times the number of sweeps $S = \tfrac34Y/X^2$ (the range of $Y/x^2$ over the block): $(3/\pi^2)K_0^2\cdot\tfrac34Y/X^2 = 0.30\,Y^{1/3}$ by the Farey count with $K_0^2 = 1.31\,X^2Y^{-2/3}$, independent of $X$. Measured: $0.32$, $0.31$ ($Y = 10^{12}$, h177), $0.43$–$0.45$ ($Y = 10^{11}$, h179), $0.44$ ($Y = 10^{10}$, h180): the asymptotic constant is not yet reached at these sizes, the order $Y^{1/3}$ is. **Label: count derived; constant computed.**

### 3.2 The local law with the Voronoi phase (proved, with explicit errors; refereed)

**Proposition 3.2.** On the passage $(k, n, j)$, with $t = x - x_\ast$,
$$\frac Yx - a_x \;\equiv\; c_0 - \frac jk\,x + \gamma_\ast t^2 + k^2\gamma_\ast + 2k\gamma_\ast|t| \pmod 1,\qquad c_0 = \bigl\{2\sqrt{YL}\bigr\} = \Bigl\{2\sqrt{Y(nk + j)/k}\Bigr\},$$
up to an error $O(\gamma t^3/x + k\gamma t^2/x)$, which is $o(1)$ on the whole passage for $x \ge Y^{1/3}$ (on the Fresnel zone $|t| \le 3\gamma_\ast^{-1/2}$ it is $O(\sqrt{x/Y}) + O(k/x)$).

*Proof.* Taylor at $x_\ast$: $Y/x = Y/x_\ast - Lt + \gamma_\ast t^2 - \gamma_\ast t^3/x_\ast + \dots$ and $Y/x^2 = L - 2\gamma_\ast t + 3\gamma_\ast t^2/x_\ast - \dots$, using $Y/x_\ast^2 = L$. On the cell, $\|k\beta'\| = k|Y/x^2 - L| + (\text{integer}) = 2k\gamma_\ast|t| + O(k\gamma t^2/x)$ and $a_x = 1 - k^2\gamma_x - \|k\beta'_x\|$ (Theorem 1 of the companion manuscript on the cell of $k$). So $Y/x - a_x \equiv Y/x_\ast - Lt + \gamma_\ast t^2 + k^2\gamma_\ast + 2k\gamma_\ast|t|$ up to the stated error (the difference $k^2(\gamma_x - \gamma_\ast)$ is $O(k^2\gamma t/x)$, smaller still). Now $Y/x_\ast = Lx_\ast = \sqrt{YL}$ and $Lt = Lx - Lx_\ast$, hence
$$\frac Y{x_\ast} - Lt = 2Lx_\ast - Lx = 2\sqrt{YL} - nx - \frac jk x \equiv 2\sqrt{YL} - \frac jk x \pmod 1,$$
because $nx$ is an integer. $\square$

The factor $2$ in $c_0$ is the point: the first registration of h177 used $c_0 = \{Y/x_\ast\}$ and was refuted (median phase error $57$ %); the corrected law has median error $0.025$ with slope $1.001$ and correlation $0.9999$ over $24$ crossings of denominator $1$ at $Y = 10^{12}$, and median errors $0.000$, $0.005$, $0.021$ on three blocks at $Y = 10^{11}$ against $0.27$, $0.41$, $0.23$ for $\{Y/x_\ast\}$ (h179). The base phase $2\sqrt{YL}$ with $L = (nk + j)/k$ is the phase of the Voronoi summation formula for the divisor problem and of the response-law sum $R(Y) = \sum_na_ne(2\sqrt{n(Y + 1)})$ of section 188: the tilted part is a Voronoi-type sum sampled at the Farey points $L$.

### 3.3 The closed form on a passage (derived; confirmed in the resolved regime)

Within the residue class $\rho = x \bmod k$ the term $-(j/k)x$ is a constant $-j\rho/k$ and the remaining phase is $c_0 - j\rho/k + \gamma_\ast(|t| + k)^2 + O(k^2\gamma)$ ($2k\gamma|t| + k^2\gamma$ completes the square). The class is an arithmetic progression of step $k$ in $t$, so in the scaled variable $v = \sqrt{\gamma_\ast}\,t$ its step is $k\sqrt{\gamma_\ast} \ll 1$ (true for all $k \le K_0$ since $K_0\sqrt\gamma = 1.14\gamma^{1/6}$), and the Riemann sum gives
$$\sum_{x \in \text{class }\rho}\psi(\cdot) = \frac{\gamma_\ast^{-1/2}}{k}\,F_V(c_0 - j\rho/k) + O(1),\qquad F_V(c) = \int_{-V}^{V}\psi(c + v^2)\,dv,\quad V = \sqrt{\gamma_\ast}\,T_k \approx 0.44\,\gamma^{-1/6}/k.$$
Summing the $k$ classes,
$$B_{k,n,j} = \frac{\gamma_\ast^{-1/2}}{k}\sum_{\rho = 0}^{k - 1}F_V\bigl(c_0 - j\rho/k\bigr) + O(k).\tag{3.1}$$
For $V \to \infty$, $F_V \to F$ with
$$F(c) = \int_{\mathbb R}\psi(c + u^2)\,du = -\frac{1}{\pi\sqrt2}\sum_{m \ge 1}\frac{\sin 2\pi(mc + 1/8)}{m^{3/2}},\qquad \hat F(m) = -\frac{e(\operatorname{sgn}(m)/8)}{2\pi im\sqrt{2|m|}},$$
from $\psi(v) = -\sum_{m \ne 0}e(mv)/(2\pi im)$ and the Fresnel integral $\int e(mu^2)\,du = e(\pm1/8)/\sqrt{2|m|}$. Its root mean square over $c$ is $\mathrm{rms}\,F = \frac{1}{\pi\sqrt2}\sqrt{\zeta(3)/2} = 0.17449$ and $\max|F| = 0.416$ (h179; $0.588$ is a valid bound). Since $\gcd(j, k) = 1$ the phases $c_0 - j\rho/k$ run through the $k$-th roots of unity, so $\frac1k\sum_\rho F(c_0 - j\rho/k) = \sum_{l \ne 0}\hat F(lk)e(lkc_0) = k^{-3/2}F(kc_0)$: on a *resolved* passage
$$B_{k,n,j} = \gamma_\ast^{-1/2}\,k^{-3/2}\,F(kc_0) + O(k),\qquad kc_0 = \bigl\{2\sqrt{Yk(nk + j)}\bigr\}.\tag{3.2}$$

*Confirmation* (h177 at $Y = 10^{12}$, h179 at $Y = 10^{11}$, h178 at $3\cdot10^8$ and $10^9$, all registered): correlation of (3.1) with the measured passage sums $0.995$–$1.000$ for $k = 1, 2$, $0.96$–$0.98$ for $k = 3, 5$ when $V \ge 0.67$; the rms of the $k = 1$ bumps divided by $\gamma_\ast^{-1/2}$ is $0.163$–$0.337$ across eight blocks against the predicted $0.1745$ (the bumps include the truncation at finite $V$); the law is dead below $V \approx 0.5$ (correlation $0.02$, $-0.2$). **Label: derived; the $O(k)$ is the Riemann-sum remainder of a function of bounded variation, not written out (Remark 4.3).**

### 3.4 Two regimes (derived; counts computed)

The Fresnel zone $|v| \lesssim 1$ fits inside the passage iff $V_k \ge 1$, i.e. $k \le k_1 = 0.44\,\gamma^{-1/6}$: these are the *resolved* passages, obeying (3.2). For $k > k_1$ the passage is shorter than the Fresnel zone, for $k > 0.82K_0$ shorter than $k$ (the classes are not populated), and the passage sum is a short sum of $\psi$ along the rational rotation $j/k$ with rms $\approx 1$ (measured $0.5$–$1.6$, rising with $X$): the *narrow* passages.

**Proposition 3.3 (the resolved part is small).** With $|F| \le 0.59$, $\varphi(k)$ passages of denominator $k$ per sweep and $S = \tfrac34Y/X^2$ sweeps,
$$\Bigl|\sum_{k \le k_1}\sum_{n, j}B_{k,n,j}\Bigr| \le \tfrac34\cdot0.59\cdot\frac6{\pi^2}\cdot2k_1^{1/2}\cdot\frac Y{X^2}\,\gamma^{-1/2} + O(\#) = 0.36\,Y^{5/12}X^{-1/4} + O(\#) = 0.36\,Y^{1/3 - \eta/4} + O(\#)$$
at $X = Y^{1/3 + \eta}$, where $\#$ is the number of resolved passages times the $O(k)$ of (3.2). So the resolved part is $o(\mu_{\rm block})$ on the whole band above the bottom, by the trivial bound, with saving $Y^{-\eta/4}$ ($Y^{-1/24}$ at the top). *Arithmetic checked by h179.* The resolved sum is the response-law sum of section 188 restricted to $k \le k_1$, with the explicit smooth amplitude $x_\ast^{3/2}Y^{-1/2}k^{-3/2}$; it needs no cancellation.

*The narrow passages carry the block.* Their number is the full count of Section 3.1 minus $O(k_1^2S)$, i.e. $\asymp 0.3$–$0.45\,Y^{1/3}$, each of rms $\approx 1$ and individually bounded only by the discrepancy of the rotation $j/k$ over $|I|$ terms, whose average over $j$ is $\asymp\ln^2k$. Trivial total: $\asymp 0.3\,Y^{1/3}\ln^2K_0$, of the order of $\mu_{\rm block} = 0.48\,Y^{1/3}$ and above it for large $Y$. Measured (h177, h180): $\sum|B|$ over the narrow passages is $0.29$–$0.76$ of $\mu_{\rm block}$ at $Y = 10^{10}$–$10^{12}$, while the *net* narrow sums are $-43$, $-2.5$ ($2700$–$2900$ passages), $-52.9$, $-17.4$ ($955$ passages, $\sqrt{\sum B^2} = 32$): square-root size at every $Y$ tested.

*What this corrects.* Section 213 of the log had claimed, from three blocks at $Y = 10^8$ where the $k = 1$ passages happened to dominate, that the trivial bound over the Fresnel bumps gives $o(\mu)$ on the whole band. The registered referee h178 (six blocks, $Y = 3\cdot10^8$, $10^9$) found the $k = 1$ share to be $0.16$–$0.50$ with the cells $k = 2, \dots, 6$ as large and no visible decay; h177 and h179 confirm. The claim was withdrawn (section 214); what survives is Proposition 3.3 for the resolved passages only.

## 4. The narrow sum (exact form derived; the random regime)

### 4.1 Exact form

**Definition 4.1.** $C_{\rm nar}(Y; X) = \sum_{k_1 < k \le K_0}\sum_{n, j}B_{k,n,j}$, the sum of the narrow passage sums of the block.

**Proposition 4.2 (h180, derived from Proposition 3.2).** On a narrow passage the correction $q(t) = \gamma_\ast t^2 + k^2\gamma_\ast + 2k\gamma_\ast|t|$ satisfies $\max q \le T_0 + 0.43/(k^2\gamma^{1/3}) \le 3.5\,\gamma^{1/3} = O(1/K_0)$ (the cell half-width gives $t_{\max} = (T_0 - k^2\gamma)/(2k\gamma)$, and $k \ge k_1$ makes the last term $\le 2.2\gamma^{1/3}$). Expanding $\psi$ in its Fourier series,
$$B_{k,n,j} = \sum_{m \ne 0}\frac{-e(mc_0)}{2\pi im}\,G_m(I_{k,n,j}, j/k) + E_q,\qquad G_m(I, j/k) = \sum_{x \in I}e(-mjx/k),$$
with $|G_m| \le \min(|I|, 1/(2\|mj/k\|))$, and $|E_q| \le 2M|I|\max q + O(|I|/M + 1) = O(|I|\gamma^{1/6}) + O(1)$ on truncating the series at $|m| \le M = \gamma^{-1/6}$: $o(1)$ per point of the passage. $G_m$ depends on $j$ only through $mj \bmod k$ and on the end points of $I$, not on $c_0$. Hence
$$C_{\rm nar} = \sum_{m \ne 0}\frac{-1}{2\pi im}\sum_{k_1 < k \le K_0}\ \sum_{j \bmod k}^{\ast}\ \sum_ne\bigl(2m\sqrt{Y(nk + j)/k}\bigr)\,G_m(I_{k,n,j}, j/k) \;+\; \sum E_q,$$
the sum of Theorem N. **Label: derived (error bookkeeping explicit; the $O(1)$ per passage is that of (3.1)).**

*The $n$-sum carries no structure at the top of the band.* $L$ runs over $[Y/(4X^2), Y/X^2]$, of length $S = \tfrac34Y/X^2$: at $X = \sqrt Y$ there is at most one level $n$ per $(k, j)$, at $X = Y^{0.48}$ at most two. Where several levels exist, the phase $f(n) = 2m\sqrt{Y(n + j/k)}$ has $f'(n) = m\sqrt{Y/L} \approx mX \gg 1$, so the $n$-sum is not a van der Corput sum, and its Poisson dual is the $x$-sum we started from (Voronoi self-duality, section 188). So at the top of the band $C_{\rm nar}$ is the $(k, j)$ sum alone: with $N = nk + j$ running over the $\varphi(k)$ residues coprime to $k$ in one interval of length $k$,
$$C_{\rm nar} \approx \sum_{m \ne 0}\frac{-1}{2\pi im}\sum_{k_1 < k \le K_0}\ \sum_{N}^{\ast}w_{m,k}(N \bmod k)\,e\bigl(2m\sqrt{YN/k}\bigr),\qquad w_{m,k}(j) = G_m(I_{k,j}, j/k).$$

### 4.2 What the data show (computed; registered)

h180 at $Y = 10^{10}$, blocks $X = Y^{0.48}$ and $Y^{0.5}$, predictions registered at 05:48:12 UTC before the run:

| | $X = 63\,096$ | $X = 10^5$ |
|---|---|---|
| passages, of which narrow | $960$, $955$ | $961$, $956$ |
| $K_0$, $k_1$ at the block centre | $50.1$, $2.9$ | $79.4$, $3.7$ |
| $C_{\rm tilt}$ | $-137.7$ | $-91.1$ |
| resolved: net, $\sum\lvert B\rvert$ | $-84.8$, $173.6$ | $-73.7$, $150.3$ |
| narrow: net, $\sum\lvert B\rvert$, $\sqrt{\sum B^2}$, rms | $-52.9$, $660$, $32.5$, $1.05$ | $-17.4$, $637$, $32.1$, $1.04$ |
| narrow $\sum\lvert B\rvert/\mu_{\rm block}$ | $0.64$ | $0.62$ |
| share of $\sum B^2$ in the harmonics $m = \pm1$ | $0.35$ | $0.16$ |
| random-regime test: $k$ tested; fraction with $\lvert\sum_jG_1e(c_0)\rvert/\sqrt{\sum_j\lvert G_1\rvert^2} \in [0.3, 3]$; median | $26$; $0.81$; $0.84$ | $41$; $0.95$; $1.02$ |

Verdicts: the random-regime prediction holds (the per-$k$ sums over $j$ have square-root size); the net narrow sums are $1.6$ and $0.5$ standard deviations of their own square sum (holds); the first harmonic is not dominant (prediction failed: a narrow passage of $|I| \approx k$ points along $j/k$ is near a full period, where the $m = \pm1$ geometric sums are small and the harmonics with $\|mj/k\| \lesssim 1/|I|$ carry the sum); the count constant $0.44$ against the predicted $0.30$ (failed, order right). The referee h163 of the response-law model had estimated the arithmetic remainder of that model, which is this sum in the model's terms, at $0.010\,\mu$; the data here give $\approx 0.03\,\mu_{\rm block}$; provable: $\le 0.64\,\mu_{\rm block}$.

### 4.3 Remark on the $O(1)$ per passage

The closed form (3.1) carries a Riemann-sum remainder $O(1)$ per residue class, $O(k)$ per passage, which over $\asymp Y^{1/3}$ passages is of the order of $\mu$ itself if taken at face value. It does not enter Theorem R as a separate error: the narrow sum $C_{\rm nar}$ is defined as the exact sum of the exact passage sums (Definition 4.1), and Proposition 4.2 writes it exactly up to $\sum E_q$, which is $o(1)$ per point, hence $o(X)$ per block, and $o(Y^{1/3})$ once $E_q$ is summed with the bound $O(|I|\gamma^{1/6}) + O(1)$ per passage: $\sum|I|\gamma^{1/6} = X\gamma^{1/6} = o(X)$ is *not* $o(Y^{1/3})$ on the top of the band ($X\gamma^{1/6} = X^{1/2}Y^{1/6}$, which is $Y^{5/12}$ at $X = \sqrt Y$). So the honest form of Theorem R on the top of the band takes $C_{\rm nar}$ as the exact sum of passage sums and leaves the Fourier form of Proposition 4.2 as the structural description, with the truncation $M$ to be chosen passage by passage ($M$ larger on longer passages: with $M = (\max q)^{-1/2}|I|^{-1/2}$ one gets $E_q = O(\sqrt{|I|\max q}) = O(\sqrt{|I|}\gamma^{1/6})$ per passage, whose sum over the passages of the block is $O(\sqrt{X\cdot\#}\,\gamma^{1/6}) = O(Y^{1/3 - \eta/2 + 1/12 - \eta/2})$, below $Y^{1/3}$ for $\eta > 1/12$; a sharper bookkeeping is routine but has not been written). The resolved part's $O(k)$ per passage is harmless: $\sum_{k \le k_1}\varphi(k)kS \ll k_1^3S = o(Y^{1/3})$. **Status: the exact reduction holds with $C_{\rm nar}$ defined as the exact narrow sum; the Fourier form holds with an error that is written out only for $\eta > 1/12$.**

### 4.4 The random regime: why no known method applies (derived, negative)

Fix $m$ and $k \approx K_0 \approx Y^{1/6}$ (at the top of the band). The $j$-sum of Theorem N is $\sum_{N \in [nk, nk + k)}w(N)\,e(g(N))$ with $g(N) = 2m\sqrt{YN/k}$, i.e. $g(N) = m\sqrt Y\,\phi(N/k)$ with $\phi(u) = 2\sqrt u$ smooth on the unit interval $u \in [n, n + 1)$ and the prefactor $m\sqrt Y$. Hence
$$g^{(d)}(N)\,k^d \asymp m\sqrt Y\quad\text{for every fixed order } d \ge 1,$$
so $g' \approx mY^{1/3} \gg k$, $g'' \approx \tfrac m2Y^{1/6} \gg 1$, and the $d$-th derivative times the $d$-th power of the length never drops to the length. Consequences:

- *Van der Corput's $d$-th derivative tests* need $g^{(d)}k^d \lesssim k$: never. The second-derivative test gives $k\sqrt{g''} + 1/\sqrt{g''} \approx Y^{1/4} \gg k$.
- *Weyl differencing* of order $d$ replaces $g$ by a $d$-th difference of size $g^{(d)}h^d \approx m\sqrt Y(h/k)^d$, which is $\gg k$ for every $h \ge 1$ and every $d$. The Taylor route, a quadratic Weyl sum with coefficient $\beta(k) = C/k^2$, $C \approx \tfrac m4\sqrt Y$, whose equidistribution over $k \sim K_0$ *is* provable by the second-derivative test in $k$ (since $6C/k^4 \approx Y^{-1/6}$), fails because the cubic and all higher Taylor terms are of size $\sqrt Y(j/k)^d$, not small.
- *Exponent pairs* need $g' \le$ length: $g' \approx Y^{1/3} \gg Y^{1/6}$; any pair $(p, q)$ gives $(g')^pk^q \ge k^{p + q} \ge k$.
- *The B-process (Poisson)* turns the $k$ terms into $|g''|k \approx mY^{1/3}/4 \gg k$ dual terms: longer than the original. Its dual *is* the $x$-side of the passage, i.e. the geometric sum $G_m$, which has no further cancellation to give: Voronoi self-duality.
- *Kloosterman-type methods* do not apply: expanding $w_{m,k}(j) = \sum_{x \in I}e(-mjx/k)$ gives, per $(m, k)$, a sum over $j \bmod k$ of an additive character $e(-mjx/k)$ times the phase $e(2m\sqrt{Y(nk + j)/k})$; no multiplicative inverse appears, the arithmetic is only coprimality and the character, and the phase is not polynomial in $j$.
- *Lattice-point methods* (Huxley's) treat one sawtooth $\psi(f(x))$ through the geometry of one curve; the tilted part is $K_0$ different sawtooths on disjoint Bohr sets, and applied line by line Huxley's exponent gives only $\eta < 1/3 - 131/416 \approx 1/54$ (h171), weaker than Theorem K.
- *Large sieve and mean squares over the Fourier box* (sections 209–213 of the log): the mean square of $\sum_xe(rY/x + RY/x^2)$ over the box is its diagonal to $1$ % (registered, h175), but as a bound on the narrow sum it loses a factor $10^5$–$10^7$ (h176), because the weights $w_k$ are not flat over the box.
- *Averaging* over $Y$ is what every mean-value method uses (the variance law of section 179, the sixth moment of section 204); the single-$Y$ statement forbids it, and the sixth-moment route is circular (one bad $Y$ inflates the dyadic sixth moment by $150\ell^3$, h168).

The part $k \le K_0^{3/4} = Y^{1/8}$ of the narrow sum is negligible trivially: $\sum_{k \le Y^{1/8}}\varphi(k)\cdot O(\log) \ll Y^{1/4}\log Y$. So Theorem N is a statement about $k \in [Y^{1/8}, Y^{1/6}]$ alone, where the phases are in the random regime for every $k$.

*The analogy.* The untruncated Voronoi series $\sum_nd(n)n^{-3/4}\cos(4\pi\sqrt{nY} - \pi/4)$ of the divisor problem has no pointwise bound; $\Delta(Y)$ is bounded through the $x$-side (the sawtooth sum, Huxley), never through the $n$-side. Here the $x$-side of each passage is already exhausted (it is the geometric sum $G_m$), and the phases $c_0(k, j) = \{2\sqrt{Y(nk + j)/k}\}$ *across* passages are the $n$-side of a Voronoi-type series sampled at Farey points, with the sampling weights $G_m$. That is the object of Theorem N.

## 5. Theorem S: the smooth-cell piece (proved modulo Lemma E; unrefereed)

**Theorem S (h181).** For every integer $Y$ and every block $X < x \le 2X$ with $(2Y)^{1/3} < X \le \sqrt Y$,
$$|S| = \Bigl|\sum_x\bigl[h_{\gamma_x}(\beta'_x) - \rho(\gamma_x)\bigr]\Bigr| \le 1.0\Bigl(\tfrac34\frac Y{X^2} + 6\Bigr) + 1.6\,K_0 + 3\,T_0,\qquad K_0 = 1.1447\,XY^{-1/3}.$$
On the band this is $\ll Y^{\max(\eta,\ 1/3 - 2\eta)}$, so $S = o(\mu_{\rm block})$ at every $Y$ on the whole band with saving $Y^{-\min(2\eta, 1/3 - \eta)}$ (worst $Y^{-2/9}$ at $\eta = 1/9$). Koksma's inequality, which the referee h179 had cited, gives only $\eta < 2/21$.

*Proof sketch (every step written in h181).* Parametrise by $u_x = Y/x^2$, decreasing in $x$ with steps $\Delta_x = 2\gamma_x(1 + \theta_x/x)$, $|\theta_x| \le 1$, $\Delta_x < 1$ for $x > (2Y)^{1/3}$; a *sweep* is a maximal run with $u_x \in [n, n + 1)$, and the block has at most $\tfrac34Y/X^2 + 2$ of them. Extend $\Phi_\gamma(u) = h_\gamma(\{u\}) - \rho(\gamma)$ periodically; its antiderivative $A_\gamma(u) = \int_0^u\Phi_\gamma$ is periodic (mean zero), continuous and vanishes at integers, so $\int_{u_{x+1}}^{u_x}\Phi_\gamma = A_\gamma(u_x) - A_\gamma(u_{x+1})$ across wraps. Write $\Phi_{\gamma_x}(u_x)\Delta_x = [A_{\gamma_x}(u_x) - A_{\gamma_x}(u_{x+1})] + R_x$, divide by $\Delta_x$ and sum: $S = S_A + S_R$.

(i) $S_A$ by summation by parts: two boundary terms $\le 1.75\,c_AK_0$; the variation of $1/\Delta_x$ (monotone, total $\le 3.5X^3/Y$) against $\sup|A| \le c_A\gamma_{\min}^{2/3}$ gives $0.76\,c_AK_0$; the $\gamma$-drift $A_{\gamma_x} - A_{\gamma_{x-1}}$, through $\partial_\gamma h_\gamma = k^{\ast 2}$ almost everywhere, gives $1.83\,c_{A'}K_0$. Total $|S_A| \le (2.51c_A + 1.83c_{A'})K_0$.

(ii) $S_R$: on a step where $\Phi$ is linear, $R_x/\Delta_x = \tfrac12(h(\beta'_x) - h(\beta'_{x+1}))$ exactly, and these telescope to $\le 3T_0$ including the $\gamma$-drift (Lemma D: $k^{\ast 2}\gamma \le h \le T_0$). Only the kinks of $h_\gamma$ remain, with trapezoid error $\le (\Delta_x/8)\times$(slope jumps in the step). **Lemma J (proved):** the total slope jump of $h_\gamma$ over one period is $J_\gamma \le \sum_{k \le K_0}2k\varphi(k) + 2K_0\sum_{k \le K_0}\varphi(k) \le 1.013\,K_0^3 = 1.52/\gamma$ (measured $0.87$–$0.89/\gamma$). Each kink is met in at most two consecutive steps, so the kinks cost $\le 0.91(\gamma_{\max}/\gamma_{\min})^{2/3}$ per sweep, and $\le 1.0(\tfrac34Y/X^2 + 6)$ per block.

**Lemma E (computed; the only unproved input).** With $A'_\gamma(\beta) = \int_0^\beta(k^{\ast 2} - \rho')$, $\rho' = \int_0^1k^{\ast 2}$: $\sup_\beta|A_\gamma| \le c_A\gamma^{2/3}$ and $\sup_\beta|A'_\gamma| \le c_{A'}\gamma^{-1/3}$ with $c_A = c_{A'} = 0.25$. Measured at $\gamma = 10^{-3}, 10^{-4}, 10^{-5}, 10^{-6}$: $0.2329, 0.2382, 0.2395, 0.2398$ and $0.2339, 0.2361, 0.2373, 0.2365$, no drift over three decades. Lemma E says that the running mean of the Farey envelope $h_\gamma$ converges to its average at relative rate $\gamma^{1/3} = O(1/K_0)$. Without it (trivial $|A| \le T_0$, $|A'| \le K_0^2$) the bound degrades to $\asymp K_0^2 \asymp Y^{1/3}$ at the top of the band, so Lemma E is essential and is what a referee should attack: prove $\sup_\beta|\int_0^\beta(h_\gamma - \rho)| \ll \gamma^{2/3}$ from the Farey structure of the envelope (the largest cell, $k = 1$ around $\beta = 0$, alone gives $A(T_0) = T_0(T_0/2 - \rho) = -0.05\,\gamma^{2/3}$).

*Numerical check* (`check_S.py`, exact $S$ with $\rho(\gamma_x)$ from exact envelope integrals): $S = +0.04, -0.27, +0.39, +0.06$ at $Y = 10^8$ and $-1.05, -0.55, -0.59, +0.19$ at $Y = 10^9$, for $X = Y^{0.36}, Y^{0.40}, Y^{0.45}, Y^{0.50}$, against bounds $17$–$102$ and $\mu_{\rm block} = 223$–$480$; h179 measured $-0.25, +0.42, -0.29$ at $Y = 10^{11}$. The actual $S$ is $O(1)$: the $K_0$ terms of the bound are far from sharp.

## 6. What is proved, what is open

### 6.1 Assembly of Theorem R

From (1.1): $\sum_xL_x - \sum_x\rho(\gamma_x) = S + \sum_x\psi(Y/x) - C_{\rm res} - C_{\rm nar}$ with $C_{\rm tilt} = C_{\rm res} + C_{\rm nar}$ split at $k_1$. Theorem S bounds $S$; Proposition 2.1 bounds the marginal part; Proposition 3.3 bounds $C_{\rm res}$. What is left is $C_{\rm nar}$, and $E$ in Theorem R is the sum of the three bounds (plus the Riemann remainder of the resolved part, $o(Y^{1/3})$). On $X = Y^{1/3 + \eta}$:

| piece | bound at every $Y$ | saving over $Y^{1/3}$ | label |
|---|---|---|---|
| marginal $\sum\psi(Y/x)$ | $Y^{131/416 + \varepsilon}$ | $Y^{-0.0184}$ | proved modulo Huxley (general class; $23/73$ certain); refereed h170 |
| resolved passages $C_{\rm res}$ | $0.36\,Y^{5/12}X^{-1/4}$ | $Y^{-\eta/4}$ | derived; refereed h179 |
| smooth-cell $S$ | $1.0(\tfrac34Y/X^2 + 6) + 1.6K_0 + 3T_0$ | $Y^{-\min(2\eta, 1/3 - \eta)}$ | proved modulo Lemma E; unrefereed h181 |
| narrow passages $C_{\rm nar}$ | trivial $0.3$–$0.6\,Y^{1/3}\ln^2K_0$ | none | **open: Theorem N** |

So Theorem R holds with $|E| \ll Y^{1/3 - \delta(\eta) + \varepsilon}$, $\delta(\eta) = \min(0.0184, \eta/4, 2\eta, 1/3 - \eta)$, at every integer $Y$ and every $\eta \in (0, 1/6]$, modulo the two named inputs. For $\eta \le 1/27$ Theorem K already gives the constant; Theorem R adds nothing there. For $\eta \in (1/27, 1/6]$, and in particular on the top third $\eta > 1/9$, the exact constant at every $Y$ is equivalent to Theorem N.

### 6.2 Status table

| statement | label |
|---|---|
| Three-term identity $L_x = (1 - a_x) + \psi(Y/x) - \psi(Y/x - a_x)$ | proved ([h171](../gap/h171/NOTE.md)); $6\cdot10^{-17}$, $5\cdot10^{-17}$ |
| Marginal part $\ll Y^{131/416 + \varepsilon}$ at every $Y$ | proved modulo Huxley 2003 (general-class form; $23/73$ fallback certain); refereed [h170](../gap/h170/REPORT.md) |
| Coherent part $R^{\rm sm} \ll Y^{1/3 - 1/250}$ at every $Y$; arithmetic remainder $0.010\,\mu$ in the model | derived (response-law model, bounded variation, classical pairs); referee [h163](../gap/h163/REPORT.md); not an input of Theorem R |
| Partition of a block into Farey cell passages; $C_{\rm tilt} = \sum B$ | proved as a labelling ([h177](../gap/h177/PROOF.md)); passages are unions of $\le 3$ runs ([h179](../gap/h179/REPORT.md)) |
| Local law with the Voronoi phase $c_0 = \{2\sqrt{YL}\}$ | proved with explicit errors (h177), refereed h179; median phase error $0.000$–$0.025$ |
| Closed form (3.1), (3.2); $F$, $\mathrm{rms}\,F = 0.17449$, $\max\lvert F\rvert = 0.416$ | derived; confirmed for $V \ge 0.67$ (corr $0.96$–$1.00$), dead below $V \approx 0.5$; registered (h177, h178) |
| Resolution threshold $k_1 = 0.44\gamma^{-1/6}$; passage count $0.30\,Y^{1/3}$ (asymptotic) | derived; measured $0.31$–$0.45\,Y^{1/3}$ |
| Resolved part $\le 0.36\,Y^{5/12}X^{-1/4}$ | derived; arithmetic refereed h179 |
| "Trivial bound over bumps gives $o(\mu)$ on the whole band" (section 213) | refuted (h178 registered, h177, h179): cell $1$ carries $0.16$–$0.50$, no decay in $k$ |
| Narrow sum exact Fourier form; $E_q = O(\lvert I\rvert\gamma^{1/6}) + O(1)$ per passage | derived ([h180](../gap/h180/NOTE.md)); unrefereed; truncation bookkeeping written for $\eta > 1/12$ only (Remark 4.3) |
| Random regime: $g^{(d)}k^d \asymp Y^{1/2}$ at every order | derived (section 217); per-$k$ sums of square-root size, registered (h180) |
| Narrow net sums of square-root size at every $Y$ tested | computed, registered (h177, h180) |
| Theorem S: $\lvert S\rvert \le 1.0(\tfrac34Y/X^2 + 6) + 1.6K_0 + 3T_0$ | proved modulo Lemma E ([h181](../gap/h181/PROOF.md)); unrefereed; Lemma J proved |
| Lemma E: $\sup\lvert A_\gamma\rvert \le 0.25\gamma^{2/3}$, $\sup\lvert A'_\gamma\rvert \le 0.25\gamma^{-1/3}$ | computed, three decades, no drift; unproved |
| **Theorem R** | proved modulo Huxley and Lemma E, with the narrow sum defined exactly |
| **Theorem N** | open; no method known (Section 4.4) |
| Identification $C_{\rm nar} = Q$ (the incoherent residual of section 185) | heuristic only (h179: the marginal part and $C_{\rm tilt}$ nearly cancel, neither is a component of $V - \mu$ alone) |

### 6.3 The honest statement

The exact vertex-law constant at every integer $Y$ on the top third of the band, hence the every-prime cost law of the locator with its constant (48 on the plan's scale), is equivalent to Theorem N: single-$Y$ cancellation, by any power, in a sum of $\asymp Y^{1/3}$ unit terms whose phases $2m\sqrt{YN/k}$ are in the random regime, weighted by additive characters modulo $k \in [Y^{1/8}, Y^{1/6}]$. No method of the van der Corput, Weyl, exponent-pair, Kloosterman, large-sieve or lattice-point families applies (Section 4.4); the only averaging that would help is over $Y$, which the statement forbids. We know of no result in print on sums of this type at a single argument (recall; Section 7). The data show square-root cancellation at every $Y$ tested, under registered predictions. This is the sharpest form the obstruction has taken in the plan: one explicit exponential sum with explicit weights, replacing the earlier descriptions as a Fourier box (section 192), as Farey intervals (section 197) and as Bohr sets (section 206).

### 6.4 Open items

1. *Referee Theorem S and Lemma E* (h181). Lemma E is a statement about one explicit function per $\gamma$; a proof from the Farey structure of the envelope would make Theorem S unconditional.
2. *Write the truncation bookkeeping of Proposition 4.2* for all $\eta > 0$ (Remark 4.3), or state Theorem R with $C_{\rm nar}$ as the exact narrow sum, which is how Section 6.1 reads it.
3. *The passage count constant.* The Farey count gives $0.30\,Y^{1/3}$; measured $0.31$–$0.45$. Immaterial for the order; the constant enters only the trivial bound.
4. *Theorem N for a thin set of $k$.* The sums over $j$ at fixed $k$ have square-root size on $81$–$95$ % of the $k$ tested; a proof for *most* $k$ (an average over $k$ with a power saving) would reduce Theorem N to the exceptional $k$, and the sum over $k \sim K_0$ of $e(lC/k^2)$ *is* in the van der Corput range (Section 4.4, Taylor route). Whether the Taylor obstruction (all orders of size $\sqrt Y$) can be circumvented by expanding around a different point for each $j$ has not been tried.
5. *The conditional statement.* Under the exponent pair conjecture Theorem K reaches $\eta < 1/9$ (two thirds of the band); Theorem N on the top third is needed even then.
6. *Prior art* for sums $\sum_{N \sim M}w(N)e(\alpha\sqrt N)$ with $\alpha \gg M^{3/2}$ (short sums of square-root phases beyond the van der Corput range) has not been searched beyond recall.

## 7. Prior art (recall only; none of this was read from the source in this session)

- *The hyperbola hull.* Balog and Bárány (arXiv 2602.06897, February 2026) prove that the number of vertices of the integer hull of $\{xy \ge N\}$ is of order $N^{1/3}\log N$, improving a result of Alcántara and others (arXiv 2501.19193: between $\Omega(N^{1/3})$ and $O(N^{1/3}\log N)$); these are order-of-magnitude statements at every $N$, not asymptotics with a constant. Balog and Deshouillers (the source of the constant $I = 2.7125$ behind $c'$) treat the integer hull of the disc on average over the radius. The exact constant at every $N$ for the hyperbola is in print nowhere to our knowledge; Theorem K gives it on $22$ % of the band and Theorem R reduces the rest to Theorem N.
- *Huxley.* M. N. Huxley, *Exponential sums and lattice points III*, Proc. London Math. Soc. (3) 87 (2003), 591–609: discrepancy $O(R^{131/208}(\log R)^\Lambda)$ for smooth convex curves, exponent $131/416$ for the circle and divisor problems; papers I–II (1993–1996) and the book *Area, Lattice Points and Exponential Sums* (1996) give $23/73$ and the general-class formulation of the method (the first and second spacing problems).
- *Pointwise bounds and the Voronoi series.* The Voronoi summation formula expresses $\Delta(Y)$ as $\sum_nd(n)n^{-3/4}\cos(4\pi\sqrt{nY} - \pi/4)$ up to a smoothing; the series does not converge absolutely and every pointwise bound for $\Delta$ goes through the sawtooth sum on the $x$-side (van der Corput, Kolesnik, Iwaniec–Mozzochi, Huxley), never through the $n$-side at a single $Y$. Hardy's $\Omega$-results use the $n$-side on average. Theorem N is an $n$-side statement at a single $Y$ with Farey weights; we know no analogue in print.
- *Exponent pairs and the random regime.* The van der Corput theory (Graham–Kolesnik, *Van der Corput's Method of Exponential Sums*, 1991) bounds $\sum e(f(n))$ when $f'$ is at most the length of the sum up to the process $B$; sums with $f' \gg$ length at every order are outside the theory, and for short sums of $e(\alpha\sqrt N)$ with $\alpha \gg M^{3/2}$ we recall no non-trivial bound at a single $\alpha$.
