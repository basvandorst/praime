# h171: Huxley's method on the tilted part $C$, line by line (loops 1061–1064)

Setting: GAP_25DEC.md sections 204–205. $V - \mu = (M - \mathbb EM) + (C - \mathbb EC)$; $M$ is $o(\mu)$ at every $Y$ by Huxley's general-class theorem $\sum_{x \sim X}\psi(TF(x/M)) \ll (TM)^{131/416 + \varepsilon}$, $TM = Y$ on every dyadic block. Question: what does the same theorem give for $C = \sum_x\Psi(Y/x, Y/x^2)$ when applied line by line in the second frequency. Code: [`lines.py`](lines.py), [`lines.json`](lines.json), [`lines.log`](lines.log).

## 1. The exact three-term form of $L_x$ (proved; checked)

For $\alpha, a \in [0, 1)$: $1[\alpha \ge a] = \lfloor\alpha - a\rfloor - \lfloor\alpha\rfloor + 1 = 1 - a - \psi(\alpha - a) + \psi(\alpha)$ with $\psi(u) = u - \lfloor u\rfloor - 1/2$. Hence, with $a = a(\beta^{\prime}) = 1 - \min_k(k^2\gamma + \|k\beta^{\prime}\|)$ (h139),

$$L_x = \Phi(\{Y/x\}, \{Y/x^2\}) = \bigl(1 - a(\{Y/x^2\})\bigr) + \psi(Y/x) - \psi\bigl(Y/x - a(\{Y/x^2\})\bigr).$$

The first term depends on $\beta^{\prime}$ only (its mean is $\rho$); the second is the plain hyperbola sawtooth; the third is the two-variable term. On the cell of $\beta^{\prime}$ where the minimiser is $k$ with $k\beta^{\prime} - j$ of sign $s = \pm 1$, $a = 1 - k^2\gamma - s(k\beta^{\prime} - j)$, so the third term is a ONE-variable sawtooth of a smooth function:

$$\psi\bigl(Y/x - a\bigr) = \psi\bigl(Y(x + sk)/x^2 + k^2\gamma_x\bigr), \qquad f_{k, s}(x) = Y(x + sk)/x^2 + k^2Y/x^3 .$$

Checked: grid identity error $6\cdot10^{-17}$; the cell form reproduces $L_x$ at $Y = 10^8$, $4000 < x \le 8000$, with error $5\cdot10^{-12}$ (sum $L_x = 210$). **Label: proved.**

So $C - \mathbb EC = \sum_x\bigl[(1 - a) - \rho\bigr] - \sum_x\bigl[\psi(f_{k(x), s(x)}(x)) - \text{its } \beta^{\prime}\text{-mean}\bigr]$ up to the $M$ part: the two-variable sawtooth is a sum over cells $(k, s)$ of sawtooth sums of smooth functions restricted to the sparse sets $S_{k, s} = \{x : \{Y/x^2\} \in \text{cell}(k, s)\}$, $|S_{k, s}| \approx X\,m_{k, s}$ with $\sum_{k, s}m_{k, s} = 1$.

## 2. Lines at fixed $r^{\prime}$ do not carry the $1/r$ structure (computed)

$\hat\Phi(r, r^{\prime}) = \frac{1}{2\pi ir}\int_0^1e(-ra(\beta^{\prime}) - r^{\prime}\beta^{\prime})\,d\beta^{\prime}$ for $r \ne 0$, $r^{\prime} \ne 0$ (from the third term; derived). On a cell with slope $sk$ the integrand has linear phase $(srk - r^{\prime})\beta^{\prime}$, so the line $r^{\prime}$ fixed is concentrated near $r = r^{\prime}/k$, $k \le K_0$: the resonance lines $(rt, st)$ of section 192. Measured on a $2048^2$ grid:

| $\gamma$ | $K_0$ | lines $r^{\prime} \le 60$ with peak at $r = r^{\prime}/k$ | median share of the line's $L^1$ within $\pm 1$ of $\{r^{\prime}/k\}$ | median $\mathrm{TV}_r/\sup_r$ |
|---|---|---|---|---|
| $10^{-3}$ | $11.4$ | $16/60$ (all of $r^{\prime} \le 8$) | $0.32$ | $8.3$ |
| $10^{-4}$ | $24.7$ | $22/60$ (all of $r^{\prime} \le 12$) | $0.22$ | $5.4$ |

So at fixed $r^{\prime}$ the weights $w_r = \hat\Phi(r, r^{\prime})$ are spiky (total variation $5$–$8$ times the sup), not monotone, not $\asymp 1/r$: partial summation in $r$ gains nothing, and Huxley's joint $(r, x)$ treatment, which needs the weights $1/r$ on a phase $r\cdot f(x)$, does not apply to a line. The honest line-by-line chain is the triangle inequality in $r$: $|\sum_rw_rS(r, r^{\prime})| \le \|w\|_1\max_r|S(r, r^{\prime})|$, exactly the Farey route's bookkeeping with exponent pairs. **Label: computed (the spectrum), derived (the conclusion).**

## 3. The right decomposition and what Huxley would give for it (derived)

By section 1 the natural lines are the cells $(k, s)$, not the frequencies $r^{\prime}$. Expanding the cell indicator $1[\{Y/x^2\} \in \text{cell}(k, s)]$ in its own Fourier series (frequencies $r^{\prime} = k\sigma$, weights $\asymp \min(m_k, 1/|\sigma|)$, truncated at $|\sigma| \le 1/(\varepsilon\rho)$ by the Vaaler smoothing of section 197) turns the $(k, s)$ term into

$$\sum_{\sigma}\hat U_{k}(\sigma)\sum_x\psi\bigl(f_{k, s}(x)\bigr)e(\sigma kY/x^2),$$

a **twisted sawtooth sum**: Huxley's family $\sum_x\psi(f(x))$ with an additive twist $g(x) = \sigma kY/x^2$. On the band $|g^{\prime}| \le (K_0/(\varepsilon\rho))\cdot2Y/X^3 = 3.3\,Y^{1/3}/(\varepsilon X)$, which is $\le 3.3/\varepsilon$ at the bottom and $\le 3.3Y^{-1/9}/\varepsilon$ at $X = Y^{4/9}$: on the top third the twist is a small perturbation of the $r = 1$ term's derivative $f^{\prime} \approx Y/X^2$, and no line is $R$-dominant (item (3) of the brief: $R$-dominance needs $r^{\prime} > rX/2$, never reached for $r^{\prime} \le Y^{1/3}/\varepsilon$ once $X \ge Y^{1/3}$).

**If** Huxley's bound $\ll Y^{131/416 + \varepsilon}$ held for the twisted sums uniformly in $\sigma$ (unproved; see section 5), the cost would be: $L^1$ of the cell functions, $\sum_k\sum_{|\sigma| \le 1/(\varepsilon\rho)}|\hat U_k(\sigma)| \asymp \sum_k\bigl(1 + 0.4\ln(m_k/(\varepsilon\rho))\bigr) \asymp K_0\ln(1/\varepsilon)$ (each cell function is an interval indicator of length $m_k \asymp \rho$ resolved far below its length, so its truncated $L^1$ is $O(\log)$, not $O(m_k)$; this is the singles $L^1$ of section 197), times $Y^{131/416}$, against the budget $\varepsilon\rho X = 0.69\,\varepsilon Y^{1/3}$:

$$1.14\,\frac{X}{Y^{1/3}}\,Y^{131/416} \le 0.6\,\varepsilon\,Y^{1/3} \iff X \le Y^{1/3 + 0.0184} \iff \eta < \tfrac{1}{3} - \tfrac{131}{416} = 0.01843 \approx \tfrac{1}{54}.$$

Table (exponents of $Y$; $X = Y^{\theta}$, budget $1/3$):

| $\theta$ | pair $(1/6, 2/3)$: $\max_{r, r^{\prime}}\lvert S\rvert$ | Huxley per line | $K_0$ | Farey + pair total | Huxley line-by-line total |
|---|---|---|---|---|---|
| $1/3$ | $0.2778$ | $0.3149$ | $0$ | $0.2778$ | $0.3149$ |
| $0.3518$ | $0.2870$ | $0.3149$ | $0.0185$ | $0.3055$ | $0.3334$ |
| $10/27$ | $0.2963$ | $0.3149$ | $0.0370$ | $0.3333$ | $0.3519$ |
| $0.4076$ | $0.3149$ | $0.3149$ | $0.0743$ | $0.3892$ | $0.3892$ |
| $4/9$ | $0.3333$ | $0.3149$ | $0.1111$ | $0.4444$ | $0.4260$ |
| $1/2$ | $0.3611$ | $0.3149$ | $0.1667$ | $0.5278$ | $0.4816$ |

**Conclusion (derived).** Huxley's exponent, even granted for twisted sums, gives $\eta < 1/54$ for the tilted part, weaker than the refereed Farey range $1/27$ (section 200): on the lower band the pair's $\max|S| = Y^{1/9}X^{1/2}$ is smaller than Huxley's $Y^{131/416}$ (crossover at $X = Y^{0.4076}$), and above the crossover the $L^1$ factor $K_0 = Y^{\theta - 1/3}$ already exceeds the budget $Y^{0.0184}$. On the top third the line-by-line Huxley total is $Y^{0.43}$–$Y^{0.48}$ against $Y^{1/3}$: nothing. The $M$ part escapes this because its $L^1$ factor is $1$ (one sawtooth, weights $1/r$ handled jointly by the method); the tilted part pays $K_0$ because it is $K_0$ different sawtooth sums on $K_0$ sparse sets whose indicators are expanded separately.

## 4. Where the $K_0$ comes from and what would remove it (derived, no claim)

The trivial bound of the $(k, s)$ term is $|S_{k, s}| \cdot \tfrac12 \approx \tfrac12m_kX$ and $\sum_km_k = 1$: the trivial bound of the whole two-variable sawtooth is $X/2$, and the target is $\varepsilon\rho X$ with $\rho = 0.69\,Y^{1/3}/X$. A method that treated $\sum_{x \in S_{k, s}}\psi(f_{k, s}(x))$ with a saving relative to $|S_{k, s}|$ (as Huxley does relative to $X$ for the full sum) would sum to $X \cdot (\text{saving})$ with no $K_0$: the requirement would be saving $\le \varepsilon\rho \approx Y^{1/3}/X$, i.e. a relative saving of $Y^{-1/6}$ at the top of the band, which is what the divisor-problem exponent gives ($Y^{131/416}/Y^{1/2} = Y^{-0.185}$). So the exact gap is: **a sawtooth bound over the sparse set $S_{k, s} = \{x : \|kY/x^2 - (\text{centre})\| < m_k/2\}$ with the saving of the full sum.** The set is a Bohr set of the second function $kY/x^2$; its own Fourier expansion is what costs $K_0$.

## 5. The three-variable spacing problem (stated, no claim)

Huxley's method bounds $\sum_{h \le H}\frac1h\sum_{m \sim M}e(hTF(m/M))$ by (i) splitting $m$ into short intervals, (ii) replacing $hTF$ by its cubic Taylor polynomial, (iii) the first spacing problem: counting coincidences of the coefficient vectors over $h$ and the intervals (the vectors are $h$ times a fixed vector per interval), (iv) the second spacing problem on the dual side after Poisson. For the twisted sums of section 3 the phase is $hTF(m/M) + G(m)$ with $G = \sigma kY/m^2$ fixed per $(k, \sigma)$: the coefficient vectors become $h\,\mathbf c_I + \mathbf d_I$ per interval $I$. Within one interval the shift $\mathbf d_I$ cancels in every difference, so the first spacing problem is unchanged; across intervals the shifts differ and the coincidence count changes; the second spacing problem changes through the stationary point, which moves by $O(|g^{\prime}|/|f^{\prime\prime}|)$. Whether the $131/416$ (or $23/73$) exponent survives for $|g^{\prime}| \le Y^{-1/9}/\varepsilon$ relative to $f^{\prime} \asymp Y/X^2$ is a well-posed question about Huxley's first and second spacing problems with a bounded additive shift; we know of no treatment in print. Even a positive answer gives only section 3's $\eta < 1/54$ unless the sum over $(k, \sigma)$ is also done jointly, i.e. unless the method is extended to a two-parameter family $hTF + \sigma G_k$ with weights $1/(h\sigma)$: the coefficient vectors $h\mathbf c_I + \sigma\mathbf e_{k, I}$ span a two-dimensional lattice per interval, and the first spacing problem becomes a count of near-coincidences of points of $K_0$ rank-two lattices of determinant $\asymp |\mathbf c_I \wedge \mathbf e_{k, I}|$. That count, with the saving $Y^{-1/6}$ relative to the trivial bound at $X = \sqrt Y$, is the statement equivalent to 48 on the top third in this frame. No claim.

## 6. Labels

- Section 1 (three-term form, cell form): proved, checked to $10^{-12}$.
- Section 2 (line structure): computed on two grids; the conclusion that lines carry no $1/r$ structure: derived from the cell-slope formula and the data.
- Section 3 (exponent arithmetic, range $1/54$ conditional on twisted-sum Huxley): derived; the twisted-sum hypothesis is unproved.
- Sections 4–5: statements of the open problem, no claim.
