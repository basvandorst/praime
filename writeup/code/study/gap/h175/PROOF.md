# h175: the mean square of $S(r, R)$ over the box, not its large-sieve constant (loops 1079–1084)

Status: derivation only. The fork's shell was refused by the safeguard (as for h172), so `meansq.py` (written, not run) and the predictions P1–P4 of Section 7 are registered for the main session. Labels on every claim.

## 0. Correction to the chain of h172: only $\mathbf 1^{\mathsf T}G\mathbf 1$ over the box WITHOUT the $r = 0$ line is needed

h172 (NOTE.md, line 29) writes $\sum_k|A_k|^2 \le \lambda_{\max}(WW^{\ast})\sum_{\nu\in B}|S(\nu)|^2 \le \lambda_{\max}\,\Delta\,X$. The first inequality is Cauchy–Schwarz in $\nu$; the second replaces the specific quadratic form $\sum_{\nu \in B}|S(\nu)|^2 = \sum_{x, x'}\sum_{\nu \in B}e(\nu\cdot(\theta_x - \theta_{x'})) = \mathbf 1^{\mathsf T}G\mathbf 1$ by its worst case over all coefficient vectors. Two facts make this step lossy (derived):

1. **The coefficients are $a_x \equiv 1$.** The quantity needed is $T := \sum_{\nu\in B}|S(\nu)|^2$ with $S(\nu) = \sum_{X < x \le 2X}e(\nu\cdot\theta_x)$, i.e. the sum of all entries of the Gram matrix, not its largest eigenvalue. The Schur test and the cluster argument of h172 bound $\lambda_{\max}$; the clusters at $\{Y/x^2\} \approx a/q$ (where $m$ consecutive points coincide at box resolution) raise $\lambda_{\max}$ by a factor $m$ but contribute to $T$ only $O(X|B|/N)$ (Section 3, regime A): a fraction $1/N$, not a factor $m$.
2. **The $r = 0$ line is not in the box.** By h172 line 24, $w_k(0, \cdot) = 0$ because $\psi$ has zero mean in $\alpha$. So the box is $B' = \{1 \le |r| \le N,\ |R| \le N'\}$, $|B'| = 2N(2N' + 1)$. The $r = 0$ line is exactly where the dense spacing of $\theta_2$ (step $2\gamma < 1/N'$) costs a factor $1 + 2m$ (one-dimensional large sieve for points spaced $2\gamma = 1/(mN')$: constant $N' + 1/(2\gamma) = N'(1 + m)$), and where the single term $|S(0, 0)|^2 = X^2$ sits. Neither enters.

So the statement to prove is

$$\textbf{(MS)}\qquad T' := \sum_{1 \le |r| \le N}\ \sum_{|R| \le N'}\Bigl|\sum_{X < x \le 2X}e\bigl(rY/x + RY/x^2\bigr)\Bigr|^2 \le C\,X\,|B'|,$$

square-root cancellation on average over the box. For independent uniform points $T' = X|B'|$ exactly in expectation (the off-diagonal kernel $(D_N - 1)D_{N'}$ has mean zero in the first variable), so (MS) says the curve points behave like random points at box resolution, away from the $r = 0$ line.

## 1. Constants (derived from h159/h164/h172; $\gamma = Y/X^3$, $\gamma^{1/3} = Y^{1/3}/X$)

| quantity | formula | value at $Y = 10^7$, $X = 3162$, $\varepsilon = 1/4$ |
|---|---|---|
| $\rho$ | $0.6925\gamma^{1/3}$ | $0.0472$ |
| $K_0$ | $1.1447\gamma^{-1/3}$ | $16.8$ |
| $N$ | $1/(\varepsilon\rho) = 1.444\,\gamma^{-1/3}/\varepsilon$ | $85$ |
| $N'$ | $1.5K_0N = 2.480\,\gamma^{-2/3}/\varepsilon$ | $2142$ |
| $\lvert B'\rvert$ | $2N(2N' + 1) \approx 14.3\,\gamma^{-1}/\varepsilon^2 = 14.3X^3/(\varepsilon^2Y)$ | $7.3\cdot10^5$ |
| $m$ | $1/(2\gamma N') = 0.2016\,\varepsilon\gamma^{-1/3} = 0.176\,\varepsilon K_0$ | $0.74$ |
| $J$ | $1/(2\gamma) = X^3/(2Y)$, the step at which $2j\gamma = 1$ | $1581$ |
| $m/N$ | $0.1396\,\varepsilon^2$ | $0.0087$ |
| $J/X$ | $X^2/(2Y) \le 1/2$ on the band | $0.5$ |

Identities used below (proved, one line each): $1/(mN') = 2\gamma$; $J = mN'$; $|B'| \le 14.3X/\varepsilon^2\cdot(X^2/Y) \le 14.3X/\varepsilon^2$, so the box never has more than a constant times $X$ frequencies.

## 2. The pair-sum form and the exact derivative identity (proved)

With $x' = x + j$, $\varphi_1(x, j) = Y/x - Y/(x + j) = jY/(x(x + j))$ and $\varphi_2(x, j) = Y/x^2 - Y/(x + j)^2 = jY(2x + j)/(x^2(x + j)^2)$,

$$T' = X|B'| + 2\sum_{j = 1}^{X - 1}\ \sum_{x}\bigl(D_N(\varphi_1) - 1\bigr)D_{N'}(\varphi_2), \qquad D_L(t) = \sum_{|\ell| \le L}e(\ell t) = \frac{\sin((2L + 1)\pi t)}{\sin\pi t}.$$

**Identity.** $\partial_x\varphi_1(x, j) = -\varphi_2(x, j)$ exactly. (Differentiate $Y/x - Y/(x + j)$.) Consequences: $\varphi_1$ rotates at the rate $\varphi_2 \approx 2j\gamma_x$ per step; where $\varphi_2$ is within $1/(2N')$ of an integer $n$ (the pair $(x, x + j)$ is close in $\theta_2$), $\varphi_1 \bmod 1$ drifts by at most $1/(2N')$ per step, so $\varphi_1 \bmod 1$ is constant to box resolution across such a window (its length is $w \le X m/(6j)\cdot(x/X)^4 \le mY/(3X^2)$, drift $\le w/(2N') \ll 1/N$). The skew-product structure of the brief, made exact.

Also $|D_L(t)| \le \min(2L + 1,\ 1/(2\|t\|))$ and, for $0 < a \le t \le 8a \le 1/2$, the total variation of $D_L$ on $[a, 8a]$ is at most $(2L + 1)\mathbf 1[a \le 1/L] + (L/\pi)\ln 8 + 2/(\pi a)$ (sum of lobe amplitudes $1/(\pi t)$ over the $7aL$ lobes, plus the main lobe when present) (derived).

## 3. Regime A: $r \ne 0$, $rj \le J/2$. Proved, elementary, relative size $o(1)$

For $|r| \le N$ and $j \ge 1$ with $rj \le J/2$: $g(x) = r\varphi_1(x, j)$ has $g'(x) = -r\varphi_2(x, j)$, monotone in $x$, with $|g'| \in [rj\gamma/4,\ 2rj\gamma] \subset (0, 1/2]$ (using $\gamma_x \in [\gamma/8, \gamma]$). Kuzmin–Landau: $|\sum_{x \in I}e(g)| \le 4/(rj\gamma)\cdot c_0 = 8c_0J/(rj)$ on every subinterval $I$ of the block ($c_0$ absolute). Partial summation against the weight $D_{N'}(\varphi_2(x, j))$, which has $\sup + \mathrm{TV} \le 3(2N' + 1)$ for $j \le m$ and $\le 2/(\pi j\gamma/4)\cdot(1 + \ln 8/\pi\cdot\ldots) \le 3N'$ for $m < j < J/2$ (Section 2), gives

$$\Bigl|\sum_x e(r\varphi_1)D_{N'}(\varphi_2)\Bigr| \le 3(2N' + 1)\cdot\frac{8c_0J}{rj} \le \frac{50c_0N'J}{rj}.$$

Summing over $1 \le r \le N$, $1 \le j \le J/(2r)$ and the four sign choices:

$$A \le 200c_0\,N'J\sum_{r \le N}\frac{1}{r}\Bigl(\ln\frac{J}{2r} + 1\Bigr) \le 200c_0\,N'J\,(\ln N + 1)(\ln J + 1).$$

Relative to the diagonal $X|B'| = 2XN(2N' + 1) \ge 4XNN'$:

$$\frac{A}{X|B'|} \le \frac{50c_0\,J\ln N\ln J}{XN} = \frac{50c_0}{1.444}\,\varepsilon\,\frac{X^2}{2Y}\cdot\frac{Y^{1/3}}{X}\,\ln N\ln J = 17c_0\,\varepsilon\,X\,Y^{-2/3}\ln N\ln J \le 17c_0\,\varepsilon\,Y^{-1/6}\ln^2Y.$$

**Proved (elementary: Kuzmin–Landau and partial summation).** Regime A contains all $j \le m$ and all of $m < j < J/2$ with $r \le J/(2j)$. In particular the clusters ($m$ consecutive points within $1/N'$ in $\theta_2$, and within $1/N$ in $\theta_1$ where $\{Y/x^2\}$ is near a rational) cost nothing in $T'$: their contribution is inside $A$, i.e. $O(\varepsilon Y^{-1/6}\ln^2Y)$ relative. This is the difference between $\mathbf 1^{\mathsf T}G\mathbf 1$ and $\lambda_{\max}$: the $m$-loss of h172 is a property of the worst coefficient vector, not of ours.

## 4. Regime B: $rj > J/2$, $j < J$ (the phase $r\varphi_1$ has stationary points, $\varphi_2$ stays in $(0, 1/2)$). Not proved; the second-derivative test reaches exactly the budget's edge and no further

Here $|g'| = r\varphi_2$ sweeps $[rj\gamma/4, 2rj\gamma]$, which contains half-integers or integers; $g'' = r\,\partial_x\varphi_2 \approx -6rj\gamma_x/x$, so $|g''| \in [6rj\gamma/(32X),\ 6rj\gamma/X]$, a ratio $32$. Van der Corput's second-derivative test (Titchmarsh 5.9): $|\sum_{x \in I}e(g)| \le c_1\bigl(X\lambda_2^{1/2} + \lambda_2^{-1/2}\bigr)$ with $\lambda_2 = 6rj\gamma/(32X)$, i.e. $\le c_1\bigl(0.43\sqrt{rj\gamma X} + 2.3\sqrt{X/(rj\gamma)}\bigr)$. Partial summation costs $\le 3N'$ as before. Summing the first term over $r \le N$, $j < J$:

$$B_1 \le 3c_1N'\cdot0.43\sqrt{\gamma X}\cdot\tfrac{4}{9}N^{3/2}J^{3/2}\cdot4 = 2.3c_1\,N'\sqrt{\gamma X}\,N^{3/2}(2\gamma)^{-3/2} = 0.81c_1\,N'N^{3/2}\sqrt X/\gamma,$$

relative to $4XNN'$: $0.2c_1\sqrt{N}/(\gamma\sqrt X) = 0.2c_1\sqrt N\,X^{5/2}/Y = 0.24c_1\,X^3Y^{-7/6}/\sqrt\varepsilon = 0.24c_1\,\varepsilon^{-1/2}\,Y^{3\eta - 1/6}$ at $X = Y^{1/3 + \eta}$.

This is $\le 1$ exactly when $\eta \le 1/18$: the stationary-phase main term of regime B, summed with absolute values, is of the size of the diagonal at $\eta = 1/18$ and smaller below. The second term, summed trivially, gives $B_2 \le 3c_1N'\cdot2.3\sqrt X\cdot\#\{(r, j): rj > J/2, j < J\}\cdot(\ldots)$; even restricted to $rj\gamma \ge 1/4$ where $\sqrt{X/(rj\gamma)} \le 2\sqrt X$ it is $\le 28c_1N'\sqrt X\cdot NJ$, relative $7c_1J/\sqrt X = 3.5c_1X^{5/2}/Y$, which exceeds $1$ for $X > Y^{2/5}$ and is $Y^{1/4}$ at the top. The $\lambda_2^{-1/2}$ term of the test is the price of one stationary point; for $rj\gamma \ge 1$ there are $\approx 1.75rj\gamma$ of them and the true size is the first term, so the second-derivative test as a black box is too weak here. What would be needed: the B-process (Poisson) expansion $\sum_x e(g) = \sum_\nu e(g(x_\nu) - \nu x_\nu + 1/8)/\sqrt{|g''(x_\nu)|} + O(\ln + \lambda_2^{-1/2})$ followed by cancellation in the triple sum over $(r, j, \nu)$ of the stationary values. **Open.** Label of regime B: the main term is within the budget for $\eta \le 1/18$ (derived); the error terms are not controlled (open).

## 5. Regime C: $j \ge J$ ($\varphi_2$ crosses integers). Not proved; the windows are a two-variable exponential sum with a cube-root phase whose derivative exceeds $1$, i.e. the same aliasing that forces exponent pairs

For $j \ge J$, $\varphi_2(x, j) \approx 2j\gamma_x$ sweeps a range of length $\approx 1.75\,j/(2J) \ge 0.9$ as $x$ runs over the block and crosses $\approx 0.875j/J$ integers $n$. Around each crossing $x_0 = x_0(j, n)$ (solving $2j\gamma_{x_0}(1 + O(j/x_0)) = n$, $x_0 \approx (2jY/n)^{1/3}$) the weight $D_{N'}(\varphi_2)$ is $\approx 2N' + 1$ on a window of length $w_{j,n} = x_0/(12j\gamma_{x_0}N') \approx mX/(6j)\cdot(x_0/X)^4$ and oscillates with lobes of amplitude $1/(2\|\varphi_2\|)$ outside. By the identity of Section 2, $\varphi_1 \bmod 1$ is constant across the window: the window is a run of $w$ pairs $(x, x + j)$ that are all close in $\theta_2$ and all have the same $\theta_1$-difference $\varphi_1(x_0) \bmod 1$. (Not a cluster of $w$ mutually close points: consecutive $x$ differ in $\theta_1$ by $\theta_{2,x}$, which is arbitrary.)

Regime C therefore equals, up to the side lobes (which are handled by the Kuzmin–Landau/partial-summation argument of regime A on each monotone piece, same bound) and the error of freezing $\varphi_1$ on the window,

$$C \approx (2N' + 1)\sum_{j \ge J}\sum_{n}w_{j,n}\bigl(D_N(\varphi_1(x_0(j, n))) - 1\bigr) = (2N' + 1)\sum_{1 \le |r| \le N}\ \sum_{(j, n)}w_{j,n}\,e\bigl(r\varphi_1(x_0(j, n))\bigr).$$

Sizes (derived): the number of windows is $\sum_{J \le j < X}0.875j/J \approx 0.44X^2/J = 0.88\gamma X^2$; the total weight $\sum w_{j,n} = X^2/N'\cdot(1 + o(1))$ (the fraction of pairs with $\|\varphi_2\| \le 1/(2N')$ is $1/N'$ since $\varphi_2$ sweeps linearly), i.e. $2\gamma mX^2$; so the mean window has $\bar w \approx 2.3m$ pairs. Trivial bound: $|C| \le 2N'\cdot2N\cdot2\gamma mX^2$, relative to $4XNN'$: $2\gamma mX = 2mY/X^2 = 0.4\,\varepsilon\,\gamma^{2/3}X = 0.4\,\varepsilon\,Y^{1/3 - \eta}$: fails by a power on the whole band. With square-root cancellation over the windows (random-like stationary values): $|C| \lesssim |B'|\sqrt{\sum_{j,n}w_{j,n}^2} \approx |B'|\sqrt{0.88\gamma X^2}\cdot2.3m = 2.2\,|B'|\,mX\sqrt\gamma$, relative $2.2m\sqrt\gamma = 0.44\,\varepsilon\,\gamma^{1/6} \to 0$. So (MS) holds in regime C if and only if the stationary values $\varphi_1(x_0(j, n)) \bmod 1$ are equidistributed over the windows with weights $w_{j,n}$, with a saving of at least $Y^{-(1/3 - \eta) - \delta}$ against the trivial bound.

The phase: from $\varphi_1 = \varphi_2\cdot x(x + j)/(2x + j)$ (ratio of the two formulas of Section 2) at $\varphi_2 = n$, $\varphi_1(x_0) = n\,x_0(x_0 + j)/(2x_0 + j) = n x_0/2 + nj/4 - nj^2/(8x_0) + \ldots$ with $x_0 = (2jY/n)^{1/3}(1 + O(j/x_0))$. The term $nj/4$ is a quarter-integer when $n, j$ are integers; the continuous part is $\tfrac n2(2jY/n)^{1/3} = 2^{-2/3}n^{2/3}(jY)^{1/3}$. Its derivative in $j$ is $2^{-2/3}n^{2/3}Y^{1/3}j^{-2/3}/3$; at $n \approx j/J$ this is $0.21\,Y^{1/3}J^{-2/3} = 0.21\cdot2^{2/3}\,Y/X^2 = 0.33\,Y/X^2 \ge 0.33$, and for $r \ge 3$ the phase $r\varphi_1(x_0)$ has $j$-derivative $> 1$: aliasing. The sum over $(j, n)$ of $e(r\varphi_1(x_0(j, n)))$ is then a two-variable exponential sum with a cube-root phase and derivative above $1$, exactly the situation in which van der Corput's A- and B-processes (exponent pairs) are the only tools; it is the Poisson dual of the original sum $S(r, R)$ restricted to the stationary set. **Open; no elementary proof.** This is h172's "one chance coincidence per sweep", now with its exact phase: equidistribution of $2^{-2/3}n^{2/3}(jY)^{1/3} + nj/4 \bmod 1$ over the windows $(j, n)$, $j \in [J, X)$, $n \le 0.875j/J$, with weights $w_{j,n}$.

## 6. What the route gives, and the corrected bookkeeping

(a) With $\mathbf 1^{\mathsf T}G\mathbf 1$ in place of $\lambda_{\max}$ the $m$-loss disappears (Section 3), so IF (MS) holds the range is the "pre-asymptotic" one of h172 everywhere: $\sum_k|A_k|^2 \le T'/12 \le CX|B'|/12$, $\sum_k|A_k| \le \sqrt{K_0CX|B'|/12} = \sqrt{1.1447\gamma^{-1/3}\cdot C\cdot14.3\gamma^{-1}X/(12\varepsilon^2)} = 1.17\sqrt C\,X^{5/2}Y^{-2/3}/\varepsilon$; the requirement $\le 0.69\,\varepsilon\,Y^{1/3}$ gives $X \le (0.59/\sqrt C)^{2/5}\varepsilon^{4/5}Y^{2/5}$: **$\eta < 1/15$ conditionally on (MS)**, no exponent pair, no $1/18$. (Derived; the $\varepsilon$-optimisation against the smoothing error $\varepsilon\rho X$ per block is as in h159 and costs a constant.)

(b) Inputs that (MS) would need, by regime: A proved (Kuzmin–Landau); B: the B-process expansion with cancellation over $(r, j, \nu)$, or an exponent pair applied to the sums $\sum_x e(r\varphi_1(x, j))$ with $r\varphi_2 \in [1/4, 2rj\gamma]$ (derivative above $1/2$, aliasing); C: equidistribution of the cube-root phases of Section 5 (derivative $0.33rY/X^2$, aliasing). Both B and C are exponential sums with first derivative $\ge 1$, so the elementary toolkit (first and second derivative tests) does not close them; with the pair $(1/6, 2/3)$ applied inside B and C the route competes with the Farey route's $1/27$ only if the pair's saving on these dual sums beats the one on $S(r, R)$ itself, which is not established here. **Verdict: with elementary inputs the provable part of (MS) is regime A; (MS) as a whole is a sharp, well-posed hypothesis equivalent to square-root cancellation of $S(r, R)$ on average over the box, and it is NOT implied by the two-dimensional large-sieve inequality (which fails here by the factor $m$ and by the $NY/X^2$ term, both of which are artefacts of the worst coefficient vector).**

(c) Comparison with h172's numbers: the measured $\lambda_{\max}/|B| = 1.3$–$3.9$ (p123, band.py) bound $T'/X$ from above only; the regime-A analysis predicts that $T'/(X|B'|)$ is much closer to $1$ than $\lambda_{\max}/|B|$ at the bottom of the band, where the $NY/X^2$ term inflates $\lambda_{\max}$ (P2 below).

## 7. Registered predictions for `meansq.py` (no data seen; each run is $X^2$ kernel evaluations, under a minute for $Y = 10^7$ and about three minutes for $Y = 10^8$ at $X = \sqrt Y$)

`meansq.py Y e eps` prints `total_rel` $= T'/(X|B'|)$ and the four regime shares relative to the diagonal.

- **P1** ($Y = 10^7$, $e = 0.5$, $\varepsilon = 0.25$; $m = 0.74$, $J = 1581$): `total_rel` $\in [0.8, 1.6]$; the share of $j \le m$ is $\le 0.05$ in absolute value (Section 3 predicts $\lesssim 2m/N = 0.017$ up to constants); the share of $m < j < J/2$ is $\le 0.15$ in absolute value; the two remaining shares ($J/2 \le j < J$, $j \ge J$) carry whatever deviation from $1$ there is.
- **P2** ($Y = 10^7$, $e = 0.40$, $\varepsilon = 0.25$; $Y/X^2 = 25$): `total_rel` $\in [0.6, 1.6]$ although $\lambda_{\max}/|B| = 2.8$ there (band.py): the mean square does not see the $NY/X^2$ inflation. If instead `total_rel` $> 2$, the stationary values of regime C are biased toward $0 \bmod 1$ and Section 5's equidistribution picture is wrong.
- **P3** ($Y = 10^8$, $e = 0.5$, $\varepsilon = 0.25$; $m = 1.6$): `total_rel` $\in [0.8, 1.6]$, share of $j \le m$ $\le 0.05$.
- **P4** ($Y = 10^7$, $e = 0.5$, $\varepsilon = 0.5$; $m = 1.5$, $N = 42$): `total_rel` $\in [0.8, 1.8]$; the share of $j \le m$ $\le 0.1$ (it scales like $m/N = 0.14\varepsilon^2 = 0.035$ up to constants, four times P1's).

If P1–P4 hold, (MS) is supported at the accessible sizes with the regime-A mechanism confirmed; they do not test the asymptotic regimes B and C beyond $Y = 10^8$.

## 8. Summary of labels

- Only $T' = \sum_{B'}|S|^2$ (coefficients $\equiv 1$, no $r = 0$ line) enters the Cauchy–Schwarz-over-cells route: **proved** (inspection of h172's chain; $w_k(0, \cdot) = 0$).
- $\partial_x\varphi_1 = -\varphi_2$; $\varphi_1$ frozen across every $\theta_2$-window: **proved**.
- Regime A ($rj \le J/2$): relative $\le 17c_0\,\varepsilon\,Y^{-1/6}\ln^2Y$: **proved** (Kuzmin–Landau, partial summation). The clusters do not cost in $T'$: **proved** as part of A.
- Regime B main term within budget iff $\eta \le 1/18$: **derived**; its error terms: **open**.
- Regime C $=$ equidistribution of $2^{-2/3}n^{2/3}(jY)^{1/3} + nj/4$ over windows, derivative $0.33rY/X^2$: **derived**; the equidistribution: **open** (aliasing; exponent-pair territory).
- Conditional range on (MS): $\eta < 1/15$ with no exponent pair: **derived**. Unconditional gain of this route over the Farey route: **none** at present.
- P1–P4: **registered**, not run.
