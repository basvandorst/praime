# h177: the Fresnel decomposition of the tilted part (loops 1091–1098)

Fork h177, 26 Dec 2026, 05:38–05:50 UTC. Inputs: GAP_25DEC.md sections 206, 213; `gap/h171/NOTE.md` (three-term form), `gap/h176/NOTE.md` (crossing data). Scripts here: `fresnel.py` (run 1, refuted the first registration), `fresnel2.py` (run 2, corrected phase), `passages.py` (exact partition of two blocks into Farey cell passages), `dbg.py`; outputs `fresnel.json`, `fresnel2.json`, `passages_440000.json`, `passages_700000.json`, logs. Registrations: `PREDICTION.txt` (sha in `REGISTERED.sha256`, 05:39 UTC, before any run) and `PREDICTION2.txt` (05:46 UTC, after run 1, before run 2). Setting throughout: $Y = 10^{12}$, blocks $X < x \le 2X$ with $X = 1.9\cdot10^5, 3\cdot10^5, 4.4\cdot10^5, 7\cdot10^5$ ($X = Y^{0.44}$ to $0.7\sqrt Y$).

## 0. Summary

1. **Exact partition (proved).** Every $x$ of a block lies in exactly one *passage* $(k, n, j)$: $k$ its minimiser, $j = \mathrm{round}(k\beta^{\prime}_x) \bmod k$, $n = \mathrm{round}(Y/x^2 - j/k)$. The tilted sum $C_{\rm tilt} = \sum_x\psi(Y/x - a_x)$ is the sum of the passage sums $B_{k,n,j}$. Checked: $\sum B = C_{\rm tilt}$ to $10^{-9}$ on both blocks ($3196$ and $3110$ passages).
2. **Local law at a passage (derived; registered and confirmed).** With $L = n + j/k$, $x_\ast = \sqrt{Y/L}$, $\gamma_\ast = Y/x_\ast^3$, $t = x - x_\ast$, on cell $k$ near its crossing
$$Y/x - a_x \equiv c_0 - \tfrac jk\,x + \gamma_\ast t^2 + k^2\gamma_\ast + 2k\gamma_\ast|t| \pmod 1,\qquad c_0 = \{2\sqrt{YL}\} = \{2\sqrt{Y(nk + j)/k}\},$$
so the passage sum is a sawtooth of a parabola with $k$ interleaved phases $c_0 - j\rho/k$ ($\rho = x \bmod k$). The base phase is the **Voronoi phase** $2\sqrt{YL}$. (Run 1 had used $c_0 = \{Y/x_\ast\}$, which drops the fractional offset $n x_\ast$ of the non-integer $x_\ast$; it was refuted, median error $57$ %; the corrected law has median error $2.5$ %, slope $1.001$, correlation $0.9999$ for $k = 1$, and reproduces $97$–$100$ % of the $k = 1, 2, 3$ passages within $10$ % $+ 2$.)
3. **Closed form for resolved passages (derived; confirmed on $k \le 20$).** With $F_V(c) = \int_{-V}^{V}\psi(c + u^2)\,du$ and $V = \sqrt{\gamma_\ast}\,\times$(half-extent of the passage),
$$B_{k,n,j} = \frac{\gamma_\ast^{-1/2}}{k}\sum_{\rho = 0}^{k-1}F_V\!\bigl(c_0 - j\rho/k\bigr) + O(1),\qquad\text{and for }V \gg 1:\quad B = \gamma_\ast^{-1/2}k^{-3/2}F(kc_0) + O(1),$$
$F(c) = -\frac{1}{\pi\sqrt2}\sum_{m \ge 1}m^{-3/2}\sin 2\pi(mc + \tfrac18)$, $\mathrm{rms}_cF = 0.1745$, $\max|F| \le 0.588$. The $k$ classes average $F$ over the $k$-th roots of unity, leaving the Fourier modes $m \equiv 0 \pmod k$: $k^{-3/2}F(kc_0)$ with $kc_0 = \{2\sqrt{Yk(nk + j)}\}$.
4. **Two regimes (derived from the cell widths; seen in the data).** A passage of denominator $k$ has half-length $\approx 0.44\gamma^{-2/3}/k$ in $x$ (Farey width $1/(kK_0)$ in $\beta^{\prime}$ over the slope $2\gamma$), so $V_k \approx 0.44\gamma^{-1/6}/k$. For $k \lesssim 0.4\gamma^{-1/6}$ ("resolved") the Fresnel integral is complete; for $k \gtrsim \gamma^{-1/6}$ ("narrow") the passage is shorter than the Fresnel zone and, for $k \gtrsim K_0/3$, shorter than $k$: the classes are not populated, the continuum law fails (correlation $0.07$ and $-0.06$ for $k > 20$ at $Y = 10^{12}$), and the passage sum is a short sum of $\psi$ along the rational rotation $j/k$ with rms $\approx 1$.
5. **The trivial bounds (derived).** Resolved part: $\sum_{k \le k_1}\varphi(k)\,S\,\gamma^{-1/2}\,0.59k^{-3/2} \le 0.36\,Y^{5/12}X^{-1/4} = 0.36\,Y^{1/3 - \eta/4}$ at $X = Y^{1/3 + \eta}$ ($S = 0.75Y/X^2$ sweeps per block): $o(\mu)$ on the whole band above the bottom, with no cancellation. Narrow part: the number of narrow passages is $\sum_{k \le K_0}\varphi(k)\cdot S \approx 0.30\,Y^{1/3}$ (measured $0.32$, $0.31$), each a bounded sum of rms $\approx 1$: trivial size $\approx 0.3Y^{1/3}$ against the block mean $0.48Y^{1/3}$, i.e. **bounded ratio, not $o(\mu)$**. The claim of section 213 ("the trivial bound over bumps gives $Y^{1/2}X^{-1/2}\log K_0$") holds for the resolved cells only; it is false for the narrow cells, which carry most of the points of the block (the resolved cells hold $\approx 1.2k_1/K_0 \approx 0.5\gamma^{1/6}$ of the measure).
6. **Measured totals** ($Y = 10^{12}$, block mean $\mu_{\rm bl} = 0.48Y^{1/3} = 4800$): $C_{\rm tilt} = -323$ ($X = 4.4\cdot10^5$) and $-519$ ($X = 7\cdot10^5$), dominated by the $k = 1$ passages ($-242$ from $4$ crossings; $-574$ from $2$); $\sum|B| = 3085$ and $3515$ ($0.64\mu_{\rm bl}$, $0.73\mu_{\rm bl}$), of which the narrow passages $k > 20$ carry $1735$ and $2217$ with net sums $-43$ and $-2.5$, i.e. square-root cancellation ($\sqrt{2700} \approx 52$).
7. **Verdict.** "$V - \mu = o(\mu)$ at every $Y$ on the whole band" is **not** proved. What is proved (modulo the $O(1)$ per passage, item 3) is an exact reduction: the tilted part equals an explicit Voronoi-type sum over the resolved Farey crossings (which is $o(\mu)$ trivially) plus the sum over $\approx 0.3Y^{1/3}$ narrow passages, each a bounded sum of $\psi$ along the rotation $j/k$ with base phase $2\sqrt{Y(nk + j)/k}$. The every-$Y$ statement is the cancellation among these $\approx 0.3Y^{1/3}$ bounded terms; it is the incoherent residual $Q$ of sections 185 and 192 in passage language.

## 1. The local law (derived; proved up to the stated error terms)

Fix a block and a cell $k$ with crossing level $L = n + j/k$, $\gcd(j, k) = 1$. Put $x_\ast = \sqrt{Y/L}$, so $Y/x_\ast^2 = L$, and $\gamma_\ast = Y/x_\ast^3$. For $x = x_\ast + t$:

$$\frac{Y}{x^2} = L - 2\gamma_\ast t + 3\gamma_\ast\frac{t^2}{x_\ast} - \dots,\qquad \frac Yx = \frac{Y}{x_\ast} - Lt + \gamma_\ast t^2 - \gamma_\ast\frac{t^3}{x_\ast} + \dots$$

(a) $\beta^{\prime} - j/k \equiv -2\gamma_\ast t + O(\gamma_\ast t^2/x_\ast)$, hence on the cell $\|k\beta^{\prime}\| = 2k\gamma_\ast|t| + O(k\gamma_\ast t^2/x_\ast)$ and $a_x = 1 - k^2\gamma_x - 2k\gamma_\ast|t| + O(k\gamma t^2/x)$ (the cell of $k$ near $j/k$ is the set where $k$ is the minimiser; inside it $a = 1 - k^2\gamma - \|k\beta^{\prime}\|$ by h139/h171).

(b) $Y/x - a_x \equiv Y/x_\ast - Lt + \gamma_\ast t^2 + k^2\gamma_\ast + 2k\gamma_\ast|t| \pmod 1$ up to $O(\gamma t^3/x + k\gamma t^2/x)$. Since $Y/x_\ast = Lx_\ast$ and $Lt = Lx - Lx_\ast$,
$$Y/x_\ast - Lt = 2Lx_\ast - Lx = 2\sqrt{YL} - nx - \tfrac jk x \equiv 2\sqrt{YL} - \tfrac jk x \pmod 1 .$$
This is the law of Summary item 2. The error terms: $\gamma t^3/x \le \gamma(3\gamma^{-1/2})^3/x = 27\gamma^{-1/2}/x = 27\sqrt{x/Y} \to 0$ on the Fresnel zone, and $k\gamma t^2/x \le 9k/x \to 0$. **Label: proved (Taylor expansion, two terms), with explicit error terms; confirmed numerically (P2a$^{\prime}$: $97$ %, $100$ %, $100$ % of the $k = 1, 2, 3$ passages within $10$ % $+ 2$).**

Run 1 used $c_0 = \{Y/x_\ast\}$ and the classes $t \bmod k$; this is wrong because $x_\ast$ is not an integer and $Lt = L(x - x_\ast)$ is not $\equiv -\tfrac jk t$. `dbg.py` shows the failure at the level-$2$ crossing of the block $X = 7\cdot10^5$ ($\{Y/x\} = 0.1247$ at the crossing against $\{Y/x_\ast\} = 0.5624$; the corrected $c_0 = \{2\sqrt{2Y}\} = 0.1247$).

## 2. The passage sum (derived; confirmed where the classes are populated)

Within class $\rho = x \bmod k$ the phase is $c_\rho + \gamma_\ast(|t| + k)^2 + O(k^2\gamma)$ with $c_\rho = c_0 - j\rho/k$ and $t$ running over an arithmetic progression of step $k$ (the $2k\gamma|t|$ term completes the square up to a shift of $|t|$ by $k$ and the constant $k^2\gamma$, which is the $k^2\gamma_\ast$ term; both are $O(k\sqrt\gamma)$ in the scaled variable, negligible for resolved passages). The Riemann sum over the progression gives
$$\sum_{x \in \text{class }\rho}\psi(\dots) = \frac{1}{k\sqrt{\gamma_\ast}}\int_{-V}^{V}\psi(c_\rho + v^2)\,dv + O(1) = \frac{\gamma_\ast^{-1/2}}{k}F_V(c_\rho) + O(1),$$
with $V = \sqrt{\gamma_\ast}\,T$ for a passage of half-extent $T$ in $x$ (the step $k\sqrt{\gamma_\ast}$ in $v$ is small iff $k \ll \gamma^{-1/2}$, true for all $k \le K_0 = 1.14\gamma^{-1/3}$). Summing the $k$ classes gives Summary item 3. For $V \to \infty$, $F_V \to F$ with
$$F(c) = \int_{\mathbb R}\psi(c + u^2)\,du = -\sum_{m \ne 0}\frac{e(mc)}{2\pi im}\int e(mu^2)\,du = -\frac{1}{\pi\sqrt2}\sum_{m \ge 1}\frac{\sin 2\pi(mc + 1/8)}{m^{3/2}}$$
(Fresnel: $\int e(mu^2)du = e(\pm1/8)/\sqrt{2|m|}$), and $\frac1k\sum_\rho F(c_0 - j\rho/k) = \sum_{l \ne 0}\hat F(lk)e(lkc_0) = k^{-3/2}F(kc_0)$ since $\hat F(m) \propto |m|^{-3/2}$. **Label: derived; the $O(1)$ per class is the Riemann-sum error of a bounded function of bounded variation $O(1)$ per period, not written out.**

Numerics (`passages.py`, exact partition, every passage, $V$ from the measured half-extent):

| $k$ | passages | points | mean $V$ | $\sum\lvert B\rvert$ | $\sum\lvert\text{pred}\rvert$ | corr | slope | rms resid | rms $B$ |
|---|---|---|---|---|---|---|---|---|---|
| $X = 4.4\cdot10^5$: $1$ | $4$ | $15\,350$ | $4.7$ | $379$ | $389$ | $1.000$ | $0.98$ | $4.2$ | $110$ |
| $2$–$3$ | $12$ | $23\,900$ | $2.0$ | $155$ | $163$ | $0.994$ | $0.92$ | $2.4$ | $15.8$ |
| $4$–$8$ | $69$ | $48\,919$ | $0.78$ | $313$ | $343$ | $0.983$ | $0.92$ | $1.3$ | $6.2$ |
| $9$–$20$ | $412$ | $120\,808$ | $0.31$ | $503$ | $558$ | $0.85$ | $0.77$ | $0.96$ | $1.6$ |
| $21$–$50$ | $2416$ | $218\,424$ | $0.09$ | $1564$ | $883$ | $0.07$ | $0.13$ | $0.99$ | $0.90$ |
| $51$–$200$ | $283$ | $12\,599$ | $0.04$ | $171$ | $50$ | $-0.06$ | $-0.20$ | $0.96$ | $0.91$ |
| $X = 7\cdot10^5$: $1$ | $2$ | $17\,577$ | $5.8$ | $574$ | $567$ | — | $1.01$ | $4.6$ | $319$ |
| $2$–$3$ | $4$ | $15\,938$ | $2.3$ | $98$ | $105$ | $0.999$ | $0.93$ | $2.6$ | $25$ |
| $4$–$8$ | $27$ | $51\,963$ | $1.0$ | $219$ | $246$ | $0.99$ | $0.94$ | $1.6$ | $9.8$ |
| $9$–$20$ | $159$ | $125\,742$ | $0.42$ | $407$ | $448$ | $0.94$ | $0.88$ | $1.2$ | $3.4$ |
| $21$–$50$ | $996$ | $286\,240$ | $0.15$ | $820$ | $704$ | $0.43$ | $0.53$ | $1.1$ | $1.1$ |
| $51$–$200$ | $1922$ | $202\,540$ | $0.05$ | $1397$ | $510$ | $-0.03$ | $-0.10$ | $1.2$ | $1.1$ |

Registered items: P1$^{\prime}$ ($k = 1$ law) median error $0.025$, slope $1.001$, correlation $0.99986$ on $24$ unclipped crossings: **holds**. P2a$^{\prime}$: $0.97, 1.00, 1.00$: **holds**. P2b$^{\prime}$ (class form, $k = 2, 3$): $0.94, 0.96$ within $25$ % $+ 2$: **holds**; the closed form $k^{-3/2}F(kc_0)$ on the resolved cases: $7/9$ and $3/3$ within $25$ %: **holds** (just). P3 ($|E| \le 480$ outside the $k \le 3$ windows): $58, 76, 108, 48$: **holds**. P4 (rms of $B_1\gamma_\ast^{1/2}$ in $[0.13, 0.23]$): $0.226$: **holds** (at the edge; the prediction $0.1745$ is the full-Fresnel rms and the measured bumps include the cell truncation at $V \approx 2$–$6$). The first registration's P1 and P2a **failed** ($0.57$, $0.80$, $0.78$; $0.31$, $0.26$, $0.31$) for the reason in Section 1; P3 and P4 held in both runs.

## 3. Two regimes and the trivial bounds (derived)

Cell geometry (h159, Farey intervals at level $K_0$): the minimiser cell of $k$ around $j/k$ has width $\approx 2/(kK_0)$ in $\beta^{\prime}$; with $d\beta^{\prime}/dx = -2\gamma$ its half-length in $x$ is $T_k \approx 1/(2\gamma kK_0) = 0.44\gamma^{-2/3}/k$, so $V_k = \sqrt\gamma\,T_k = 0.44\gamma^{-1/6}/k$ (measured mean $V$: $4.7, 2.0, 0.78, 0.31, 0.09, 0.04$ for the $k$-ranges above at $\gamma_c = 3.4\cdot10^{-6}$, where $0.44\gamma_c^{-1/6} = 3.6$: consistent). Number of points in a passage: $2T_k \approx 0.88\gamma^{-2/3}/k$, equal to $k$ at $k \approx 0.94\gamma^{-1/3} = 0.82K_0$.

*Resolved passages* ($V_k \ge 1$, $k \le k_1 = 0.44\gamma^{-1/6}$): $|B| \le 0.59\gamma^{-1/2}k^{-3/2} + O(1)$, $\varphi(k)S$ of them per $k$ with $S = 0.75Y/X^2$ sweeps per block. Sum: $0.75\cdot0.59\cdot(6/\pi^2)\cdot2k_1^{1/2}\,(Y/X^2)\,\gamma^{-1/2} = 0.36\,Y^{5/12}X^{-1/4}$. At $X = Y^{1/3 + \eta}$ this is $0.36Y^{1/3 - \eta/4}$: **$o(\mu)$ on the whole band for every fixed $\eta > 0$ by the trivial bound**, and the measured resolved sums ($847$ and $891$ for $k \le 8$ against $0.36Y^{5/12}X^{-1/4} = 1400, 1240$) agree in order. **Label: derived (uses the closed form and $\max|F|$).**

*Narrow passages* ($k > k_1$): count $\approx \sum_{k \le K_0}\varphi(k)\,S = (3/\pi^2)K_0^2\cdot0.75Y/X^2 = 0.30Y^{1/3}$ (measured $3196/10^4 = 0.32$, $3110/10^4 = 0.31$). Each is a short sum of $\psi$ along the rotation $j/k$ (at most $0.88\gamma^{-2/3}/k$ terms, fewer than $k$ for $k > 0.82K_0$), of rms $\approx 1$ (measured $0.9$–$1.2$). The best provable bound per passage is the discrepancy of the rotation, $O(\sum\text{partial quotients of }j/k)$, whose average over $j$ is $\asymp\ln^2k$: trivial total $\approx 0.3Y^{1/3}\ln^2K_0$, **above** the block mean $0.48Y^{1/3}$. The measured net sums of the narrow passages are $-43$ and $-2.5$ for $2700$–$2900$ passages: the cancellation is of square-root type and it is not proved. **Label: derived (count), computed (sizes).**

So the statement of section 213, "trivial bound over bumps gives $Y^{1/2}X^{-1/2}\log K_0$ at every $Y$", is **refuted** as a statement about the whole tilted part: it holds for the resolved cells ($k \le 0.44\gamma^{-1/6}$), whose measure is $\approx 1.2k_1/K_0 = 0.46\gamma^{1/6} \to 0$; the narrow cells hold the rest of the block and are the incoherent residual.

## 4. Assembly with section 201 (derived; the honest stopping point)

The resolved part is $\sum_{k \le k_1}\sum_{n, j}\gamma_\ast^{-1/2}k^{-3/2}F(2\sqrt{Yk(nk + j)}) + O(\#)$, a Voronoi-type sum with the smooth amplitude $x_\ast^{3/2}Y^{-1/2}k^{-3/2}$: the coherent response-law sum of sections 188 and 201 restricted to small $k$. It needs no bound: it is $o(\mu)$ trivially (Section 3). The narrow part is $\sum_{k > k_1}\sum_{n, j}B_{k,n,j}$ with
$$B_{k,n,j} = \sum_{x \in I_{k,n,j}}\psi\bigl(c_0 - \tfrac jkx + O(\gamma T_k^2)\bigr) = \sum_{m \ne 0}\frac{-e(mc_0)}{2\pi im}\sum_{x \in I}e(-mjx/k) + O(\gamma T_k^2\cdot|I|),$$
$c_0 = \{2\sqrt{Y(nk + j)/k}\}$, $I$ the passage interval. The inner geometric sum $G_m(I, j/k)$ has $|G_m| \le \min(|I|, 1/(2\|mj/k\|))$ and depends on $j$ only through $mj \bmod k$ and on the end points of $I$. So the narrow part is
$$\sum_{m \ne 0}\frac{-1}{2\pi im}\sum_{k_1 < k \le K_0}\ \sum_{j \bmod k}^{\ast}\ \sum_{n}e\bigl(2m\sqrt{Y(nk + j)/k}\bigr)\,G_m(I_{k,n,j}, j/k),$$
an exponential sum over the Farey crossings with the Voronoi phase and an amplitude that is arithmetic in $j \bmod k$ (large on the thin set $\|mj/k\| \lesssim 1/|I|$) and smooth in $n$. This is not the smooth bilinear sum of h163's response-law model (section 201 bounds that one); it is the arithmetic remainder of that model in explicit form, and its trivial bound is of the order of $\mu$ (Section 3). Nothing in sections 193, 201 or 204–206 bounds it. **Where it stops:** the every-$Y$ constant on the top of the band is equivalent to
$$\sum_{k_1 < k \le K_0}\sum_{j \bmod k}^{\ast}\sum_{n \le S}B_{k,n,j} = o(Y^{1/3})\quad\text{at every }Y,$$
a sum of $0.3Y^{1/3}$ bounded terms whose signs are sawtooth sums along rational rotations with Voronoi base phases. Square-root cancellation (what the data show) would give $Y^{1/6}$; any power saving would do; the trivial bound does not.

## 5. What is new relative to sections 206 and 213

- The base phase of every cell passage is the Voronoi phase $2\sqrt{YL}$, $L = (nk + j)/k$, not $\{Y/x_\ast\}$ (section 213's crossing model used the latter implicitly through the measured $\psi(\phi_\ast)$; the registered test with $\{Y/x_\ast\}$ failed, the Voronoi phase passes with correlation $0.9999$).
- The tilted part is an exact sum over Farey cell passages; the resolved ones are explicit Fresnel amplitudes $\gamma_\ast^{-1/2}k^{-3/2}F(kc_0)$ with $\mathrm{rms}F = 0.1745$ and are $o(\mu)$ by the trivial bound; the narrow ones number $0.30Y^{1/3}$ and are not controlled.
- The "whole band from the trivial bound" of section 213 is withdrawn; what survives is the reduction of Section 4.

## 6. Files

`PREDICTION.txt`, `PREDICTION2.txt`, `REGISTERED.sha256`; `fresnel.py` / `fresnel.json` / `fresnel.log` (run 1, refuted); `fresnel2.py` / `fresnel2.json` / `fresnel2.log` (run 2); `passages.py` / `passages_440000.json` / `passages_700000.json` / logs; `dbg.py`.
