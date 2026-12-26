# h180: the narrow-passage sum, exactly, and what bounds it (loops 1107–1112)

Fork h180, 26 Dec 2026, 05:47–05:58 UTC. Inputs: GAP_25DEC.md sections 185, 188, 192, 201, 215; `gap/h177/PROOF.md` (Fresnel decomposition, local law with the Voronoi phase), `gap/h163/REPORT.md` sections 4–5, `gap/h150/NOTE.md`. Files here: `PREDICTION.txt` (sha256 in `REGISTERED.sha256`, 05:48:12 UTC, before any run), `narrow.py`, `narrow.json`, `narrow.log`. Setting: $Y = 10^{10}$, blocks $X < x \le 2X$ with $X = 63\,096 = Y^{0.48}$ and $X = 10^5 = Y^{0.5}$; $Y^{1/3} = 2154$, block mean $\mu_{\rm bl} = 0.48Y^{1/3} = 1034$.

Sign convention: as in h177, $B_{k,n,j} = \sum_{x \in I}\psi(Y/x - a_x)$ and $C_{\rm tilt} = \sum B$ (the brief's $-\sum\psi$ is the same object with the sign flipped).

## 1. The narrow passage sum, exactly (derived)

A passage $(k, n, j)$, $\gcd(j, k) = 1$, is the set $I$ of $x$ in the block whose minimiser is $k$ and whose $\{Y/x^2\}$ lies in the Farey cell of $j/k$ at level $L = n + j/k$; $x_\ast = \sqrt{Y/L}$, $\gamma_\ast = Y/x_\ast^3$, $t = x - x_\ast$. By h177's local law (proved by Taylor with explicit errors, refereed numerically with correlation $0.9999$ at $k = 1$),

$$Y/x - a_x \equiv c_0 - \tfrac jk x + q(t) \pmod 1,\qquad c_0 = \{2\sqrt{YL}\} = \{2\sqrt{Y(nk + j)/k}\},\qquad q(t) = \gamma_\ast t^2 + k^2\gamma_\ast + 2k\gamma_\ast|t|,$$

with error $O(\gamma t^3/x + k\gamma t^2/x)$. **Size of $q$ on a narrow passage.** The cell of $j/k$ has half-width $(T_0 - k^2\gamma)/k$ in $\beta^{\prime}$ ($T_0 = 1.31\gamma^{1/3}$, the Farey interval $E_{k,j} = \{|k\beta^{\prime} - j| < t - k^2\gamma\}$ of h159 at $t = T_0$), hence half-length $t_{\max} = (T_0 - k^2\gamma)/(2k\gamma)$ in $x$, and

$$\max q = k^2\gamma + (T_0 - k^2\gamma) + \frac{(T_0 - k^2\gamma)^2}{4k^2\gamma} \le T_0 + \frac{0.43}{k^2\gamma^{1/3}}.$$

For $k \ge k_1 = 0.44\gamma^{-1/6}$ the last term is $\le 2.2\gamma^{1/3}$, so $q = O(\gamma^{1/3}) = O(1/K_0)$ on every narrow passage: small, but not negligible against the $m$-th harmonic once $|m| \gtrsim K_0$. With $\psi(v) = -\sum_{m \ne 0}e(mv)/(2\pi im)$,

$$B_{k,n,j} = \sum_{m \ne 0}\frac{-e(mc_0)}{2\pi im}\,G_m(I, j/k) + E_q,\qquad G_m(I, j/k) = \sum_{x \in I}e(-mjx/k),$$

where $E_q$ collects the effect of $q$: $|E_q| \le \sum_{0 < |m| \le M}\frac{|I|\,2\pi|m|\max q}{2\pi|m|} + (\text{tail of }\psi\text{ beyond }M) \le 2M|I|\max q + O(|I|/M + 1)$; with $M = \gamma^{-1/6}$ this is $O(|I|\gamma^{1/6}) + O(1)$ per passage, i.e. $o(1)$ per point. The geometric sum has $|G_m| \le \min(|I|, 1/(2\|mj/k\|))$, depends on $j$ only through $mj \bmod k$ and on the end points of $I$ (not on $c_0$); $|I| \approx 0.88\gamma^{-2/3}/k$, which is below $k$ for $k > 0.82K_0$ and between $k$ and $K_0^2/k$ otherwise. **Label: derived; the error bookkeeping is explicit, the $O(1)$ per passage is h177's Riemann-sum remainder.**

**The block's narrow sum.** With $S = 0.75Y/X^2$ sweeps (levels $n$) per block and $K_0 = 1.14\gamma^{-1/3}$,

$$S_{\rm nar} = \sum_{m \ne 0}\frac{-1}{2\pi im}\sum_{k_1 < k \le K_0}\ \sum_{j \bmod k}^{\ast}\ \sum_{n}e\bigl(2m\sqrt{Y(nk + j)/k}\bigr)\,G_m(I_{k,n,j}, j/k) + \sum E_q.$$

**The $n$-sum is trivial at the top of the band.** $L$ runs over $[Y/(4X^2), Y/X^2]$, an interval of length $S = 0.75Y/X^2$: at $X = \sqrt Y$ there is at most one level $n$ per $(k, j)$, at $X = Y^{0.48}$ at most two. The phase $f(n) = 2m\sqrt{Y(n + j/k)}$ has $f^{\prime}(n) = m\sqrt{Y/L} \approx mX \gg 1$, so even where several levels exist the $n$-sum is not a van der Corput sum; its B-process dual is the $x$-sum we started from (Voronoi self-duality, section 188). So the structure of $S_{\rm nar}$ at the top of the band is the $(k, j)$ sum alone: with $N = nk + j$ running over the $\varphi(k)$ residues coprime to $k$ in one interval of length $k$ (one level), $S_{\rm nar} = \sum_m\frac{-1}{2\pi im}\sum_{k}\sum_{N}^{\ast}w_{m,k}(N \bmod k)\,e\bigl(2m\sqrt{YN/k}\bigr)$ with $w_{m,k}(j) = G_m(I_{k,j}, j/k)$: about $(3/\pi^2)K_0^2 S \approx 0.30\,Y^{1/3}$ terms (the count at $Y = 10^{12}$; here $0.44\,Y^{1/3}$, Section 2), each of size up to $|I|$ but of rms $\approx 1$ after the $m$-sum.

**The phase is in the random regime.** $g(N) = 2m\sqrt{YN/k}$ over $k$ consecutive $N$ near $nk$: $g^{\prime} = m\sqrt{Y/(kN)} \approx m\sqrt Y/(k\sqrt n) \ge mY^{1/3}$ for $k \le Y^{1/6}$, and $g^{\prime\prime} = -\tfrac m2\sqrt{Y/k}\,N^{-3/2} \approx -\tfrac m2\sqrt Y\,k^{-2}n^{-3/2}$, which at $k \approx K_0 \approx Y^{1/6}$ is $\approx \tfrac m2 Y^{1/6} \gg 1$. The second-derivative test gives $k\sqrt{g^{\prime\prime}} + 1/\sqrt{g^{\prime\prime}} \approx Y^{1/4} \gg k$: useless. The B-process (Poisson) turns the $k$ terms into $|g^{\prime\prime}|k \approx mY^{1/3}/4 \gg k$ dual terms: no gain. So for each $(m, k)$ the sum over $N$ is $k$ phases that each move by more than a full turn: the "random regime", where the trivial bound $k$ is the only one known in general and square-root size $\sqrt k$ is the heuristic. (Equivalently $\sum_N e(\alpha\sqrt N)$ with $\alpha = 2m\sqrt{Y/k} \approx Y^{5/12}$ over a short range of length $Y^{1/6}$ near $N \approx Y^{1/6}$: $\alpha/\sqrt N \approx Y^{1/3} \gg$ length.) **Label: derived.**

## 2. Numbers (computed; predictions registered before the run)

| | $X = 63\,096$ | $X = 10^5$ |
|---|---|---|
| points, passages, narrow passages | $63\,096$, $960$, $955$ | $10^5$, $961$, $956$ |
| $K_0$ (centre), $k_1$ (centre) | $50.1$, $2.9$ | $79.4$, $3.7$ |
| $C_{\rm tilt} = \sum B$ (check $\sum_{\rm passages}B$) | $-137.7$ ($-137.7$) | $-91.1$ ($-91.1$) |
| resolved ($k \le k_1$): net, $\sum\lvert B\rvert$ | $-84.8$, $173.6$ | $-73.7$, $150.3$ |
| narrow: net, $\sum\lvert B\rvert$, $\sqrt{\sum B^2}$, rms | $-52.9$, $660.0$, $32.5$, $1.05$ | $-17.4$, $636.5$, $32.1$, $1.04$ |
| narrow $\sum\lvert B\rvert / \mu_{\rm bl}$ | $0.638$ | $0.616$ |
| first harmonic $m = \pm1$: $\sum T_1^2/\sum B^2$, net $T_1$ | $0.351$, $-6.0$ | $0.164$, $-4.7$ |
| $m = \pm2$: $\sum T_2^2/\sum B^2$ | $0.042$ | $0.102$ |
| P1 random-regime test: $k$ tested, fraction in $[0.3, 3]$, median ratio | $26$, $0.81$, $0.84$ | $41$, $0.95$, $1.02$ |

By $k$-range ($X = 63\,096$ / $10^5$): $k = 1$: $2$ / $1$ passages, net $-86.9$ / $-62.2$, length $1794$ / $1202$; $k = 2$–$3$: $6$ / $3$, net $+1.5$ / $+10.4$; $k = 4$–$8$: $33$ / $14$, net $-37.7$ / $-26.0$, rms $2.95$ / $7.26$; $k = 9$–$20$: $199$ / $80$, net $-16.4$ / $-14.0$, rms $0.97$ / $1.84$; $k = 21$–$50$: $679$ / $479$, net $+0.7$ / $-1.8$, rms $0.86$ / $0.83$, mean length $35$ / $95$; $k = 51$–$100$: $41$ / $384$, net $+1.1$ / $+2.6$, rms $0.49$ / $0.67$, mean length $8.7$ / $36.7$.

Verdicts on the registered predictions: **P1 holds** ($0.81 \ge 0.80$, $0.95$; medians $0.84$, $1.02$: the per-$k$ sums $\sum_j G_1e(c_0)$ have exactly square-root size, the random regime). **P2 fails**: $955$–$956 = 0.44\,Y^{1/3}$ narrow passages, above the registered $[0.20, 0.40]Y^{1/3}$ taken from h177's $0.30$ at $Y = 10^{12}$ (the count formula $(3/\pi^2)K_0^2S$ gives $0.67Y^{1/3}$ here; the measured count is between; the constant is not stable at these sizes). **P3 holds**: $|{\rm net}| = 52.9, 17.4 \le 3\sqrt{\sum B^2} = 97.4, 96.4$ ($1.6\sigma$ and $0.5\sigma$). **P4 fails**: the first harmonic carries $0.35$ and $0.16$ of $\sum B^2$, not $\ge 0.4$; the higher harmonics dominate because a narrow passage of $|I| \approx k$ points along the rotation $j/k$ is near a full period, where the $m = 1$ geometric sum is small and the harmonics with $\|mj/k\| \lesssim 1/|I|$ carry the sum. **P5 fails narrowly**: $\sum|B|_{\rm narrow}/\mu_{\rm bl} = 0.64, 0.62$ against $[0.15, 0.60]$ (h177 had $0.64$–$0.73$ for all passages at $Y = 10^{12}$; the narrow part alone is of the same order as the block mean, which is the point of P5, but the registered ceiling was too low).

Not done: a comparison with $Q$ of section 185 (needs the response-law model's $R$ at this $Y$; h150's code is not in this fork's scope; the identification narrow sum $= Q$ up to the resolved Voronoi part is h177's Section 4 and is not tested here).

## 3. The theorem that would give 48 (stated, not claimed)

**Theorem N (wanted).** For every integer $Y$ and every dyadic block $X$ with $Y^{1/3 + \eta} \le X \le \sqrt Y$,
$$\sum_{m \ne 0}\frac{1}{m}\sum_{k_1 < k \le K_0}\ \sum_{N \equiv j \ (k),\ (j, k) = 1}w_{m,k}(j)\,e\bigl(2m\sqrt{YN/k}\bigr) = o\bigl(Y^{1/3}\bigr),$$
with $w_{m,k}(j) = G_m(I_{k,j}, j/k)$ the geometric sums over the passage intervals ($|w| \le \min(|I|, 1/(2\|mj/k\|))$, $|I| \approx 0.88\gamma^{-2/3}/k$), and $N$ over the one or two levels of the block. Any power saving suffices (the trivial bound is $\asymp 0.3$–$0.6\,Y^{1/3}\ln^2K_0$, section 215 and Section 2); square-root cancellation, which the data show (P1, P3), would give $Y^{1/6}$.

**Structure.** Expanding $w_{m,k}(j) = \sum_{x \in I}e(-mjx/k)$ gives, for fixed $(m, k)$, a sum over $j \bmod k$ coprime to $k$ of $e(-mjx/k)\,e(2m\sqrt{Y(nk + j)/k})$: an additive character in $j$ times a phase $2m\sqrt{Y(nk + j)/k}$ whose increments in $j$ exceed a full turn ($g^{\prime} \approx mY^{1/3}$). This is not a Kloosterman sum (no multiplicative inverse appears; the arithmetic is only the coprimality and the character $e(-mjx/k)$), and not a van der Corput sum (the phase is in the random regime). It is a complete-ish sum over $j \bmod k$ against a "square-root" phase sampled at integers. **What is known (recall only).** Sums $\sum_{N \le M}e(\alpha\sqrt N)$ over a full initial range are classical (they are the Voronoi-series terms of the circle and divisor problems; bounds come from the B-process back to a lattice-point count); for a short range of length $M$ near $N_0$ with $\alpha/\sqrt{N_0} \gg M$ (derivative larger than the length) no bound below the trivial one is known in general: this is the regime excluded by every exponent-pair, Weyl and van der Corput method, which all require the phase derivative to be controlled relative to the length. Weighted by an additive character in $j$ and summed over $k \le K_0$ and $m$, the sum has no literature we know. The mean square over $Y$ (the variance law of sections 179, 185, $\mathrm{Var}\,Q = 0.0255T^2\ell$) is its square-root cancellation on average; the every-$Y$ statement is its square-root cancellation at each $Y$, and a single $Y$ offers no averaging.

## 4. Conclusion (honest)

1. **Proved/derived.** The narrow part of the tilted sum has the exact form of Section 1: a sum over $\approx 0.3$–$0.45\,Y^{1/3}$ Farey passages $(k, j)$ (one or two levels at the top of the band) of bounded terms $\sum_m e(mc_0)G_m/m$ with the Voronoi phase $c_0 = \{2\sqrt{Y(nk + j)/k}\}$ and geometric weights depending on $mj \bmod k$; the correction $q$ costs $o(1)$ per point. The $n$-sum carries no structure at the top of the band.
2. **Computed (registered).** The per-$k$ sums over $j$ have square-root size (P1 holds, medians $0.84$ and $1.02$); the narrow net sums are $0.5$–$1.6$ standard deviations of their own square sum (P3 holds); the narrow trivial bound is $0.62$–$0.64$ of the block mean (P5 failed on the ceiling, not on the order); the first harmonic is not dominant (P4 failed); the passage count constant is not yet stable ($0.44$ against $0.30$; P2 failed).
3. **Not bounded.** Nothing in sections 193, 201, 204–206 controls Theorem N: section 201 bounds the smooth bilinear part of the response law, and h163 estimates the arithmetic remainder at $0.010\mu$ by residue splitting *inside the model*; the narrow sum is that arithmetic remainder in exact form, and the data say it is of size $\sqrt{\#} \approx 30$, i.e. $0.03\,\mu_{\rm bl}$, consistent with h163's figure, but provably only $\le 0.64\,\mu_{\rm bl}$.
4. **Size of the remaining problem.** 48 on the top third of the band is equivalent to Theorem N: square-root (or any power) cancellation at a single $Y$ in a sum of $\asymp Y^{1/3}$ terms whose phases $2m\sqrt{YN/k}$ are in the random regime of exponential sums (derivative $\gg$ length), weighted by additive characters mod $k$ and summed over $k \le Y^{1/6}$. No method in the exponent-pair, van der Corput, Weyl, large-sieve or lattice-point families applies; the only averaging available is over $Y$, which the single-$Y$ statement forbids. This is the same object as the incoherent residual $Q$ (sections 185, 192) and the Bohr-set sums of section 206, now with its phases and weights explicit.
