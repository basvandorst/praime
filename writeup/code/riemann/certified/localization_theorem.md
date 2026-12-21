# The localization law as a theorem (21 December 2026)

Scope: RIEMANN.md sections 19–21. Constants from [`localization_consts.py`](localization_consts.py) (table below); kernel `kbm.py` (order $m = 4$, Kaiser–Bessel), decision rule of section 15. Labels: **proved**, **computed**, **heuristic**.

## 1. Setting

$q$ prime, $n < N$ coprime to $q$, $c = c_n \le \ln(1 + q/n)$ with $n e^{-c} > \max(n - q, 1)$ (the support $n e^{-c} < m < n e^{c}$ holds no other $m \equiv n \pmod q$). Kernel $f(v) = (1 - v^2)^{m/2} I_m(\beta\sqrt{1 - v^2})$ on $|v| < 1$, $f(0) = K_0 = I_m(\beta)$, transform $\hat f(\sigma) = C_0 Z(\sigma)$ with $C_0 = \sqrt{2\pi}\,\beta^m$ and $Z$ as in `kbm.py` ($Z$ decays like $\sigma^{-m-1}$ beyond $\beta$). Test function $\varphi_n(m) = \sqrt{n/m}\, f(\ln(m/n)/c)$. Orthogonality over the characters mod $q$ and the explicit formula of every $L(s,\chi)$ give the exact identity (section 15)

$$(q-1)\,\Lambda(n) K_0 = P(n) - \sum_\chi \bar\chi(n) \sum_{\rho_\chi} \tilde\varphi_n(\rho_\chi) - E_{\mathrm{triv}}(n) - \mathrm{corr}_q(n), \qquad \tilde\varphi_n(\tfrac12 + i\gamma) = c\sqrt n\, C_0\, Z(c\gamma)\, n^{i\gamma}.$$

$\hat\Lambda_T(n)$ is the same expression with the zero sums cut at $|\gamma_\chi| \le T$. Write $s = cT$.

## 2. Two exact decompositions (proved)

**Zero view.** $\hat\Lambda_T(n) - \Lambda(n) = -\dfrac{1}{(q-1)K_0}\sum_\chi \bar\chi(n)\sum_{|\gamma_\chi| > T}\tilde\varphi_n(\rho_\chi) =: \mathrm{tail}_T(n)$.

**Prime view.** Let $f_s$ be the band-limited part of $f$ (frequencies $|\sigma| \le s$), so $f_s(0) = S(s) K_0$ with $S(s) = \int f(v)\,\frac{\sin sv}{\pi v}\,dv / f(0)$. Cutting the zero sums at $T$ is, by the explicit formula applied to $\varphi_{n,T}(m) = \sqrt{n/m}\, f_s(\ln(m/n)/c)$, the same as replacing $f$ by $f_s$ (proved for a smooth cutoff in $\gamma$, where $f_s$ decays fast; the sharp cutoff adds a Gibbs term that the runs absorb in $\delta$). Hence

$$\hat\Lambda_T(n) = S(s)\,\Lambda(n) + \mathrm{leak}_T(n) + \text{(pole and trivial corrections of } \varphi_{n,T}),\qquad \mathrm{leak}_T(n) = \frac{1}{K_0}\sum_{m \equiv n,\ m \ne n}\Lambda(m)\sqrt{\tfrac nm}\, f_s\!\left(\tfrac{\ln(m/n)}{c}\right).$$

The neighbours sit at $|v| \ge 1$, where $f_s$ is the ringing of the band limit. Equating the two views: $\mathrm{tail}_T(n) = -(1 - S(s))\Lambda(n) + \mathrm{leak}_T(n)$. **So the zeros above $T$ carry a deterministic part $-(1-S)\Lambda(n)$ and a prime-dependent part.** This is the "failed prediction" of section 19 as an identity: a random-phase model of the tail has mean zero and cannot see the first term.

## 3. Theorem (proved under GRH for the characters mod $q$)

$$|\hat\Lambda_T(n) - \Lambda(n)| \le B(n, s) := \frac{c\sqrt n\, C_0}{(q-1)K_0}\sum_\chi \sum_{|\gamma_\chi| > T} |Z(c\gamma_\chi)|.$$

With the zero-counting bound of Bennett–Martin–O'Bryant–Rechnitzer, $dN_\chi/dt \le \frac1\pi \ln\frac{qt}{2\pi} + O(\ln(qt)/t)$, summed over the $q - 1$ characters and written in $\sigma = ct$:

$$B(n,s) \le \frac{\sqrt n}{\pi}\,\frac{C_0}{K_0}\int_s^\infty \ln\!\frac{q\sigma}{2\pi c}\;2|Z(\sigma)|\,d\sigma + R,$$

where $R$ collects the lower-order terms of the counting formula (relative size $O(1/\ln(qT))$). For $q \ll n$, $c = \ln(1 + q/n) = (q/n)(1 + O(q/n))$, so $q$ and $c$ cancel: the main term depends on $n$ and $s$ only. **Corollary.** The decision "prime iff $\hat\Lambda_T(n) > \frac34 \ln n$" is correct for every $n < N$ as soon as $B(n, s) < \frac14 \ln n$ for all $n < N$. Since $B$ is increasing in $n$ (through $\sqrt n$ and the logarithm), this is one inequality at $n = N$: $s \ge s^{\ast}(N)$. This is Law 1 of section 19 in its proved form: at fixed $N$ the threshold is a function of $cT$ alone, for every $q$ and $T$.

**The constant (computed; $m = 4$, $\beta = s/1.2$ as in the runs, main term only, $n = 9999$).**

| $s = cT$ | $S(s)$ | $B / (\tfrac14 \ln n)$ | random-phase worst of $N$ / $(\tfrac14\ln n)$ |
|---|---|---|---|
| 2.4 | 0.562 | 341 | 3.21 |
| 3.6 | 0.753 | 199 | 2.03 |
| 4.8 | 0.875 | 104 | 1.15 |
| 7.2 | 0.977 | 20.8 | 0.264 |
| 9.6 | 0.998 | 2.74 | 0.0385 |
| 10.8 | 0.999 | 0.857 | 0.012 |
| 12.0 | 1.000 | 0.251 | 0.00073 |

$S(s)$ reproduces the 0.56, 0.75, 0.87 of section 19. The proved threshold is $s^{\ast}(10^4) = 10.65$, inside the measured window "proofs take over between 9.6 and 12" for all four families. The random-phase threshold (heuristic: tail terms with independent phases, worst of $N$ numbers) is $5.06$, independent of $n$, against the measured "fail at 3.6, all correct at 4.8".

**The constant is not universal in $N$.** $s^{\ast}(N) = 9.46,\ 10.65,\ 11.76,\ 12.89,\ 15.88$ for $N = 10^3, 10^4, 10^5, 10^6, 10^8$, that is

$$s^{\ast}(N) = 0.6\ln N + 4.6\text{–}5.3 \quad\Longleftrightarrow\quad \beta^{\ast}(N) = \tfrac12 \ln N + 3.8\text{–}4.4 .$$

Reason: $C_0/K_0 \sim e^{-\beta}\,\mathrm{poly}(\beta)$ against the $\sqrt n$ of one zero term, so the kernel must suppress the out-of-band energy by $\sqrt N$. Section 19 saw one constant because all four families were run at $N = 10^4$.

## 4. Where the random-phase law fails, and why (computed)

At $s = 2.4$ and a prime $n \approx 10^4$: the deterministic part $(1 - S)\Lambda(n) = 4.0$, but the random-phase rms of the whole tail is $0.75 \cdot \frac14\ln n = 1.7$. The model's total is smaller than one of its own parts: the phases of the zeros above $T$ are not random with respect to $\ln n$; their alignment *is* the explicit formula. After division by $S$, the measured rms of the real error (0.29–0.35 at $s = 1.6$–2.4, section 19) is the leak alone, below the model's 0.75. So: proved bound for $s \ge s^{\ast}(N)$; heuristic random-phase law for $s \gtrsim 4$ (where $1 - S < 0.13$); below that only the identity of section 2 and the measurements.

## 5. The information law as a count

Setting of section 20: window with $U$ unknowns $b_u \in \{0,1\}$ (odd numbers), samples $y_j = \sum_u b_u A_{ju} \pm \delta$, $b = \log_2(\ln x/(\delta/K_0))$ bits per sample, height $h\pi x$, kernel band $\beta/a = h\pi/1.2$.

**Proved (Landau 1967).** Functions band-limited to height $T = h\pi x$ in $\ln m$ have at most $T/(\pi x) = h$ independent values per unit length, so at most $2hU$ independent samples on the window; with the kernel band $\beta/a$ the count is $2hU/1.2$. **Pigeonhole (proved).** If $M'$ independent coordinates are each quantised to $2^{b'}$ cells and $M' b' < U$, two of the $2^U$ patterns share a cell, and neither can be certified. Hence a method that certifies every pattern needs $M' b' \ge U$, with $b' = \log_2(\mathrm{range}/\delta) = b + \log_2 R$, $R \ge 1$ the dynamic range of a coordinate in units of $K_0 \ln x$:

$$h\,(b + \log_2 R) \ge 0.6 \ \ (\text{kernel band}),\qquad h\,(b + \log_2 R) \ge 0.5\ \ (\text{band } T).$$

**Measured** $h b = 0.595$–$0.669$. With $R = 1$ (each independent sample pins one unknown to $\delta$) the kernel-band count gives exactly $hb \ge 0.6$, and the data sit 0–11 % above it. The entropy count $0.6H$ of section 20 ($H = 0.76$–$0.81$) was 20 % too low because a certificate must refute *every* pattern, not only the typical ones. **Status:** the hyperbola $hb = \mathrm{const}$ is proved as a necessary form; the value $0.6$ is explained only with $R = 1$, which is a model (heuristic): rigorously $R$ can be as large as the number of unknowns in a kernel support, and then the bound is far from tight.

## 6. What remains

1. A proof of the sharp-cutoff version of the prime view (section 2) with an explicit Gibbs term.
2. A lower bound: no test linear in the zeros below $T$ decides every $n < N$ when $cT < s_0$ for a fixed $s_0$ (Slepian–Pollak concentration gives the shape; the constant is open).
3. The leak at low $s$: why $\sum_{k \ne 0}\Lambda(n + kq)\sqrt{n/(n+kq)}\,f_s(k\,q/(nc))$ is 2–3 times smaller than its random size for $s \le 3$ (a statement about the primes in one class at spacing $q$).
4. The information count with $R$ computed from the actual PSWF coordinates of the window, to turn $0.6$ from a model into a bound.
