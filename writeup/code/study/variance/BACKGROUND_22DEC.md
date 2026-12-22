# The smooth background of the prime covariance kernel: what it is, and what pins it (round 213, 22 Dec 2026)

Registration: [round213.txt](../../../data/study/preregister/round213.txt) (committed before any run). Code: [r213.py](../r213.py) (rules R1–R7, results [r213.json](../../../data/study/r213.json)), independent check [r213_check.py](../r213_check.py) ([r213_check.json](../../../data/study/r213_check.json)), exploratory [r213_halo.py](../r213_halo.py) ([r213_halo.json](../../../data/study/r213_halo.json)).

Status: all registered rules passed (R1–R7); five registration slips, section 8. The open point of [ECHO_SIEVE_22DEC.md](ECHO_SIEVE_22DEC.md) (round 202) is answered as follows. Labels: **proved**, **literature**, **heuristic**, **computed**.

**In short.** The kernel is a sum over the places of $\mathbb Q$: the lines $m = p^a n$ are the finite places, $1/n$ is the pole of $\zeta$, and $1/m - \tfrac{1}{2(m-n)} - \tfrac{1}{2(m+n)} = -n^2/(m(m^2-n^2))$ is one archimedean term. The constants $\gamma$ and $\ln 2\pi$ are not in the kernel at all; they are the two integration constants of $g$, and both are on the sieve side ($1 + \gamma$ from Mertens, $-\ln 2\pi$ from the Montgomery–Soundararajan constant). Pair asymptotics cannot give $1/n$ or $1/m$ (they are the degenerate pairs $k = \infty$ and $k = 0$, with singular series $1$). What pins them: $1/n$ by a finite variance; the rest by Chebyshev's identity $\Lambda * 1 = \ln$ in the form of a dilation sum rule, or as the solution of least variance under Bochner positivity. Positivity alone leaves a cone.

## 1. Re-derivation, term by term

Notation of round 202: $E(x) = (\psi(x) - x)/\sqrt x$, $c_y$ the $\ln$-mean of $E(x)E(yx)$, $g(y) = \sqrt y\,c_y = \sum_\rho y^\rho/(\rho(1-\rho))$ (RH, simple zeros), $L(y) = \sum_{n \le y}\Lambda(n)(y/n - 1)$.

For $c > 1$: $\frac{1}{2\pi i}\int_{(c)} \bigl(-\tfrac{\zeta'}{\zeta}(s)\bigr)\frac{y^s}{s(s-1)}\,ds = L(y)$ (residues of $(y/n)^s/(s(s-1))$ at $s = 1$ and $s = 0$). Moving the line to the left (**proved**, the standard explicit-formula argument; it is section 4 of [D_delta_proof.md](D_delta_proof.md), redone here independently):

| singularity | residue | term of $g = L - (\text{residues})$ | in $g''$ | in $K(n,m)$, $m > n$ |
|---|---|---|---|---|
| $s = 1$, pole of $\zeta$ (double pole with the kernel) | $y\ln y - y$ | $-y\ln y + y$ | $-1/y$ | $+1/n$ |
| $s = 1$, constant term $-\gamma$ of $-\zeta'/\zeta$ | $-\gamma y$ | $+\gamma y$ | $0$ | none |
| $s = 0$, value $\zeta'/\zeta(0) = \ln 2\pi$ | $\ln 2\pi$ | $-\ln 2\pi$ | $0$ | none |
| $s = -2j$, trivial zeros | $-y^{-2j}/(2j(2j+1))$ | $+T(y)$ | $\sum_j y^{-2j-2} = \frac{1}{y^2(y^2-1)}$ | $-\sum_{j \ge 1} n^{2j}/m^{2j+1}$ |
| $s = \rho$ | $-y^\rho/(\rho(\rho-1))$ | $g$ itself | | |
| the primes ($L$) | | $L(y)$ | $\sum_k \frac{\Lambda(k)}{k}\delta(y - k)$ | $-\sum_k \Lambda(k)\delta(m - kn)$ |

So $g = L - y\ln y + (1+\gamma)y - \ln 2\pi + T$, and with $K = (1/n)\kappa(m/n)$, $\kappa(r) = -r g''(r)$:

$$K(n,m) = -\sum_{k \ge 2}\Lambda(k)\,\delta(m - kn) + \frac1n - \frac{n^2}{m(m^2 - n^2)}, \qquad -\frac{n^2}{m(m^2-n^2)} = \frac1m - \frac{1}{2(m-n)} - \frac{1}{2(m+n)} .$$

**Identification of the four smooth terms** (**proved**):

1. $1/n$: the pole of $\zeta$. It is the mean of the line term: $-\sum_k\Lambda(k)\delta(m - kn) + 1/n = -\bigl(\Lambda(m/n)\mathbf 1[n \mid m] - 1/n\bigr)$, and $\Lambda(m/n)\mathbf 1[n\mid m]$ has mean $1/n$ in $m$. Column by column: $\sum_{n \mid m,\ n < m}\Lambda(m/n) = \ln m$ exactly (unique factorisation), $\sum_{n < m} 1/n = \ln m + \gamma + O(1/m)$.
2. $1/m$, $-1/(2(m-n))$, $-1/(2(m+n))$: together the trivial zeros, one function $W(r)/n$ with $W(r) = -1/(r(r^2-1)) = -\sum_{j\ge1} r^{-2j-1}$, the archimedean term of Weil's explicit formula for this test function. Its partial fractions have poles at $r = 1$ (twin, residue $-\tfrac12$), $r = -1$ (Goldbach, $-\tfrac12$), $r = 0$ (the term $1/m$, residue $+1$). The residues add to $0$: $W = O(r^{-3})$. The term $1/m$ cancels the far field of the twin and Goldbach terms. No single term of the three has a source of its own.
3. $\gamma$ and $\ln 2\pi$: not in $K$ for $m \ne n$. $A + By$ is killed by $\partial_x\partial_{x'}[x\,g(x'/x)]$. They are the renormalised diagonal: $c_1 = g(1) = 1 - \ln 2 + A + B$.

**Line (A) of the brief: is $1/n + 1/m$ a centring artefact?** No (**proved**). A deterministic mean $\mu(n)$ of $\varepsilon_n$ would add the product $\mu(n)\mu(m)$ to the covariance; $1/n + 1/m$ is not a product. The actual secular part of $\psi(x) - x$ is $-\ln 2\pi - \tfrac12\ln(1 - x^{-2})$, i.e. $\mu(n) = -1/(n(n^2-1))$ and a constant in $\psi$; under the normalisation by $x$ they contribute $O(1/x)$ to the $\ln$-mean and nothing to $K$ (in a finite window: the $(\ln 2\pi)^2/x$ term noted in round 202). In $\mathfrak D$ the constants are one additive constant:

$$\mathfrak D(\delta) = \mathfrak D_0(\delta) + (A - B), \qquad \mathfrak D_0 \text{ free of } A, B$$

(**proved**; **computed** to $10^{-12}$ in the check). Term by term in $\mathfrak D$, each kernel term fixed up to that constant: $1/n \mapsto \frac{2(1+\delta)}{\delta}\ln(1+\delta)$, $1/m \mapsto -\frac2\delta\ln(1+\delta)$, sum $2\ln(1+\delta)$; $B \mapsto -(1+\gamma)$; $A \mapsto -\ln 2\pi$.

## 2. The two constants are both on the sieve side

Let $g = P + A + By$, $P = L - y\ln y + T$, with $A, B$ unknown.

- **$B = 1 + \gamma$ by decay** (**proved**, given a finite $c_1$). Cauchy–Schwarz gives $\lvert g(y)\rvert \le c_1\sqrt y$, and $L(y) = y\ln y - (1+\gamma)y + o(y)$ (Mertens' sum $\sum_{n \le y}\Lambda(n)/n = \ln y - \gamma + o(1)$ and $\psi(y) \sim y$). $g = o(y)$ already suffices. $\gamma$ is the sieve's own constant.
- **$A$ is invisible to decay** (**proved**): $A/\sqrt y \to 0$. The constant $-\ln 2\pi$ is not fixed by the boundedness of $c_y$, and $c_y$ does not tend to $0$: it is almost periodic with $\limsup = c_1$.
- **$B - A = 1 + \gamma + \ln 2\pi$ is the Montgomery–Soundararajan constant** (**proved** as an equivalence). From $T(1+d) = 1 - \ln 2 + d(\tfrac12 - \tfrac12\ln 2) + \tfrac d2\ln d + o(d)$:
$$g(1+d) = (1 - \ln 2 + A + B) + \tfrac d2\ln d + d\,(B - \tfrac12 - \tfrac12\ln 2) + o(d),$$
and $\delta\,\mathfrak D(\delta) = (2+\delta)g(1) - 2g(1+\delta)$ gives $\mathfrak D(\delta) = g(1) + \ln(1/\delta) - 2B + 1 + \ln 2 + o(1)$, i.e. $\mathfrak D(\delta) - \ln(1/\delta) \to 2 + A - B$. The sieve law (twin Hardy–Littlewood, **literature**: Montgomery–Soundararajan 2004) says the limit is $1 - \gamma - \ln 2\pi$. The matching of the regime $H \le x^{1-\epsilon}$ with $H = \delta x$, $\delta \to 0$, is **heuristic** on the sieve side and **proved** on the zero side (fact 2050).

So the candidate statement of the brief is corrected in two places. The corners plus $-1/y$ and decay give $B$ only; $A = -\ln 2\pi$ comes from the sieve's own second-order constant, where it enters as $\zeta'(0)/\zeta(0)$ in the Dirichlet series of the singular series (fact 2068: $-\tfrac12\ln 2\pi\lambda$). Neither constant needs the zeros. **Corollary** (**proved** given the shape $P$): $c_1 = 1 - \ln 2 + 2B - (1 + \gamma + \ln 2\pi) = 2 + \gamma - \ln 4\pi$: the total variance $\sum_\rho\lvert\rho\rvert^{-2}$ is Mertens' constant plus the Montgomery–Soundararajan constant.

What the sieve lacks is therefore not a constant but a function: the terms $-1/y - 1/y^2$ of $g''$ ($1/n + 1/m$ of $K$).

## 3. Line (B): pair asymptotics cannot give $1/n$ or $1/m$

**Scope of the Hardy–Littlewood main term** (**proved**, as a statement about the main term). For the forms $(n, kn + j)$ the main term is $\mathfrak S_k(j)$: a function of $k$ and $j = m - kn$ only. After averaging over a window in $j$ it leaves, by the Dirichlet series of round 202: a point mass $-\Lambda(k)$ at $j = 0$ for $k \ge 2$ and nothing else (density $O(J^{-3/2+\epsilon})$ at $\lvert j\rvert \sim J$), and the density $-1/(2\lvert j\rvert)$ for $k = \pm1$ (Montgomery–Soundararajan and its Goldbach analogue). Every term the pair field can produce is a function of one $m - kn$. $1/n$ and $1/m$ are functions of $n$ alone and of $m$ alone: they belong to the degenerate pairs $k = \infty$ and $k = 0$ (one form constant), whose singular series is $1$. At fixed $j$ and $n \to \infty$ the smooth part of $K(n, kn+j)$ is $\frac1n\bigl(1 - \frac{1}{k(k^2-1)}\bigr)$: a correction of relative size $1/n$, i.e. $\bigl(1 - \frac{1}{k(k^2-1)}\bigr)\ln x$ in $\sum_{n \le x}$, far below any remainder of a pair asymptotic. The same holds for the twin term away from $r = 1$ and for the whole Goldbach term on $r > 1$: Hardy–Littlewood fixes the singularity at $r = 1$ (residue $-\tfrac12$ and the constant of section 2), not the function. Two slicings of the same pairs ($k = 1$ and $k = 2$) extrapolate to different smooth values between the lines; neither is in its range.

**The finite sieve** (sift by $p \le z$, weights of mean 1, $n$ uniform mod $P(z)$). The covariance on $m = kn + j$ is exactly $\mathfrak S_k^{(z)}(j) - 1$, and

$$\sum_{j \bmod P(z)}\bigl(\mathfrak S_k^{(z)}(j) - 1\bigr) = 0 \quad\text{for every } k \ge 1$$

(**proved**: each local mean over $j \bmod p$ is $1$; **computed**, R7: $\le 2\cdot10^{-11}$ for $z \le 13$, 8 values of $k$; by counting coprime pairs in the check). So the sieve does have neutrality, line by line. But the neutralising charge is the line's own halo, not a background (**computed**, exploratory; one-sided Cesàro sums $B_k^z(J)$, [r213_halo.py](../r213_halo.py)):

| $k = 3$, $-\Lambda/2 = -0.5493$ | $J = 10^2$ | $10^3$ | $10^4$ | $10^5$ | $10^6$ |
|---|---|---|---|---|---|
| $z = 13$ | -0.2109 | -0.0254 | -0.0049 | -0.0004 | -0.0000 |
| $z = 101$ | -0.5021 | -0.2410 | -0.1081 | -0.0381 | -0.0121 |
| $z = 1009$ | -0.5819 | -0.4845 | -0.3238 | -0.2062 | -0.1189 |
| $z = 10^4$ | -0.5877 | -0.5426 | -0.5031 | -0.3686 | -0.2727 |
| $z = 10^6$ | -0.5881 | -0.5475 | -0.5519 | -0.5459 | -0.5155 |

The plateau $-\Lambda(k)/2$ holds for $k \ll J \ll z$; for $J \gg z$ the sum returns to $0$. The fraction left is roughly a function of $u = \ln J/\ln z$: about $0.93$ at $u = 1$, $0.5$ at $u = 1.5$, $0.2$ at $u = 2$, $0.02$ at $u = 3$ (same for $k = 5, 7$; a Dickman–Buchstab-type function, not derived). Consequences:

- For $z$ fixed, or $z = n^{1/u}$ with $u > 3$, line and halo both fit inside one cell of width $n$: the macroscopic kernel of the sifted set is zero, no lines and no background (**heuristic**, from the computed scaling; it is the fundamental lemma: $z$-rough numbers in long intervals have almost no variance). No choice of running $z = n^{1/u}$ produces $1/n$ from the product measure.
- The primes neutralise the lines collectively and uniformly ($+1/n$ per unit of $m$ against $-\Lambda(k)$ per cell of width $n$, mean $-1$); the product sieve neutralises each line by itself, at $\ln j/\ln z \in (1, 3)$. The total is the same, the shape is not. The uniform shape is the merged halo of all lines ($\overline{\Lambda} = 1$ per cell), which is the picture of round 202, section 3; the product measure does not give it because it is not valid at $u \le 2$.

**Verdict (B).** The exact statement: the product sieve gives the line masses and their neutrality, and no smooth term of degree $-1$ in $(n, m)$; the background is outside the main term of every pair of linear forms.

## 4. Line (C): what positivity does and does not pin

$c(v) = g(e^{\lvert v\rvert})e^{-\lvert v\rvert/2}$ is of positive type (its spectral measure is $\sum_\rho\lvert\rho\rvert^{-2}\delta_\gamma$).

**Theorem (least variance; proved).** Let $\tilde g = g + q$ and $h(v) = q(e^{\lvert v\rvert})e^{-\lvert v\rvert/2}$ continuous and integrable with integrable transform $\hat h$. Then $\tilde c = c + h$ is of positive type iff $\hat h \ge 0$ everywhere, and then $\tilde c_1 \ge c_1$ with equality only for $q = 0$.
Proof: the spectral measure of $\tilde c$ is $\mu + \hat h\,dt/2\pi$; $\mu$ sits on a countable set and $\hat h$ is continuous, so $\hat h \ge 0$; $h(0) = \frac{1}{2\pi}\int\hat h$.

So positivity does not determine the smooth part: every positive-type $h$ may be added (for example $q = a\sqrt y\,e^{-\ln^2 y}$, which also keeps every singular part and the constant of section 2). The truth is the extreme point: the unique solution with no continuous spectrum, equivalently the one of least variance $c_1$. One more scalar ($c_1$) pins it.

**The family $1/n \to a/n$, $1/m \to b/m$** (**proved**; transforms checked by quadrature to $6\cdot10^{-12}$). $\tilde g'' = \text{corners} - a/y - b/y^2 + 1/(y^2-1)$, with free constants $\alpha + \beta y$ relative to the truth:

- bounded $\tilde c$ forces $a = 1$ and $\beta = 0$ (this is round 202's Cauchy–Schwarz statement);
- then $h = ((b-1)\lvert v\rvert + \alpha)e^{-\lvert v\rvert/2}$, $\hat h(t) = \dfrac{(b-1)(\tfrac12 - 2t^2) + \alpha(\tfrac14 + t^2)}{(\tfrac14 + t^2)^2}$, positive iff $\alpha \ge 2\lvert b - 1\rvert$: positivity alone allows any $b$ at the price of extra variance $\alpha$;
- with the sieve constant of section 2 ($h$ has no kink at $0$: $\alpha = 2(b-1)$): $\hat h = (b-1)/(\tfrac14+t^2)^2$, positive iff $b \ge 1$.

So: **the coefficient of $1/n$ is forced to be $1$; the coefficient of $1/m$ is forced to be at least $1$, and $1$ is the boundary.** Without the $1/m$ term ($b = 0$) the spectral density is $-1/(\tfrac14 + t^2)^2 = -1/\lvert s(1-s)\rvert^2$ on the critical line: negative at every frequency.

**The dilation sum rule (Chebyshev) pins everything.** $\ln m = \sum_{d \mid m}\Lambda(d)$ summed over $m \le x$ is $\sum_{n \le x}\psi(x/n) = \ln\lfloor x\rfloor!$, so with $R = \psi - \mathrm{id}$: $\sum_{n \le x}R(x/n) = \ln\lfloor x\rfloor! - xH_{\lfloor x\rfloor} = -(1+\gamma)x + O(\ln x)$, an identity with no fluctuation. Its covariance with $R(x')$ gives, for every $y \ge 1$ ($g(u) := u\,g(1/u)$ for $u < 1$),

$$Z(N, y) := \sum_{n \le N}\frac{g(ny)}{n} - \frac{g(Ny)}{2N} - \int_0^{Ny} g(u)\frac{du}{u} \longrightarrow 0 \qquad (N \to \infty).$$

Proof on the zero side (**proved**, RH and simple zeros as for $g$): $\sum_{n \le N}n^{\rho-1} = \zeta(1-\rho) + N^\rho/\rho + \tfrac12N^{\rho-1} + \dots$ and $\zeta(1-\rho) = 0$; $\int_0^1 g\,du/u = \sum_\rho\rho^{-2}(1-\rho)^{-1} = \sum_\rho\rho^{-2} + c_1 = 3 + \gamma + \gamma^2 + 2\gamma_1 - \ln 4\pi - \pi^2/8 = 0.0000371$ (the same value from the Mellin transform of the prime-side formula at $s = 1$). The derivation from Chebyshev's identity directly, without zeros, is **heuristic** here (the terms $n \sim x$ of the sum are matched by $\int_1^\infty R(u)u^{-2}du = -1-\gamma$; not written out as a proof).

For a smooth change $q = \sum_i a_i y^{w_i}$ ($w_i < \tfrac12$ real) the rule changes by $\sum_i a_i\bigl[y^{w_i}\zeta(1 - w_i) + 1/w_i - 1/(1 - w_i)\bigr]$, which vanishes for all $y$ only if every $a_i = 0$ ($\zeta(1-w) \ne 0$ for $w < \tfrac12$ real, $w \neq$ pole) (**proved**). In Mellin terms: $\int_1^\infty L(y)y^{-s-1}dy = -\frac{\zeta'}{\zeta}(s)\frac{1}{s(s-1)}$, and the smooth part of $g$ is the unique function whose transform removes its poles at $s = 1, 0, -2, -4, \dots$: **the background is minus the non-oscillating asymptotic expansion of the line term, to all orders** ($y\ln y$, $y$, $1$, $y^{-2j}$). The orders above $\sqrt y$ are seen by decay; the orders below are seen by the sum rule or by the absence of continuous spectrum, not by decay.

**Verdict (C).** Sieve singular parts + decay give $a = 1$ and $B$; + the sieve constant give $A - B$ and $b \ge 1$; positivity leaves a cone with the truth at its tip; the elementary identity $\Lambda * 1 = \ln$ (not a pair asymptotic) closes it.

## 5. Registered tests (all passed)

Primes to $10^8$ (own segmented sieve, $\pi(10^8) = 5{,}761{,}455$). Code checks first: $g(1) = 0.0461914$, $\mathfrak D(1) = 0.1875970$, $\mathfrak D(10^{-6}) - \ln 10^6 = -1.415080$ against $1 - \gamma - \ln 2\pi = -1.415093$.

| rule | statistic | result | bound | |
|---|---|---|---|---|
| R1 | $\hat B = -\langle P(y)/y\rangle$, 2001 points in $[10^6, 10^7]$ | $1.5772151$, off by $-6.0\cdot10^{-7}$ | $5\cdot10^{-5}$ | pass |
| R2 | Cauchy–Schwarz interval for $B$, 20001 points in $[10, 10^7]$ | $[B_0 - 1.09\cdot10^{-5},\ B_0 + 1.12\cdot10^{-5}]$, width $2.22\cdot10^{-5}$ | contains $B_0$, width $\le 3\cdot10^{-5}$ | pass |
| | $\max\lvert g\rvert/\sqrt y$ on that grid | $0.02267$ | $\le c_1 = 0.04619$ | |
| R3 | $\hat c_1$ on $[10^4, 10^8]$, 92,109 points; $\hat A = \hat c_1 - (1 - \ln 2) - B_0$ | $\hat c_1 = 0.046306$, $\hat A = -1.837763$, off by $+1.1\cdot10^{-4}$ | $2\cdot10^{-3}$ | pass |
| R4a | $S(t)$, $t = 0..10$ (spectral density below the first zero) | $\lvert S\rvert \le 8.2\cdot10^{-7}$ | $10^{-4}$ | pass |
| R4b | $S_{\text{no }1/m}(t)$ | $-10.26, -1.31, -0.073, \dots, -1.0\cdot10^{-4}$ (all negative) | $\le -5\cdot10^{-5}$ | pass |
| R5 (0) | truth, best $(A, B)$: $M = \max\lvert\text{resid}\rvert/\sqrt y$ | $0.0188$ | $\le 0.1$ | pass |
| R5 (i) | $\Lambda(k) \to \ln k$ | $M = 12{,}397$ | $\ge 100$ | pass |
| R5 (ii) | no $1/n$ | $M = 867$ | $\ge 100$ | pass |
| R5 (iii) | one extra corner at $6$ | $M = 0.0188$; $\hat B = 1.2785892$ (predicted $1.2785891$) | decay holds, R1 off by $0.2986$ | pass |
| R6a | $Z(10^5, y)$, $y = 1, 1.5, 2, 3.7$ | $8.3\cdot10^{-7}, -4.2\cdot10^{-7}, -8.3\cdot10^{-7}, -8.3\cdot10^{-8}$ | $0.02\sqrt y$ | pass |
| R6b | controls: $A + 0.1$; no $1/m$ | shifts $-0.0423$ and $1.9184$ at $y = 1$, equal to the derived values to $10^{-10}$ | $10^{-3}$ | pass |
| R7 | period sums of $\mathfrak S_k^{(z)} - 1$ | $\le 2.0\cdot10^{-11}$ | $10^{-9}$ | pass |

Remarks. R3 is a re-measurement of round 202's $c_1$ on another grid ($\hat A$ with $\hat B$ of R1 in place of $B_0$: $-1.837762$). R4a: the offset $+6\cdot10^{-7}$ at every $t$ is the kink error of the trapezoid rule (bounded by $2\cdot10^{-6}$ in the registration); Simpson's rule in the check gives $3.5\cdot10^{-7}$. R5 (iii): decay cannot see a single wrong corner (it is linear beyond the corner); the value of $B$ does, and so does the Hardy–Littlewood sum rule ($\mathfrak S_6$ sums to $0$). R6a: $Z \approx c(y)/N$ with $N Z = 0.0833, -0.0416, -0.0833, -0.0083$ at $N = 10^5$ (the first three the same at $N = 10^3$ and $10^4$ to 3 %; at $y = 3.7$: $-0.0047, -0.0078$); at $y = 1$ this is $\frac{1}{12}\sum_{k > N}\Lambda(k)/k^2 \approx 1/(12N)$, the Euler–Maclaurin term of the corners beyond $N$ (**heuristic** for the other $y$). Since $Z \to 0$ to $10^{-7}$, the value $I_0 = 3.71\cdot10^{-5}$ is confirmed to three digits.

## 6. Verdict on the open point

1. *Exactly what the background is.* $1/n$: the pole of $\zeta$, equal to the mean of the line term (Chebyshev: every column of the line term sums to $\ln m$). $1/m$: the residue at $r = 0$ of the archimedean term $-1/(r(r^2-1))$, whose other two residues are the twin and Goldbach terms; it cancels their far field. $\gamma$, $\ln 2\pi$: not in the kernel.
2. *Can pair asymptotics give it?* No (section 3): it is of relative size $1/n$ at fixed $j$, and it belongs to the degenerate pairs $k = 0, \infty$.
3. *What does give it without zeros?* $1/n$: lines + finite variance (round 202, confirmed: R5 ii). The rest: lines + the dilation sum rule from $\Lambda * 1 = \ln$ (R6), which is an exact identity of the integers and not a statistical statement about pairs. Positivity + the sieve constants gives only $b \ge 1$ (R4b); the truth is the least-variance solution.
4. *The candidate "sieve singular parts + decay = full law".* False as stated: decay fixes $a = 1$ and $B$; it fixes neither $A$ (R2) nor the $1/m$ term (a term $-\ln y$ in $g$ is $o(\sqrt y)$) nor a single wrong corner (R5 iii). True in the corrected form: singular parts + decay + the Montgomery–Soundararajan constant + least variance (or the sum rule).

In the language of places: Hardy–Littlewood is the product over the finite places; it yields each line and, through $\prod_p = \zeta$ near $s = 0$, the shadow of the infinite place at $r = 1$ ($-\tfrac12\ln$, $\gamma$, $\ln 2\pi$). The archimedean function away from $r = 1$ and the pole are global.

## 7. Lesson

- Before asking where a term comes from, differentiate: two constants that looked like the heart of the matter ($\gamma$, $\ln 2\pi$) are not in the kernel.
- "Positive type" constrains from one side only. A bootstrap by positivity gives an extremal characterisation (least variance), not uniqueness, unless one scalar is supplied.
- Decay sees only what grows faster than the noise ($\sqrt y$). Everything below needs an exact identity.
- A control that looks obviously detectable (a corner at 6) was invisible to the registered statistic; deriving that before the run turned a would-be failure into a registered prediction.

## 8. Registration slips

1. D2 of the registration contains a garbled fragment (`"c(v) + (|v|/2) ln|v| e^(...)"`); the formula after "precisely" is the registered statement.
2. R3: the grid has 92,109 points, the registration says 92,108.
3. R7, exploratory part: the registration expects the plateau $-\Lambda_z(k)/2$ "for $z \ll J \ll P$"; the plateau is at $k \ll J \ll z$ and the sum returns to $0$ for $J \gg z$ (section 3, found after the run; [r213_halo.py](../r213_halo.py) is not registered).
4. Validation: the R6 integrals in the check use Gauss–Legendre between consecutive integers (scipy.quad only on $[1, 2]$), not scipy.quad on the smooth parts; R2 is checked on every 10th grid point; R6 at $N = 10^4$, $y = 1$ and $3.7$.
5. R6a: the registered bound $0.02\sqrt y$ and "expected size $10^{-4}$" were both loose; the observed size is $\lvert Z\rvert \le 1/(12N)$.

## 9. Prior art (two web searches on 22 Dec 2026, result pages only, no paper read)

- **Literature:** Weil's explicit formula (the decomposition into primes, pole and archimedean term is its content); Mertens; Chebyshev's identity $\sum_n\psi(x/n) = \ln\lfloor x\rfloor!$; $\sum_\rho\rho^{-2} = 1 + \gamma^2 + 2\gamma_1 - \pi^2/8$; the variance constant $1 - \gamma - \ln 2\pi$ (Montgomery–Soundararajan 2004; Chan, arXiv math/0206292; Bui–Keating–Smith, arXiv 1506.03741, for the Selberg class).
- **Not found** (the searches returned nothing on them; given how short they are, prior art is not excluded): the relation $B - A = 1 + \gamma + \ln 2\pi$ read as "the sieve constant is the difference of the two integration constants"; the dilation sum rule $Z(N, y) \to 0$ for the correlation $g$; the least-variance characterisation and the bound $b \ge 1$; the halo scaling in $\ln J/\ln z$.

## 10. Open

1. A proof of the dilation sum rule from Chebyshev's identity without zeros (uniformity in the terms $n \sim x$).
2. The halo function of $u = \ln J/\ln z$ in closed form (Dickman–Buchstab type), and whether at $u = 2$ it explains anything about the primes.
3. Characters: the same table with $L(s, \chi)$ has no pole; the background $1/n$ should be absent and the archimedean term depend on parity (fact 2050, $\Omega_a$).
