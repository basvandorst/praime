# h207 — Idea 4: Vinogradov mean value and BDG decoupling for the Farey phase system

Registered 13:47:05 UTC, 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`); runs 13:48–14:02 UTC.
Scripts: `focus.py` (labels + focusing moments), `energy_eps.py` (near-energy at the window resolution),
`midpoint.py` (the weight-phase mechanism). Data: `g5000.json`, `g3600.json`, `t1e10.json`, `t1e11.json`,
`e5000.json`, `e3600.json`, `mid5000.json`, `mid3600.json`.

Inputs taken as given: Theorem N and Proposition 4.2 of `../../notes/THEOREM_N_26DEC.md`; sections 247
(Lemma 3, the admissible window $H_\delta = 0.346\,\delta Y^{1/3}$, the moment ladder), 248 (the counting
threshold $s \le 3/2$, the $Y^{1/2}$ sixth-moment deficit, $E_2(0) = 0.998\cdot 2N^2$, $E_3(0) = 0.994\cdot 6N^3$,
Gaussian moments of $S$) and 249 of `../../notes/GAP_25DEC.md`.

## 1. (a) What the frequency set is (derived)

Write $u = \sqrt Y$. The Theorem N phase is **exactly linear in $u$**:

$$2m\sqrt{Y(nk+j)/k} \;=\; m\,\nu\,u, \qquad \nu = \nu(n,j,k) = 2\sqrt{n + j/k} = 2\sqrt L .$$

So the narrow sum, as a function of the only observation variable the problem has, is

$$S(u) \;=\; \sum_{\theta} w_\theta\, e(\nu_\theta u), \qquad \theta = (k,n,j),\ k_1 < k \le K_0,\ (j,k)=1,$$

a one-dimensional exponential sum with $N$ real frequencies in a bounded range, the $m$-harmonics being
the dilates $m\nu$. Measured (`focus.py`, $\eta = 0.129$ throughout except where stated):

| $Y$ | $X$ | $N$ | $N/Y^{1/3}$ | $\Lambda$ | $\lvert W\rvert = (\sqrt2-1)\sqrt Y$ | $p^{\ast}$ |
|---|---|---|---|---|---|---|
| $10^8$ | $5000$ | $174$ | $0.3749$ | $1.8841$ | $4142.14$ | $3.474$ |
| $10^8$ | $3600$ ($\eta = 1/9$) | $172$ | $0.3706$ | $2.6629$ | $4142.14$ | $3.617$ |
| $10^{10}$ | $41\,975$ | $736$ | $0.3416$ | $2.3805$ | $41\,421.36$ | $3.484$ |
| $10^{11}$ | $121\,900$ | $1555$ | $0.3350$ | $2.5937$ | $130\,985.83$ | $3.466$ |

$N \asymp 0.34\,Y^{1/3}$ and $\Lambda \asymp 2$: the frequencies are $Y^{1/3}$ points in a range $O(1)$,
observed over a window of length $\asymp\sqrt Y$, i.e. the resolution $1/|W| = Y^{-1/2}$ is finer than the
mean gap $\Lambda/N \asymp Y^{-1/3}$ by the factor $N$ — the whole of section 248 in one line.

**Dimension one, no curvature.** Decoupling theorems bound $\|\sum_\theta f_\theta\|_{L^p}$ for $f_\theta$ with
Fourier support in the caps of a $\delta$-neighbourhood of a *curved* submanifold of $\mathbb R^d$, $d \ge 2$
(BDG, *Annals* 184 (2016), Thm 1.1: the moment curve $\{(t,\dots,t^d)\}$, non-vanishing torsion, ball of
radius $\delta^{-d}$, range $2 \le p \le d(d+1)$). Here $d = 1$: the frequency support is $N$ points on a line,
whose "manifold" has no curvature and no torsion, and the $m$-variable dilates rather than lifts. There is no
second observation variable to lift into: $m, k, j, n$ are summation indices, and the only two-dimensional
frame the project has (the Fourier box $(h, R)$ dual to $(\{Y/x\}, \{Y/x^2\})$, sections 209–213 and 234) has
its box variables as summation indices as well, where the mean-value route lost $10^5$–$10^7$ (h176).
Wooley's efficient congruencing needs translation–dilation invariance of the underlying system; section 248
measured $E_2(0) = 0.998\cdot2N^2$ and $E_3(0) = 0.994\cdot6N^3$, i.e. **no exact solutions beyond the
diagonal**, so there is no system to iterate. *Conclusion: the machinery does not apply by hypothesis.*

## 2. (b) The focusing theorem: what a coefficient-blind mean value could possibly give (proved)

Decoupling's one genuine advantage over the counting route of 248 is that it holds for *arbitrary* cap
coefficients, so it tolerates $Y$-dependent weights. For a one-dimensional frequency set that advantage is
self-defeating.

**Proposition 1 (focusing; proved).** Let $\nu_1,\dots,\nu_N$ be real, $\Lambda = \max\nu - \min\nu$, and let
$W$ be an interval of length $|W| \ge 1/\Lambda$. Choose $a_\theta = e(-\nu_\theta u_0)$, $u_0$ the centre of
$W$, so $|a_\theta| = 1$. Then $|S(u_0)| = N$, and for $|u - u_0| \le 1/(6\Lambda)$ every term has phase within
$1/6$ of the others, so $\mathrm{Re}\,S \ge N\cos(\pi/3) = N/2$. Hence

$$\frac1{|W|}\int_W |S|^p\,du \;\ge\; \frac{N^p}{2^p}\cdot\frac{1}{3\Lambda|W|}.$$

*Proof:* the displayed two lines. $\square$

The $\ell^2$-decoupled bound for $N$ caps with $|a_\theta| \le 1$ is $Y^{\varepsilon}\bigl(\sum|a_\theta|^2\bigr)^{p/2} = Y^{\varepsilon}N^{p/2}$
in the same normalisation (square-root cancellation on average). Comparing,

$$\boxed{\ \text{a coefficient-blind } L^p \text{ mean value can hold only for } \ p \;\le\; p^{\ast} \;=\; \frac{2\ln(\Lambda|W|)}{\ln N} \;\xrightarrow[\ N = cY^{1/3},\ \Lambda \asymp 1,\ |W| \asymp \sqrt Y\ ]{}\; 3 . }$$

At $p = 6$, the order that section 247's ladder needs, it fails by the factor
$N^3/(\Lambda|W|) = Y^{1/2}/\Lambda$ — **exactly the $Y^{1/2}$ sixth-moment deficit of section 248.** The
threshold $s \le 3/2$ of 248 is therefore not an artefact of the triangle inequality inside the counting
route: it is sharp for *every* method that bounds $S$ using only $|w_\theta|$.

**Measured** (`focus.py`, focusing coefficients on the realised frequency set, grid step $0.05$ in $u$,
$82\,843$ samples over $W = [\sqrt Y, \sqrt{2Y}]$), $\mathrm{ratio}_p = \bigl[\frac1{|W|}\int_W|S|^p\bigr]/N^{p/2}$:

| $p$ | 2 | 2.5 | 3 | 3.5 | 4 | 5 | 6 | 8 |
|---|---|---|---|---|---|---|---|---|
| $X = 5000$ | $0.999$ | $1.176$ | $1.526$ | $2.333$ | $4.539$ | $33.80$ | $375.1$ | $5.60\cdot10^4$ |
| $X = 3600$ | $1.002$ | $1.171$ | $1.484$ | $2.152$ | $3.848$ | $24.82$ | $262.7$ | $3.84\cdot10^4$ |
| floor $N^{p/2}/(\Lambda\lvert W\rvert)$, $X=5000$ | $0.022$ | $0.081$ | $0.294$ | $1.068$ | $3.880$ | $51.17$ | $675.0$ | $1.17\cdot10^5$ |

Peak $\max|S|/N = 0.9981$ and $1.0000$ (the grid hits $u_0$); crossover $\mathrm{ratio}_p = 2$ at
$p = 3.318$ and $3.402$, against $p^{\ast} = 3.474$ and $3.617$. The measured moments sit at $0.5$–$1.2$
times the proved floor from $p = 3.5$ up: Proposition 1 is the whole story, there is no further mechanism.

**P1 holds in every clause** (peak $\ge 0.9N$; $\mathrm{ratio}_2 \in [0.85,1.4]$; $\mathrm{ratio}_3 \in [1,2.5]$;
$\mathrm{ratio}_4 \in [1.5,8]$; $\mathrm{ratio}_6 \in [60,600]$; $\mathrm{ratio}_8 \ge 2000$; crossover in $[3.0,4.5]$).
One registered parenthesis was wrong: the text guessed $p^{\ast} = 3.82$ from $U = \sqrt Y$, whereas the
registered *formula* $2\ln(\Lambda|W|)/\ln N$ with the window length $|W| = (\sqrt2-1)\sqrt Y$ gives $3.474$;
the registered intervals were set from the formula and hold.

**P4 (trend), one clause fails.** $N/Y^{1/3} \in [0.25,0.55]$ and $\Lambda \in [1.2,4]$ at all three sizes, and
$p^{\ast}$ lies inside every registered interval, but $p^{\ast}$ is **not** strictly decreasing: $3.474,\ 3.484,\ 3.466$
at $10^8, 10^{10}, 10^{11}$. The reason is the constants: $p^{\ast} - 3 = \bigl(2\ln\Lambda + 2\ln(\sqrt2-1) + 3\ln(1/c)\bigr)/(\tfrac13\ln Y)$
with $c = N/Y^{1/3} \approx 0.34$, i.e. $\approx 3.4/(0.333\ln Y)$: $0.55$ at $10^8$, $0.45$ at $10^{11}$, $0.04$ at
$10^{100}$. The approach to $3$ is logarithmic, and $\Lambda$ drifting from $1.88$ to $2.59$ hides it at these sizes.

## 3. (P3) The two prices are one number (derived; confirmed to the digit)

For a random set of $N$ points in a range $\Lambda$, the $2s$-fold sums $\sum\pm\nu$ spread over a range
$s\Lambda$ with density $N^{2s}/(s\Lambda)$, so the near-energy excess over the diagonal $s!\,N^s$ is
$2\varepsilon N^{2s}/(s\Lambda)$, i.e. a *relative* excess $\varepsilon N^s/(s\cdot s!\,\Lambda)$; at $s = 3$,
$\varepsilon = 1/|W|$ this is $N^3/(18\Lambda|W|)$, exactly $1/9$ of the focusing floor
$N^3/(\Lambda|W|)$ of Proposition 1 at $p = 6$. Measured (`energy_eps.py`, $\varepsilon = 1/|W| = 2.4142\cdot10^{-4}$):

| | $X = 5000$ | $X = 3600$ |
|---|---|---|
| $E_3(0)/(6N^3)$ | $0.9944$ | $0.9933$ |
| $E_3(1/\lvert W\rvert)/(6N^3)$ | $124.05$ | $86.46$ |
| excess, measured | $123.06$ | $85.47$ |
| excess, random model | $75.00$ | $51.26$ |
| focusing floor at $p=6$, $N^3/(\Lambda\lvert W\rvert)$ | $675.03$ | $461.32$ |
| $9\times$ random excess | $675.03$ | $461.32$ |

The identity $N^3/(\Lambda|W|) = 9\times$ (random-model excess) holds to the last digit printed, and the
measured excess is $1.64$ times the random model, the same factor h205 found at $\varepsilon = 10^{-4}$.
P3 as registered (the quotient $\mathrm{ratio}_6/\text{measured excess} \in [3,12]$) holds at $375.1/123.06 = 3.05$
and $262.7/85.47 = 3.07$ — at the edge of the interval, because the measured ratio sits a factor $1.8$ below
the proved floor while the measured excess sits $1.64$ above the random model. **Reading: the near-energy
of 248 and the focusing gap of Proposition 1 are the same quantity in two languages.**

## 4. (P2) The true weights sit at the diagonal, not at the focus (computed)

The realised narrow sum at one $Y$, grouped into the passage sums $B_\theta$ by the labels $(k,n,j)$
(`focus.py`, `midpoint.py`):

| | $10^8$, $X{=}5000$ | $10^8$, $X{=}3600$ | $10^{10}$ | $10^{11}$ |
|---|---|---|---|---|
| passages | $174$ | $172$ | $736$ | $1555$ |
| $\sum\lvert B_\theta\rvert$ | $98.59$ | $85.88$ | $467.62$ | $1094.57$ |
| $\bigl(\sum B_\theta^2\bigr)^{1/2}$ | $11.98$ | $9.32$ | $28.11$ | $44.22$ |
| coherence $\lvert\sum B\rvert/(\sum B^2)^{1/2}$ | $0.339$ | $0.917$ | $0.863$ | $0.133$ |
| $\sum\lvert B\rvert/(\sum B^2)^{1/2}$ vs $\sqrt{\#}$ | $8.23$ vs $13.19$ | $9.21$ vs $13.12$ | $16.63$ vs $27.13$ | $24.75$ vs $39.43$ |

and over $30\,000$ consecutive $Y$ (h205's `w5000.npz`, `w3600.npz`): $\max|S|/\sigma = 3.27$ and $3.62$.
The focusing configuration would give $|S| = \sum|B_\theta| = 9.01\,\sigma$ and $9.73\,\sigma$. So the realised
sum never comes within a factor $2.8$ of its own focus, and typically sits at $1\,\sigma$, a factor $9$ below it.
P2 holds except for the clause "$\sum|B|/\sigma \ge 15$", which fails ($9.01$, $9.73$): the magnitudes
$|B_\theta|$ are themselves spread ($\sum|B|/(\sum B^2)^{1/2} = 0.62$–$0.70$ times $\sqrt{\#}$), so the focus of
the *true* magnitudes is $9\sigma$, not $13\sigma$.

## 5. The mechanism, and Theorem N without weights (derived; midpoint checked)

Why the true weights cannot focus is visible in closed form. By Proposition 4.2 the $m$-th weight is
$G_m(I_\theta, j/k) = \sum_{x\in I_\theta}e(-mjx/k)$, which for an interval $I$ of integers factors as
$e(-mj\,x_{\rm mid}/k)\cdot D$ with $D = \sin(\pi mj|I|/k)/\sin(\pi mj/k)$ **real**: the weight's argument is
the midpoint term, up to a sign. The passage is centred on its crossing, $x_{\rm mid} = x_{\ast} + O(1)$,
$x_{\ast} = \sqrt{Y/L} = u/\sqrt L$ (`midpoint.py`: median $|x_{\rm mid} - x_{\ast}|$ is $0.0316$ and $0.0320$
of the passage half-length, $0.26$ and $0.22$ in $x$, against median half-lengths $8.5$ and $5.5$; max $0.99$
and $1.18$ half-lengths, the non-interval passages of h179). Hence the $\theta$-term's total phase is

$$2m\sqrt{YL} - \frac{mj\,x_{\rm mid}}{k} \;=\; m\,u\Bigl(2\sqrt L - \frac{j/k}{\sqrt L}\Bigr) + O(mj/k) \;=\; m\,u\,\Psi(\theta) + O(mj/k),\qquad \boxed{\ \Psi = \frac{2n + j/k}{\sqrt{n + j/k}} = \frac{n + L}{\sqrt L}\ }$$

using $2L - j/k = n + L$. So, up to signs and the $O(1)$ endpoint terms,

$$C_{\rm nar} \;\approx\; \sum_{m\ne0}\frac{-1}{2\pi im}\sum_\theta \pm\bigl|G_m(\theta)\bigr|\;e\bigl(m\,u\,\Psi(\theta)\bigr),$$

**an exponential sum with non-negative weights in one explicit algebraic function of the Farey data.**
Theorem N on the top of the band is the statement that the values $u\,\Psi(k,n,j) \bmod 1$ do not concentrate
as $\theta$ runs over the narrow Farey data at $u = \sqrt Y$. Focusing is precisely concentration of
$u\Psi$ in a single residue, and the measured sign balance of $B_\theta$ refutes it here ($84$ positive
against $90$ negative, and $77$ against $95$: imbalance $-0.46$ and $-1.37$ in units of $\sqrt{\#}$).

Two structural notes on $\Psi$, both consistent with Section 4.4 of the manuscript (no free lunch):
$\partial\Psi/\partial j = \frac{1}{k}\bigl(\frac{1}{\sqrt L} - \frac{2n + j/k}{2L^{3/2}}\bigr) = \frac{j}{2k^2L^{3/2}}$,
so $u\,\partial_j\Psi \asymp Y^{1/2}j/k^2 \ge Y^{1/6}$ for $j \ge 1$ — the random regime, with a stationary
point exactly at $j = 0$ (the resolved/Fresnel part that the cut $k > k_1$ removes), and
$u\,\partial^2_j\Psi \asymp Y^{1/2}/k^2 \asymp Y^{1/6}$, equally large. The gain of the reformulation is not a
smaller derivative; it is that the weights are now real and non-negative, so every remaining question is
about one function $\Psi$ mod 1.

## 6. Verdict

**Idea 4 is disproved as an escape, and it prices the wall exactly.**

1. BDG/Wooley do not apply by hypothesis: dimension one, no curvature, no torsion, and (248's exact
   energies) no translation–dilation-invariant system to iterate.
2. Proposition 1 (proved): any coefficient-blind $L^p$ mean value for this system fails for
   $p > p^{\ast} = 2\ln(\Lambda|W|)/\ln N \to 3$. The sixth moment fails by $N^3/(\Lambda|W|) = Y^{1/2}/\Lambda$:
   **section 248's threshold $s \le 3/2$ and its $Y^{1/2}$ deficit are sharp for every method blind to the
   weights' phases**, and are the same number as the near-energy excess (identity of Section 3, to the digit).
3. The true weights use none of that freedom (Section 4): coherence $0.13$–$0.92$ against a focus of
   $\sqrt{\#}$, $\max|S| = 3.3\,\sigma$ over $30\,000$ $Y$ against a focus of $9\,\sigma$. **The whole $Y^{1/2}$
   is the price of admitting coefficients the problem does not have.**

**The obstruction and its assumptions.** The wall is now one assumption, named three times over
(sections 234, 248, here): *the weights are used only through their absolute values.* Under it the
exponent is $p^{\ast} \to 3$, proved sharp. Break it, and Proposition 1 says nothing at all.

**What to break next, in order.** (i) Idea 16 in its sharpened form: the target is now weight-free,
$\sum_\theta|G_1(\theta)|\,e(u\Psi(\theta)) = o(Y^{1/3})$ with $\Psi = (n+L)/\sqrt L$ and non-negative weights —
a one-dimensional Weyl sum over the Farey data at level $K_0$, where the only remaining freedom is the
arithmetic of $\Psi$ at the Farey points (the $j$-derivative $uj/(2k^2L^{3/2})$ makes the $j$-sum a genuine
Weyl sum with a stationary point at $j = 0$, and the $k$-sum is where section 234's $K_0$ lives: the two
coordinates of the wall are $j$ and $k$). (ii) The equidistribution of $\Psi$ over the *whole* band
($\Lambda$ widened, worth $Y^{2/9}$ by 248) is compatible with (i). (iii) A curved lift is not available, and the reason is
quantitative, not formal: the only candidate second variable is the band position $\eta$ (the phase does
depend on it, through $L \in [Y/(4X^2), Y/X^2]$), and averaging over $\eta$ *is* admissible for the band total,
since the Corollary needs $\sum_{\rm blocks}$ and not each block — but the band carries only
$\asymp\log Y$ dyadic blocks, so an $\eta$-average can supply at most a logarithm, exactly as section 247's
$Y^{1/3}$ window does. Decoupling needs a window long in the variable it decouples; this problem has one
long variable ($u$), and in it the phase is linear. **That is the structural reason idea 4 cannot work,
independent of Proposition 1.**
