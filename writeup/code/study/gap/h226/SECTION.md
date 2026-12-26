## 269. The fragment population of section 267 **derived**: two bounded ratios cap both exponents, so the run bound is $\Theta(\mu)$ — no asymptotic saving and no degradation — and the "independent signs" heuristic is replaced by the sawtooth autocorrelation at the fragment's own $\beta'$ (h226, registered $23{:}07$ UTC, held-out $10^{13}$, [`../gap/h226/NOTE.md`](../gap/h226/NOTE.md), `frag.py`, `analyse.py`, `model.py`, `check.py`, `split_beta.py`, json)

**The geometry (derived, written before the runs).** $\mathrm{d}\beta'/\mathrm{d}x = -2Y/x^3$ gives
$\int_X^{2X}2Yx^{-3}\mathrm{d}x = 3Y/(4X^2) = 3$: **$\beta'$ sweeps the circle exactly three times across
the block at every $Y$** (proved; measured $3.00$ at all seven scales). A column is resolved
($k_x \le k_1 = 0.44\gamma^{-1/6}$) iff $\beta'$ lies within $\asymp\gamma^{1/3}/k$ of a fraction $j/k$
with $k \le k_1$, so **bulk runs are the gaps between the resolved cells**:
$N_{\rm bulk} = \int_X^{2X}2\gamma_x\sum_{k\le k_1(x)}\phi(k)\,\mathrm{d}x$, an integral with no free
power, which tracks the integer jumps of $\#F(k_1)$ as $k_1$ crosses $1, 2, 3, \dots$ inside the block.
Measured $N_{\rm bulk}/$this $= 1.302, 1.264, 1.198, 1.222, 1.135, 1.199, 1.159$ at $10^7$–$10^{13}$,
**flat at $1.20$ (slope $-0.0079 \pm 0.0023$)** where the pure power $\gamma_0^{-1/3}$ drifts at
$-0.0380 \pm 0.0180$. **Fragments are narrow islands in the transition layer** $|\delta|\asymp\gamma^{1/3}/k$
where the small-$k$ cost crosses the generic $\gamma^{1/3}F(\Lambda)$ and $F$'s $O(1)$ fluctuation makes
the winner alternate, each island one Farey cell wide: $\ell_{\rm frag}\asymp\gamma^{-1/3}\asymp K_0$ and
$N_{\rm frag}\asymp\gamma^{-1/3}k_1\asymp\gamma^{-1/2}$. The sharpest confirmation is
$\bar k_{\rm frag}/K_0 = 1.026$–$1.068$, flat to $\pm 2$ % over seven scales with exponent
$+0.1677 \pm 0.0015$ against $1/6$ — a fragment *is* one cell of near-maximal denominator.

**Both of 267's fitted exponents are pre-asymptotic, and each is capped by a bounded ratio.** Write
$\ell_{\rm frag} = \rho\,\bar k_{\rm frag}$ and $N_{\rm frag}\ell_{\rm frag} = \theta\cdot(\text{layer
columns})$. **$\rho < 1$ holds for every single fragment** — $0$ of $238$ at $10^{10}$ and $0$ of $984$ at
$10^{12}$ have $\rho \ge 1$, $\max\rho = 0.892, 0.930$ — because a fragment is by definition a run with no
complete period, so $\ell_{\rm frag} \le \bar k_{\rm frag} = \Theta(Y^{1/6})$ and **the exponent of
$\ell_{\rm frag}$ is at most $1/6$**: 267's $0.19$ cannot persist (measured $0.1853 \pm 0.0025$ overall,
$0.1747$ top three, $0.1758$ last step, the excess being $\rho$ rising $0.290 \to 0.374$ with increments
collapsing to $+0.0037$). And $\theta \le 1$ trivially, rising $0.135 \to 0.253$, so
$N_{\rm frag}\ell_{\rm frag} = O(\gamma^{-5/6})$ and **$N_{\rm frag} = O(Y^{1/4})$** against 267's fitted
$0.277$ (measured $0.2761 \pm 0.0111$ overall, $0.2419$ at the last step). Honest caveat: $\theta$ rising
at $+0.05$/decade reaches $1$ only near $Y \approx 10^{25}$, so over the measured range 267's description
is the right one and the cap is asymptotic.

**The asymptotic claim, decided at a held-out scale (the registered P5).** Both shares are shares of one
sum and $\sum|B_{\rm run}| \le \sum|B_{\rm pass}| = 0.19\mu\ln K_0$, so the rise cannot be a power
forever. Measured: the **total** share $\sum|B_{\rm run}|/\mu$ has exponent $-0.0045 \pm 0.0073$ over
seven scales — statistically flat ($0.1053, 0.0882, 0.0974, 0.0941, 0.0909, 0.0941, 0.0938$) — and the
held-out $10^{13}$ value is $\mathbf{0.09379}$ against $0.108$ from 267's $Y^{+0.055}$ extrapolation,
while the fragment share's local slope decays monotonically $+0.0537 \to +0.0453$ (top three)
$\to +0.0267$ (last step). Hence

$$\sum|B_{\rm run}| \;=\; \Theta(\mu):$$

**the run decomposition supplies no asymptotic saving (267's conclusion stands) and no asymptotic
degradation (267's rate $Y^{+0.055}$ does not)** — that was the fragment term alone, and the bulk term
falls at a compensating rate (measured $-0.0467$ to $-0.0550$ against the derived $-1/12$; my P6, which
asked for the steeper derived decay, **fails**). Asymptotically the bulk share dies and the total tends
to the fragment constant, currently $0.060$.

**The fragment law: 267's "independent signs" refuted, and the true law has no free parameter.** The
per-column rms of $\psi$ inside a fragment is $0.2890$ and $0.2885$ — exactly $1/\sqrt{12}$ — so
independence would give $c_f = \sqrt{2/\pi}/\sqrt{12} = 0.2303$, and the lattice model
$\sum_{h<\ell}\psi(c+hj/k+\gamma h^2)$ returns $c_f = 0.158$–$0.220$ over $k = 27$–$84$. The measured
$c_f$ is $0.353$ and $0.361$, i.e. $1.53$–$1.57$ times independence, with lag-1 autocorrelation $+0.315$
and $+0.110$. **The correlation is the sawtooth autocorrelation $6B_2(\{\beta'\})$ at the fragment's own
$\beta'$**, which is beside the resolved fraction $j_0/k_0$ of its transition layer, since the argument
steps by $\theta \equiv -\beta'$ (section 258): predicted $+1, -1/2, -1/3$ beside $0/1, 1/2, 1/3$ against
measured $+0.775/+0.893$, $-0.530/-0.493$, $-0.299$ at $10^{10}/10^{12}$, with class constants
$c_f = 0.412/0.550$, $0.247/0.287$, $0.206$. So the fragment mass is carried by the **coherent** $0/1$
class, where the sawtooths add rather than cancel — there is no internal cancellation in a fragment to
find, and 267's drift of $p_{\rm single}$ from $0.602$ to $0.485$ is the mixture tilting away from that
class as $k_1$ admits more.

**Where this leaves 48.** The narrow sum is carried by $\Theta(Y^{1/4})$ fragments of length
$\Theta(Y^{1/6})$, with an exactly known coherence constant per class and a total of absolute values
$\Theta(\mu)$ with no logarithm left to remove, so the elementary side is cancellation **between** the
fragment sums, which section 264's $R_{\rm run} = 1.10 \pm 0.03$ puts at the random-sign null — the wall
of sections 248 and 259 one level down. What is new and usable: the fragments are now classified by the
fraction $j_0/k_0$ they sit beside, each class with its own exact coherence, so the between-fragment sum
is a sum over $\asymp k_1^2 \asymp Y^{1/6}$ classes of structured blocks and not one population. Cheapest
next test: whether the *signed* class sums cancel against each other at a fixed $Y$ — the coherent $0/1$
class ($64$ % of fragments at $10^{10}$, $40$ % at $10^{12}$) against the anticoherent $1/2$ and $1/3$
classes. Owed: the constant $1.20$, the limits of $\rho$ and $\theta$, and the full $c_f(\beta')$ from
$E[B^2] = \frac{\ell}{12}(1+2\sum_{d\ge1}(1-d/\ell)6B_2(\{d\beta'\}))$. Score **47**.
