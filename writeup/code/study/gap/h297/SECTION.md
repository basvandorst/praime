## 342. The mechanism for section 339's nearest-neighbour anticorrelation: **it is the sawtooth along the hyperbola's own rotation, its value is $-1/4$ exactly, and it is not a property of the passages at all** (h297, registered before any run, verdict hashed before the held-out $10^{12}$; [`../gap/h297/NOTE.md`](../gap/h297/NOTE.md), eight scripts, three json)

Section 339 measured a nearest-neighbour anticorrelation between consecutive narrow passages, priced it at a constant $1.15$–$1.26$, and left one item owed: *no mechanism*. Its own guess was that $\psi$-mass pushed out of one passage lands in its successor. That guess is wrong, and so is the framing: **the coupling is not between passages.** It is an exact two-point property of the sawtooth sampled along the rotation that the hyperbola itself defines, and the passages inherit it at their seams because they are intervals in $x$.

**Machinery (P1).** [`../gap/h280/passlib.py`](../gap/h280/passlib.py) reproduces **all eight** of h180's figures at $Y=10^{10}$ ($961$, $956$, $-91.0957$, $-17.4197$, $636.5298$, $1.0389$, $-73.676$, $150.3061$); two were required, eight checked. [`verify.py`](../gap/h297/verify.py)

**Three structural facts, established before registration** ([`struct.py`](../gap/h297/struct.py), [`inputs.py`](../gap/h297/inputs.py)). (i) **Passages are not intervals in $x$**: $1134$ maximal $x$-runs of constant $(k,n,j)$ against $961$ distinct keys at $10^{10}$; $14.2\,\%$ of runs have $\mathrm{key}_i = \mathrm{key}_{i+2}$, so the argmin flips back and forth. Section 339 ordered passages by mean $x$; true adjacency is the $x$-run. (ii) **Consecutive narrow runs never share $k$** — same-$k$ fraction $0.0000$ at $10^9$, $10^{10}$ and held-out $10^{12}$ — because the run boundary *is* the switch of the argmin. The phase step therefore changes at every boundary and **no $k$-cycle continues across one**, which kills section 339's own guess before any measurement. (iii) $L/k$ has median $1.19$–$1.26$ and $45\,\%$ of passages are shorter than one cycle. The sawtooth multiplication theorem $\sum_{m<k}\psi(c+mj/k)=\psi(kc)$, $\gcd(j,k)=1$, holds with $0$ failures of $782$ in exact rationals — the engine of (ii)'s cycle picture, verified and then not needed.

### The law

Write $\psi(t)=\{t\}-\tfrac12$. The summand is $\psi(\alpha_x-a_x)$ with $\alpha_x=\{Y/x\}$, and
$$\alpha_{x+1}-\alpha_x \;=\; -\frac{Y}{x(x+1)} \;\equiv\; -\beta_x \pmod 1,\qquad \beta_x=\{Y/x^2\},$$
so along $x$ the sawtooth is sampled on a **rotation of step $\beta$**.

> **Proposition R (the rotation law).** For $t$ uniform mod $1$ and any $u$,
> $$\frac{\operatorname{Cov}\bigl(\psi(t),\psi(t+u)\bigr)}{\operatorname{Var}\psi}\;=\;6B_2(\{u\})\;=\;6\{u\}^2-6\{u\}+1 .$$

*Proof.* $\psi(t)=-\sum_{m\ge1}\frac{\sin 2\pi mt}{\pi m}$. Orthogonality gives $\mathbb E[\sin(2\pi mt)\sin(2\pi m't+2\pi m'u)]=\tfrac12\cos(2\pi mu)\,\delta_{mm'}$, so the covariance is $\frac{1}{2\pi^2}\sum_{m\ge1}\frac{\cos 2\pi mu}{m^2}=\frac{1}{2}B_2(\{u\})$ by $\sum_{m\ge1}m^{-2}\cos 2\pi mu=\pi^2B_2(\{u\})$. At $u=0$ this is $B_2(0)/2=1/12=\operatorname{Var}\psi$. $\square$

Hence at lag $h$ in $x$, $r(h)=6B_2(\{h\beta\})$. **Proved**; the Fourier identity is checked numerically to $5.6\cdot10^{-12}$ and $\operatorname{Var}\psi$ measured as $0.083292$ against $1/12=0.083333$.

> **Corollary B (the band constant).** On the top-of-band block $x\in(X,2X]$ with $X=\lfloor\sqrt Y\rfloor$ one has $\beta=Y/x^2\in[\tfrac14,1)$ with density $\tfrac12\beta^{-3/2}$, so $\mathbb E\beta=\tfrac12$, $\mathbb E\beta^2=\tfrac{7}{24}$ and
> $$\mathbb E\,r(1)\;=\;6\cdot\tfrac{7}{24}-6\cdot\tfrac12+1\;=\;-\tfrac14\quad\textbf{exactly.}$$

*Proof.* $x=\sqrt Y\,\beta^{-1/2}$ gives $|dx/d\beta|=\tfrac12\sqrt Y\,\beta^{-3/2}$ over an $x$-range of length $\sqrt Y$, and $\int_{1/4}^1\tfrac12\beta^{-3/2}d\beta=1$; the two moments are elementary. Crucially $\beta<1$ on the band, so $\{\beta\}=\beta$ and **$h=1$ does not wrap** — this is what makes the constant clean. $\square$

### What it predicts, with no free parameter

[`law.py`](../gap/h297/law.py) evaluates $\mathbb E[6B_2(\{h\beta\})]$ on the block's own $\beta$ and compares with the measured autocorrelation of $\psi$ in $x$:

| lag $h$ | 1 | 2 | 3 | 4 | 5 | 7 | 10 |
|---|---|---|---|---|---|---|---|
| measured, $10^{10}$ | $-0.2497$ | $-0.0586$ | $+0.1072$ | $+0.0209$ | $-0.0722$ | $+0.0516$ | $-0.0033$ |
| law | $-0.2500$ | $-0.0589$ | $+0.1070$ | $+0.0207$ | $-0.0725$ | $+0.0513$ | $-0.0035$ |
| measured, $10^{12}$ **held out** | $-0.2501$ | $-0.0589$ | $+0.1069$ | $+0.0206$ | $-0.0725$ | $+0.0513$ | $-0.0036$ |

Largest discrepancy over $h=1,\dots,10$ at the held-out scale: $\mathbf{7\cdot10^{-5}}$. Measured $r(1)$ is $-0.2504$, $-0.2497$, $-0.2501$ at $10^9$, $10^{10}$, $10^{12}$ against the exact $-1/4$. **H1, H2 hold.**

### The coupling is not a passage effect, a seam effect or a crease effect

- **Trimming.** Remove $g$ values of $x$ from each end of every run and recompute $B$ ([`mech.py`](../gap/h297/mech.py)). Pooled $\rho_s$ at lag 1: $-0.2478,\,-0.1326,\,-0.0597,\,+0.0037,\,+0.0469$ for $g=0,1,2,3,5$ at $10^9$. What the trim removes is exactly the adjacent-$x$ pairs the partition splits.
- **The seam is ordinary** ([`offs.py`](../gap/h297/offs.py)). $\operatorname{Cov}(\psi_b,\psi_{b+1})/\sigma^2=-0.229$ at seams against $-0.237$ at interior control points drawn at the same $Y$, and $\mathbb E|\psi|$ is $0.2444$ against $0.2489$. A seam carries no special value and no special covariance: it is an ordinary neighbouring pair that happens to be cut.
- **The crease carries nothing.** At every boundary the argmin switches $k\to k'$, so $a$ has a kink; the tie gap is uncorrelated with the pair product ($-0.0125$ at $10^9$, $+0.0064$ at $10^{10}$, against $3/\sqrt{n}=0.137$, $0.091$). **P7's falsifier is met.**
- **Not fragmentation.** The effect is the same in long and short runs: $\rho_s=-0.2731$ on pairs with both $L\ge20$ against $-0.2799$ with both $L<20$.
- **Not the incomplete arc.** The cycle-completion signature is null at both training scales ($-0.057$, $-0.045$ against $0.137$, $0.091$), as predicted by structural fact (ii).

### "Range exactly one" is an artefact of the passage scale

In $x$ the range is **not** one: $r(3)=+0.107$ and $r(5)=-0.073$ are an order of magnitude above noise and are predicted to three decimals. The autocorrelation is an oscillating, slowly decaying function of $\{h\beta\}$, not a nearest-neighbour coupling. Section 339's nulls at passage lags $2,3,5,10$ are correct and mean something different: a passage is $\approx47$ values of $x$, so passage lag $2$ is $\approx94$ apart in $x$, where $6B_2(\{h\beta\})$ averages to a few parts in a thousand. **Range-one is a property of the coarse-graining, not of the sum.**

### What this does to section 339's price, and to its stall

Section 339 asked why the drift in $\rho$ decelerates when a power saving needs $\rho\to-1/\nu=-1/2$. **There is no drift.** The constant is $-1/4$, exact and scale-free, fixed by the band's $\beta$-density alone; it cannot move with $Y$ because nothing in Corollary B depends on $Y$. The apparent movement is the passage-level proxy converging on it: run-level $\rho_s(1)$ is $-0.2478$, $-0.2606$, $-0.2873$ at $10^9$, $10^{10}$, $10^{12}$, while the quantity it estimates sits at $-0.250$ throughout. Section 339's two arguments against reading it as a power were right, and the reason is stronger than either: $-1/2$ is not a limit that the data are failing to reach, it is a *different number from a theorem*. The amplitude factor $\sqrt{1+\rho\nu}$ with $\rho=-1/4$, $\nu=2$ is $\sqrt{1/2}=0.707$, i.e. a constant $1.41$ — section 339's $1.15$–$1.26$ measured on passages, now derived and slightly larger.

Section 339's $1+\rho\nu\ge0$ claim is correct but trivially so: it is $\operatorname{Var}\ge0$ for the window sum, not a feature of this object.

**On Hypothesis K: orthogonal, and that is now provable rather than asserted.** Section 328 states K as square-root cancellation in the $k$-sum at generic pieces. Proposition R is a two-point statement about a sawtooth on a rotation; it contains no arithmetic beyond $\beta=Y/x^2$, its constant is universal over $Y$, and it prices to a factor $\sqrt2$. It can be neither evidence for K nor against it, and it closes the pair structure as a degree of freedom for a second and independent reason: **the structure exists, it is exactly computable, and it is a constant of the band's geometry.**

**Partly explained, partly not.** The same band-averaged law predicts $\mathbb E B^2$ to $4$–$16\,\%$ at median run length ($1.069$ against $0.920$ at $10^9$; $1.090$ against $1.046$ at $10^{10}$) — but it over-predicts by $2.8$ when long runs are included ([`pred.py`](../gap/h297/pred.py)) and by $1.35$ at the held-out scale, so **H7 fails**. Long passages cancel more than a stationary process with this exact autocovariance does, which is section 337's super-cancellation seen from a second direction and still unexplained. A run-local $\beta$ is the wrong model and fails by a factor $13$ ([`localvar.py`](../gap/h297/localvar.py)): at fixed $\beta$ the rotation is near-periodic and the variance would grow like $L^2$.

### Validation

[`validate.py`](../gap/h297/validate.py) recomputes everything from scratch in plain Python with no `numpy` and no reuse of the measurement code, at $Y=1\,112\,743\,072$ (section 339's validation $Y$): $\mathbb E\,r(1)=-1/4$ in exact `Fraction` arithmetic; the Fourier identity to $5.6\cdot10^{-12}$ at three $u$; $\operatorname{Var}\psi=0.083292$; measured against law at $h=1,\dots,5$ agreeing to $\le 6.3\cdot10^{-4}$ ($-0.25062$ against $-0.24999$); the trim effect $-0.278143\to-0.021478$ at $g=3$; and $534$ runs against $459$ distinct keys, independently confirming that passages are not $x$-intervals.

### Clauses

**P1 fails** at both training scales: $\rho_s$ on true $x$-runs is $-0.2478$, $-0.2606$ against section 339's $-0.1239$, $-0.1628$ on $x_c$-ordered passages, differences $0.124$ and $0.098$ against a registered $0.04$. **339's R6 is not measured on adjacency**, and its numbers are diluted by non-contiguity. **P2 holds** at both training scales. **P3 holds** at the passage level and is **refuted as a statement about the sum**. **P4 holds** and is now derived. **P5 fails, falsifier met** ($0.015$ against a registered $\ge0.6$) — this is the finding that located the mechanism. **P6 fails**: the no-free-parameter MA(1) block variance is $+15\,\%$ to $+31\,\%$ off, consistent with P3's refutation. **P7's falsifier met.** **P8 holds**: the first eighth is $1.09$–$1.12$ times as correlated as the rest ($-0.2724$ against $-0.2436$; $-0.2786$ against $-0.2562$) and every verdict agrees between halves — section 334's endpoint effect is present and does not touch any conclusion. Held out: **H1, H2, H4, H6 hold; H3, H5, H7 fail.**

**My own faults.** P5 was registered the wrong way round: I reasoned that a bounded boundary term would survive trimming and registered survival, when the measurement that mattered was the one that killed it — the right registration was the pair, and I had written only one side. P6 inherited the same error, since both assumed a boundary term exists. H5's arc statistic is **confounded with run length** ($r_p=L\bmod k$ carries $L$, and $|B|$ grows with $L$) and I registered it uncontrolled, so its held-out failure at $-0.068$ against $0.042$ is not evidence for cycle completion — structural fact (ii) rules that out independently — but it is a statistic I should not have registered in that form. Three of eight main clauses failed and the pattern is the one this project keeps repeating: **I registered the mechanism I expected instead of the discriminating measurement.** The trim ladder, which found the answer, was registered only as a side test of a hypothesis that was itself wrong.

**Owed.** Section 337's super-cancellation at long runs is still unexplained and is now sharper: the exact autocovariance is known, and long passages still cancel $2.8$ times better than it implies, so the excess is a genuine discrepancy-theory effect (the Ostrowski/three-distance structure of $\beta$ within a run) that Proposition R does not reach. Whether the $-1/4$ survives outside the top-of-band block is untested: Corollary B is a statement about $x\in(X,2X]$, and a different block gives a different $\beta$-range and therefore a different constant — $\mathbb E\,r(1)=-1/4$ is **not** universal, only scale-free. Score **47**, unmoved: the last elementary degree of freedom is now not merely priced but derived.

**Process note, for reproducibility.** This work was done in `gap/h294` and `gap/h295` before being moved to `gap/h297`: my brief named `h294`, which already held section 339's work, and `h295`, which held a live fork's. Section 339's folder was committed and is restored intact (`git checkout --`, its `SECTION.md` is section 339 again); `h295` was untracked and I destroyed three of its files, which is recorded for its owner in [`../gap/h295/CLOBBERED_BY_h297.txt`](../gap/h295/CLOBBERED_BY_h297.txt). My own registration files were never touched and are the pre-run artefacts they claim to be, hashed in [`../gap/h297/REGISTERED.sha256`](../gap/h297/REGISTERED.sha256). Three forks collided on folder names tonight (h293/h294/h295, see also `CLOBBERED_BY_h296.txt`); **a brief should assign a folder that the fork verifies is empty before writing, and no fork should `mv` into a directory it has not listed first** — the second is my error and the costlier one, since `mv` onto an untracked file is unrecoverable where an overwrite of a committed one is not.
