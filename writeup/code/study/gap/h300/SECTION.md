## 345. Adversarial referee of the five propositions of this evening, as mathematics: **four are complete and one is *stronger* than its author's phrasing — but section 340's derived constant is wrong, its true value is $4\zeta(-\tfrac12)(2^{-1/2}-2)+2-2\sqrt2$, and "every degree of freedom is a constant" is wrong on two of its four entries** (h300, nine objections registered 18:55 UTC before any computation, verdicts hashed 19:03 UTC before a fresh held-out $Y$; [`../gap/h300/NOTE.md`](../gap/h300/NOTE.md), [`../gap/h300/PREDICTION.txt`](../gap/h300/PREDICTION.txt), six scripts)

Five propositions landed between 16:00 and 19:00 UTC, each checked only by its own author and two of them spot-checked by the main session, and together they carry the evening's conclusion. This referees them as mathematics. **Three of my nine objections were wrong, two of those in the refereed sections' favour.**

### The five

**1. Proposition R and Corollary B (342) — complete, and its scope is the right scope (O1, O2).** My two scope worries both fail. (i) The statement uses $\beta=\{Y/x^2\}$ where the exact increment is $\alpha_{x+1}-\alpha_x=-Y/(x(x+1))$; substituting one for the other moves the law's value by $<2\cdot10^{-5}$, and the measured $r(1)$ sits $9.4\cdot10^{-4}$, $2.1\cdot10^{-3}$, $3.9\cdot10^{-4}$ from $\mathbb E[6B_2(\{\beta\})]$ at $10^9,10^{10},10^{12}$ — inside my registered $3\cdot10^{-3}$. (ii) The worry that mattered: Corollary B is derived on $x\in(X,2X]$, and if the narrow passages lived where $\gamma=Y/x^2$ is pinned near $1$ the law would give $r(1)\to+1$, describing a different population from the one 339 measured. They do not: [`../gap/h280/passlib.py`](../gap/h280/passlib.py)'s own docstring is *"Block x in (X, 2X], X = Xf*sqrt(Y)"*, exactly Corollary B's range, and $\gamma$ spans $[0.2500,1.0000]$ at all three scales. **Corollary B's population is 339's population**, and the $-1/4$ applies to the object 339 measured.

**2. Proposition RL (340) — complete, and stronger than stated (O3, O4). My expectation was wrong.** I registered that *"the matching polynomial is forced integer-valued"* is looser than the run supplies, since $Q$ agrees with $\lfloor Y/x\rfloor$ at $\Lambda$ points only. It is not loose: the run's points are **consecutive** integers, so every Newton coefficient $\Delta^jf(a)$ is an integer and $Q=\sum_j\Delta^jf(a)\binom{x-a}{j}$ is integral at **every** integer by the binomial basis — $405$ evaluations far outside their runs, $0$ non-integral. 340 claims less than it has proved. The $\lVert\gamma\rVert=0$ case (O4) is covered as the $\min$ intends: at $Y=10^8$ there are $24$ values of $x$ with $x^2\mid Y$, where $1+1/\lVert\gamma\rVert$ is vacuous, and the $\sqrt{2x/\gamma}$ entry binds at every one — $0$ violations, e.g. $x=5000$, $\gamma=4$, true run $36$ against bound $50$.

**3. Proposition F1 (331) — complete, at every degree and away from the endpoint (O6).** $0$ failures of $27$ settings over $Y=10^8,10^{10},10^{12}$ at $x_0=1.0A,0.8A,0.6A$ and $d=1,2,3$, every $t$ checked in exact rationals with the Taylor error verified $\le1$; and $0$ of $9$ at the held-out $Y=999\,999\,999\,989\,989$. The sign is $(-1)^d$ as BR2 requires.

**4. The wrap-class extension (338 item 4) — already repaired (O9).** Registered so that no unnecessary edit was made: 338's Owed paragraph carries the dated *"[Answered 27 Dec 2026, section 340]"* banner with the undercount factor, so the scope 340 forced is in place. No amendment.

**5. The mod-2 floor-sum law (338 item 1) — complete with the main session's $q>3$.** The $\chi$-independence is not a sign convention that could fail: $h(-q)$ odd makes $\chi(a)h\equiv h\equiv1$ for **either** sign of $\chi(a)$, which is why 338's held-out run found the law blind to $\chi$, and the only failures in a full sweep are the non-integral $q=3$.

### Section 340's constant is wrong, and so was my replacement (O5)

340 derives $K_1/\sqrt Y\to\zeta(3/2)/8=0.3266$, measures $0.2462$–$0.2501$, and files the gap as owed. I registered that the derivation is wrong and the answer is exactly $1/4$. **The first half is confirmed exactly, the second is refuted by my own falsifier.**

The diagnosis holds: the total $x$-length carrying $\gamma\ge1$ telescopes to $\sqrt Y$ exactly, $\sum_{n\ge1}[n^{-1/2}-(n+1)^{-1/2}]=1$ (measured $0.999500$), whereas $\zeta(3/2)/2=1.3057$ sums the large-$n$ approximation $\tfrac12n^{-3/2}$ and **overshoots by the factor $1.3063$** because that approximation is wrong at $n=1$ ($0.5$ against $0.2929$) — which is also, to three digits, $0.3266/0.2500$.

But $1/4$ assumes $\lVert\gamma\rVert$ averages against a flat measure. Within each unit sweep the measure is $\propto\gamma^{-3/2}$, so the correct limit is $\tfrac12\int_1^\infty\lVert g\rVert g^{-3/2}\,dg$. Splitting each $[n,n+1]$ at $n+\tfrac12$ and integrating $g^{-1/2}$ and $g^{-3/2}$ gives the term $4\sqrt{n+\tfrac12}-2\sqrt n-2\sqrt{n+1}$, and $\zeta(s,\tfrac12)=(2^s-1)\zeta(s)$ at $s=-\tfrac12$ then closes it:

$$\lim_{Y\to\infty}\frac{1}{\sqrt Y}\sum_{x\le A}\Bigl\lVert\frac{Y}{x^2}\Bigr\rVert\;=\;4\zeta(-\tfrac12)\bigl(2^{-1/2}-2\bigr)+2-2\sqrt2\;=\;0.246671637\ldots$$

| check | value |
|---|---|
| partial sums $+$ asymptotic tail, $N=10^5,10^6,10^7$ | $0.246671641$, $0.246671638$, $0.246671640$ |
| measured $\sum\lVert\gamma\rVert/\sqrt Y$ at $10^8,10^{10},10^{12},3.33\cdot10^{12}$ | $0.246194$, $0.246696$, $0.246655$, $0.246688$ |
| **held out**, $Y=999\,999\,999\,989\,989$ | measured $0.246671$ vs closed form $0.246672$, gap $\mathbf{8.1\cdot10^{-7}}$ |

So 340's owed (b) is closed, in neither of the two directions on offer: the constant is $0.2467$, not $0.3266$ and not $1/4$, and $K_1/\sqrt Y=0.2685,0.2586,0.2520,0.2501$ converges to it rather than to $0.25$, consistently with $K_1/\sum\lVert\gamma\rVert\to1$ from above. Nothing in 340's conclusion moves: the class still costs $\Theta_d(\sqrt Y)$.

### The composition, which was the point (O8)

**(a) Nothing is double-counted.** 339 item 7 lists its four localisations side by side and no line in the log multiplies $1.26$ by 342's $\sqrt2$. They are the **same effect**: 342 shows the passage figure is the $x$-adjacency figure diluted by coarse-graining, so $1.41$ is the price and $1.26$ an underestimate. I confirmed $\sqrt2$ independently — against my own registered expectation (O7) — by asking whether the exact autocovariance prices a block **sum**: $1+2\sum_{h<L}(1-h/L)\mathbb E[6B_2(\{h\beta\})]$ reproduces the measured $\mathbb E[(\sum\psi)^2]$ to within $15\,\%$ at every $L\le47$ at two of three scales ($1.007,1.022,0.969,1.207$ at $10^9$; $0.992,0.991,0.948,0.900$ at $10^{10}$; $1.000,1.003,1.010,1.035$ at $3.33\cdot10^{12}$). At $L=200$ the ratio is **erratic in sign** — $0.837$, $0.515$, $1.111$ — so 342's "over-predicts by $2.8$ at long runs" does not reproduce as a stable effect; **section 344, written concurrently, reaches the same verdict from the other side** (a median statistic against a mean-scaled null, heavy-tailed in $\beta$), and my erratic sign is what a heavy tail looks like in few samples. *Scope:* I measured fixed windows of raw $\psi$; 342 measured $B$ over real passages with the argmin subtraction. Mine tests the mathematical claim, not 342's statistic.

The four do price four different axes — blind-versus-true at one $Y$ (284), averaging over $Y$ (324), statistics of $k$ (324), within-$Y$ $x$-adjacency (339/342) — so the headline is not one constant counted four times.

**(b) But "each is a constant" is wrong on two of the four.** The $8\,\%$ sign-bias item is a **null** — no computable statistic of $k$ was found, which is an absence and not a factor — and 284's triangle inequality is an exact **identification** of the deficit's mechanism, also not a factor. Two of four are constants ($1.10$; $1.41$). The conclusion survives, because a null and an identification each close their degree of freedom, but the sentence should read *closed, two of them by a constant*.

### Amendments applied

- **340 Owed (b)**, replaced by the closed form above with its held-out check.
- **339 item 7**, given a dated banner: superseded by 342's $1.41$, the two figures identified as one effect, and the "each is a constant" phrasing corrected.

### Clauses

**O1, O2, O4, O6, O8, O9 upheld as registered.** **O3 wrong in 340's favour** — I expected a wording defect and found the stronger statement true. **O5 half right**: the diagnosis of 340's error confirmed to three digits, my own "exactly $1/4$" refuted by my own falsifier ($|0.2467-0.25|=0.0033>0.002$). **O7 wrong**: I expected $\sqrt2$ to be inconsistent with 342's own $2.8$; my falsifier is met and $\sqrt2$ is about right. Three of nine wrong, and the pattern in two of them is **mine and the project's shared one** — O5 asserted a mean ($1/4$) from the shape of $\lVert\gamma\rVert$ without integrating against the actual measure, which is the exact fault logged in 338's P8, 340's P1 and P6, and nine of the main session's briefs. Having been briefed to look for it, I committed it.

**Disclosed breach.** My registered held-out $Y=3\,331\,667\,999\,977$ was **not** held out for O5 and O7: I put it in the same scripts as the training scales and read the rows together. `heldout.py`'s fresh $Y=999\,999\,999\,989\,989$ is a genuine hold-out for O5 and O6 only; O7's verdict stands on four training scales.

**Owed.** The $\zeta(-\tfrac12)$ constant is the limit of $\sum\lVert\gamma\rVert/\sqrt Y$; that $K_1/\sum\lVert\gamma\rVert\to1$ is measured ($1.0906$, $1.0481$) and not proved, so $K_1/\sqrt Y\to0.2467$ inherits that gap. Score **47**, unmoved — a referee pass: one constant corrected, one phrase corrected, five propositions standing.
