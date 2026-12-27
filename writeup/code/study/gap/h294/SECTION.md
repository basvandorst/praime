
## 339. The $(k,j)$ pair structure of the narrow-passage sum, the last elementary degree of freedom: **it is real, it is a nearest-neighbour anticorrelation of range exactly one, and it is worth a constant factor $1.26$ — not a power** (h294, registered before any run, verdict hashed before the held-out $10^{12}$ run; [`../gap/h294/NOTE.md`](../gap/h294/NOTE.md), six scripts, five json)

Sections 324 and 328 independently identified the pair structure of the narrow passages as the only place a method for point 48 could still live: 324 showed the coefficients carry a factor $2350$ that no statistic of $k$ reaches, and 328 put the measured saving across $k$ at $Y^{0.093}$ with no technique that reaches it. Neither looked at **pairs**. This section does, as five relations registered in advance, and the answer is that the structure exists, is elementary, and is priced.

**Design, stated because section 334 requires it.** One block, $x\in(X,2X]$ with $X=\lfloor\sqrt Y\rfloor$: a tiling that **begins at the first piece of the band**, not a sample across it. Section 334's lesson cuts both ways here — an endpoint-dominated batch can manufacture a correlation and a scattered sample can hide one — so the first eighth of the block is reported separately from the rest throughout, never pooled. **Machinery first:** `../h280/passlib.py` reproduces **all eight** of h180's figures at $Y=10^{10}$ ($961$ passages, $956$ narrow, $C_{\rm tilt} = -91.0957$, narrow net $-17.4197$, $\sum|B| = 636.5298$, rms $1.0389$, resolved net $-73.676$, resolved $\sum|B| = 150.3061$); two were required (P1).

**1. Four of the five registered relations are null or untestable.** Null: permute the $(|B|,\mathrm{sign})$ labels within each $k$, which preserves every $k$'s multiset of $|B|$ **and** its sign rate exactly and destroys the $(k,j)$ pairing; $400$ shuffles; $z$ against that.

| relation | pooled $\rho_s$ | verdict |
|---|---|---|
| R2 equal $k$, $\lvert j-j'\rvert = 1$ | $-0.0077$ | **P2 fails**: null, $1$ of $24$ with $\lvert z\rvert>3$ (range $[-3.05,1.26]$) |
| R1 $\lvert k-k'\rvert = 1$, all $j$ | $-0.00005$ | **P4 untestable**: see below |
| R4 $\lvert j/k - j'/k'\rvert \le 1/2K_0$ | $-0.0112$ | null, $0$ of $24$ with $\lvert z\rvert>3$ (range $[-2.72,0.20]$) |
| R5 $\lVert c_0-c_0'\rVert \le 0.02$ | $-0.0005$ | **P5 fails**: null, $0$ of $24$ with $\lvert z\rvert>3$ (range $[-2.55,2.15]$) |
| R3 Farey, $\lvert kj'-k'j\rvert = 1$ | $-0.072$, $-0.084$, $-0.098$ | **P3 fails**: structure, at $28$ of $28$ $Y$ |

**P4 is untestable by a defect in my own design, and the defect is informative.** R1's statistic is $\sum_{\rm pairs} s\,s' = \sum_k(\sum_{j\ \rm at\ k}s)(\sum_{j'\ \rm at\ k+1}s')$, a product of per-$k$ sign sums — which the within-$k$ permutation preserves **exactly**. The null has zero variance and $z$ is undefined. That is not a near-miss: it says R1 contains nothing beyond the per-$k$ marginals that sections 324 and 328 had already nulled, so the only honest reading is that the registered null and the registered relation were the same object.

**P5's failure is a reasoning error of mine, not a surprise in the data.** I registered that close Voronoi phase would correlate "by construction", since $B = \sum_m\frac{-1}{2\pi im}e(mc_0)G_m$. But $G_m$ is a *real Dirichlet kernel* whose size varies by orders of magnitude between passages, so proximity in $c_0$ constrains the phase and says nothing about the amplitude. The registered reason was wrong; the measurement is a clean null.

**2. R3 is a $90\,\%$ shadow of $x$-adjacency.** The one relation with structure is not an arithmetic relation on this set. At all $28$ $Y$: **$87.3$–$90.8\,\%$ of Farey-neighbour pairs are adjacent in $x$, and $100.0\,\%$ share the same $n$.** Split at $10^{10}$: $\rho_s(x\text{-adjacent}) = -0.050$ to $-0.116$, while $\rho_s(x\text{-far})$ over $163$–$176$ pairs scatters in sign, $-0.097$ to $+0.166$. The structure is entirely in the $x$-adjacent part, so the **post-hoc** relation R6, *consecutive passages in $x$*, is the right object — and it is stronger than R3 at every one of the $28$ $Y$:

| | $10^9$ (12 random $Y$) | $10^{10}$ (12 random $Y$) | $10^{12}$ (4 random $Y$, **held out**) |
|---|---|---|---|
| R6 $\rho_s$, pooled | $-0.1239$ | $-0.1628$ | $-0.1865$ |
| R6 $z$ range | $[-4.12,\ +0.28]$, $11/12$ negative | $[-6.25,\ -3.98]$, $12/12$ | $[-13.50,\ -11.70]$, $4/4$ |
| R6 pairs | $5406$ | $11\,804$ | $18\,338$ |
| R3 $\rho_s$, pooled | $-0.0724$ | $-0.0844$ | $-0.0979$ |
| $1+\rho\nu$ (R6, $\nu=2$) | $0.7527$ | $0.6747$ | $\mathbf{0.6271}$ |

Sign test on R3 alone: negative at $28$ of $28$, $p = 2^{-28} = 3.7\cdot10^{-9}$.

**3. The range is exactly one.** Lags $2,3,5,10$ in $x$ are noise at every $Y$ at every scale — pooled at $10^{12}$: $-0.0025$, $+0.0064$, $-0.0109$, $+0.0034$, against a nearest-neighbour $-0.1865$ on the same data. Whatever couples two consecutive passages does not reach the third.

**4. The endpoint inflates it and does not create it (section 334's test, run both ways).** R3 in the first eighth of the block against the rest: median $\rho_s = -0.1538$ against $-0.0720$ at $10^9$, $-0.1063$ against $-0.0858$ at $10^{10}$, and $-0.1197$ against $-0.0978$ at $10^{12}$. The first piece is about $1.2$ to $2.1$ times as correlated — exactly section 334's warning — but the effect **survives outside it**, negative at $10/12$, $12/12$ and $4/4$ in the "rest" column. So this is not section 334's phenomenon, and had I sampled across the band instead I would have measured a weaker version of the same thing rather than nothing.

**5. The price, pooled and not from the best draw.** With $N$ passages, per-passage variance $\sigma^2$ and pair correlation $\rho$ over a neighbourhood of size $\nu$,
$$\operatorname{Var}\Bigl(\sum B\Bigr) \;=\; N\sigma^2\,(1+\rho\nu), \qquad \Bigl|\sum B\Bigr| \;\approx\; \sqrt{1+\rho\nu}\;\sigma\sqrt N .$$
Measured $1+\rho\nu = 0.753,\ 0.675,\ 0.627$, so the amplitude factor is $0.868,\ 0.821,\ 0.792$: **the pair structure buys a constant $1.15$ to $1.26$.** A power saving needs $1+\rho\nu = Y^{-2\delta}\to0$, i.e. $\rho\to-1/\nu = -0.500$. We measure $-0.187$ after three decades, and getting to $-0.500$ needs a further $0.314$, **five times the total movement of three decades** — while the movement per decade is *falling*, $-0.0389$ then $-0.0118$. Two separate reasons it cannot be read as a power: the drift decelerates, and $1+\rho\nu\ge0$ identically, so no such drift can continue. A three-point fit $\rho = \rho_\infty + cY^{-a}$ gives $\rho_\infty = -0.19$, $a = 0.37$ — but that is three parameters on three points, an interpolation with zero degrees of freedom, and is quoted only to say that the data are consistent with a constant and give no support whatever for $\rho\to-1/2$. **P6 holds; the registered falsifier $\lvert1+\rho\nu\rvert<0.5$ was not met at any scale.**

**6. Null and detection floor, both quantified.** Injection: imposing sign anti-agreement along the Farey graph with probability $p$ gives $\rho_s = -0.052,\ -0.080,\ -0.108,\ -0.136,\ -0.170$ and mean $z = -2.20,\ -3.29,\ -4.57,\ -5.71,\ -7.16$ at $p = 0.05,\ 0.10,\ 0.15,\ 0.20,\ 0.30$. The smallest $p$ detected at $\lvert z\rvert>3$ on the mean is $p\approx0.10$; the observed $\rho_s$ corresponds to $p\approx0.10$–$0.12$. Separately, the shuffle null's own sd matches the analytic $1/\sqrt{n_{\rm pairs}}$ to $1.3\,\%$ ($0.0475$ against $0.0469$ at $N = 456$), so the null is the right null — the check section 337 had to make after the fact.

**7. What it means for point 48.** Point 48's deficit is now localised four ways and closed in all four: a coefficient-blind estimate at one $Y$ is exactly the triangle inequality (§284 Prop. 1), averaging in $Y$ buys $1.10$ (§324), no computable statistic of $k$ reaches a sign bias above $8\,\%$ (§324), and the pair structure of the passages buys $1.26$ (here). **Every elementary degree of freedom in the narrow-passage sum is now priced, and each is a constant.** What remains is Hypothesis K, unchanged and unreachable by anything known. Score **47**, unmoved: this is a closing, not an advance.

### Validation

`validate.py` recomputes the headline numbers from scratch in plain Python integers and floats, with no `numpy` and no reuse of the measurement scripts, at $Y = 1\,112\,743\,072$: R6 $\rho_s = -0.195604$ over $455$ pairs and R3 $\rho_s = -0.126866$ over $804$ pairs with the exact integer test $\lvert kj'-k'j\rvert = 1$, both agreeing to every printed digit, $x$-adjacent fraction $0.9067$, and $0$ passages with $B = 0$ (so the sign statistic is well defined). **An unplanned cross-check:** the *magnitude-weighted* adjacent pair sum at that $Y$ removes $38.2\,\%$ of $\sum B^2$, against $39.1\,\%$ from the signs alone — the sign-based price is the price on $B$ itself, which the derivation above assumes and had not checked.

### Clauses

**P1 holds** (eight of eight figures). **P2 fails** ($\rho_s = -0.0077$ against band $[0.05,0.40]$). **P3 fails** (structure where I registered none). **P4 untestable as registered** (null-invariant statistic). **P5 fails** ($\rho_s = -0.0005$ against $\ge0.10$). **P6 holds** at all three scales. **P7 holds** ($p = 0.20$ at $z = -5.71$). Held out: **H1-H5 hold**, **H6 holds at $3$ of $4$**. Three of eight main clauses failed, and in each case the fault was the same: I registered a *band* where my own stated reasoning already implied a *null* (P2), or where the reasoning was wrong (P5), or I registered the absence of the only effect present (P3). The one relation I did not register — consecutive in $x$ — is the one that carries everything.

**Owed.** No mechanism for the nearest-neighbour anticorrelation: a passage and its successor partition adjacent $x$-ranges and the obvious guess is that $\psi$-mass pushed out of one lands in the other, but that is untested, and until it is tested the range-one result is a measurement. The exponent $a = 0.37$ in the drift fit is an interpolation on three points and must not be cited. The $x$-far part of R3 ($\approx10\,\%$ of its pairs, $72$–$176$ per $Y$) is consistent with zero but too small to bound: a genuinely arithmetic Farey effect of size $\lvert\rho\rvert\le0.08$ would not have been seen there. R2's null is at a *fixed* $k$ only; pairs at equal $j$ and different $k$ were covered by R4 and not separately. Nothing here bears on $\Delta$ or on $\lvert F\rvert$, which live in a different sum.
