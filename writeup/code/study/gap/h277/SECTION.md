## 321. The three non-enumerative routes to $\Delta$ (the openings section 318 left): **all three fail, but route 1's margin is a factor $\sqrt\ell$, not $\ell\log D$ — the frequency count is $\Theta(\ell)$, it is set by the closest approach to a window edge, and at a divisor-aligned cut point the completion does not converge at all** (h277, registered $17{:}0x$ UTC 27 Dec, verdict hashed before the held-out run; [`../gap/h277/NOTE.md`](../gap/h277/NOTE.md), `core.py`, `fourier.py`, `run1.py`, `dmin.py`, `edge.py`, `route23.py`, `heldout.py`, `anal.py`, four json)

Section 318 closed the sub-piece route to $\Delta$ and named three it had not priced: *"Gauss-sum completion, lattice methods on the short-interval congruence, and the $\varepsilon$-accurate theta engine with exact correction are each unpriced here, and the first two are the natural next targets."* This section prices all three. **None gives an exact $\Delta$ below $\Theta(|S|)$ and none yields a lower bound, so the hatch of sections 286/293 stays open exactly where section 318 left it.** Object and notation from sections 316/318, not rederived. Every $\Delta$, count, residue and divisibility test is in exact integers; the modular reduction $h\,r_t\bmod D$ is exact `int64` at every piece measured.

### 1. The completion identity (exact, validated independently)

With $f=\mathbf 1_{[D-W,D-1]}-\mathbf 1_{[0,W]}$,
$$\Delta=\sum_{|h|<D/2}c_hT(h),\qquad T(h)=\sum_{t<\ell}e\!\left(\frac{h\,r_t}{D}\right),\qquad
Dc_h=2i\,S_W(h)-1,$$
$$S_W(h)=\sum_{s=1}^{W}\sin\frac{2\pi hs}{D}=\frac{\sin(\pi hW/D)\,\sin(\pi h(W+1)/D)}{\sin(\pi h/D)},\qquad c_0=-\frac1D .$$
Validated by **full Fourier inversion on toy moduli, 0 failures of 4** — a test independent of the arithmetic of the object. The $h=0$ term is exactly $-\ell/D$, **reproducing section 318 item 6's window asymmetry** from the dual side.

$H^{\ast}$ is the **stable** threshold: the least $H$ with $|\Delta_{H'}-\Delta|<\tfrac12$ for *every* $H'\le H_{\mathrm{cap}}=40000$. Stable and not first-crossing, because a first-crossing statistic rewards luck — the registration error that broke h262's P2 and h267's P3(b) earlier today.

### 2. Route 1: the frequency count is $\Theta(\ell)$, and my registered logarithm does not exist

| scale | $n$ | median $H^{\ast}/\ell$ | median $H^{\ast}/(\ell\ln D)$ | median $H^{\ast}/|S|$ |
|---|---|---|---|---|
| $10^{8}$ | 13 | $0.76$ | $0.034$ | — |
| $10^{9}$ | 14 | $1.26$ | $0.050$ | — |
| random $Y=200\,926\,651$ | 14 | $0.65$ | $0.029$ | — |
| pooled | 41 | $\mathbf{0.886}$ | $\mathbf{0.0368}$ | $\mathbf{13.25}$ |
| held out, $Y=17\,173\,481\,041$ | 14 | $\mathbf{1.380}$ | $\mathbf{0.0507}$ | $\mathbf{19.00}$ |

Pooled OLS slope of $\log H^{\ast}$ on $\log\ell$ is $\mathbf{1.2667\pm0.3013}$ — $1.0$ inside one standard error, while the within-scale fits scatter $0.40$–$2.01$, so the exponent is *consistent with linear and not pinned*. **This is section 286 item 4's linear harmonic law appearing one level down**: repairing a piece needs harmonics linear in the piece, exactly as the piece's own sum does, and section 317 has just fixed the right reading of that law as "linear, exponent $1$".

**Mechanism (not registered, found during the run).** $H^{\ast}$ is governed by the closest approach $d_{\min}$ of $r_t$ to a window edge, not by $\ell$:
$$\mathrm{corr}(\log H^{\ast},\ \log\tfrac{D}{\pi d_{\min}})=\mathbf{0.9106}\ \ (\text{held out }0.9501)
\quad\text{against}\quad \mathrm{corr}(\log H^{\ast},\log\ell)=0.5584,$$
with median $H^{\ast}\big/\frac{D}{\pi d_{\min}}=0.3936$ and $d_{\min}\approx0.149\,D/\ell$. The second fact is *why* the first gives a linear law. The $\ln D$ factor I registered is spurious: the per-point Gibbs errors **cancel** across $t$ instead of adding.

**Cost.** Read generously — one exact frequency in $O(1)$ — route 1 *ties* enumeration at $\Theta(\ell)$. Read honestly, $T(h)$ is an incomplete quadratic Gauss sum costing $\ell$ exactly or polylog $\varepsilon$-accurately (Hiary), so the total is $\ell\cdot\mathrm{polylog}$ or $\ell^{2}$. Either way $\ge\ell\gg|S|=\Theta(\sqrt\ell)$, median $H^{\ast}/|S|=13.25$ and $19.00$ held out. **So the route fails — but by $\sqrt\ell$, not by the $\ell\log D$ I registered, and the margin is thinner than the project's case has been assuming.**

### 3. Route 1's exact failure mode: $x_0\mid Y$

When $x_0\mid Y$ we have $r_0=Yx_0^2\bmod x_0^3=0$ exactly, which sits at the **wrap**, where $f$ jumps by $2$ (from $+1$ at $D-1$ to $-1$ at $0$). The truncated series converges to the jump's midpoint, so
$$|\Delta_H-\Delta|\longrightarrow 1,$$
and **no finite frequency count returns $\Delta$ exactly**: measured $0.9864,\ 0.9939,\ 0.9979$ at $H=10^{3},10^{4},4\cdot10^{4}$ for $Y=10^{8}$, $x_0=3200$. Census over random $Y$: **0 edge hits in 720 pieces**, so this is not generic — it is precisely the **adversarial divisor-aligned cut point** of sections 286 item 3, 312 and 317, now reached from a third direction. Repairing it requires the boundary points to be *located*, which is section 288's problem ($\Theta(\sqrt\ell)$ even with a free locator). **Route 1 therefore collapses into route 3's circularity at exactly the pieces that matter**, and by section 317's lesson it is the worst piece, not the median, that a correct algorithm must pay for.

### 4. Route 2: dead twice over, and rank-deficient

- **The range was never the obstruction** (registered as P6 because I expected the idea's natural reading to be wrong here): median $\ell/\sqrt D=2.383\cdot10^{-4}$, max $7.275\cdot10^{-4}$, against the CHG root bound $D^{1/d}=x_0^{3/2}$ at $d=2$.
- **The target count is**: the window holds $W+1$ residues with $(W+1)/\ell$ median $4.24\cdot10^{7}$, min $1.89\cdot10^{6}$ (held out, min $8.82\cdot10^{7}$). A root-finder answers one target; the window needs $W+1$ of them.
- **Roots per target are not $O(1)$** — exact enumeration over *all* $t\bmod D$ gives maximum multiplicity $\mathbf{480,\ 1000,\ 572}$ at $x_0=60,100,143$, with only $3.2\,\%$, $7.8\,\%$, $21.3\,\%$ of residues hit at all: $t\mapsto r_t\bmod x_0^3$ is massively non-injective, and $1000=\sqrt D$ at $x_0=100$. This failed clause makes route 2 *worse* than registered.
- **The two-variable form is rank $1$.** $F(t,v)=Y(x_0^2-x_0t+t^2)-vx_0^3$ has Hessian $\begin{pmatrix}2Y&0\\0&0\end{pmatrix}$, **determinant identically $0$** — there is no $v^2$ term, so the interval version is not an indefinite binary form and no two-dimensional method acts on it. This is the same degeneracy that killed idea 9 (section 278, Hessian identically $0$) and idea 10 (section 279, "the idea's error is the word *ternary*"), reached from a third side.

### 5. Route 3: accuracy is free and the count is everything

The boundary-correction set is **empty in 24 of 24 pieces** at $\varepsilon=2^{-20}$ (maximum count $0$), so the composite "$\varepsilon$-accurate engine plus exact correction of the near-boundary points" is not expensive but **vacuous**: at any useful $\varepsilon$ there is nothing to correct, and identifying the set at all requires evaluating $r_t$ for each $t$ — enumeration — or a near-divisor locator, which section 288 prices at $\Theta(\sqrt\ell)$ even when free.

The accuracy ledger is the finding. $\sum_{|h|\le H^{\ast}}|c_h|$ has median $\mathbf{1.92}$, maximum $4.25$ (held out $2.0174$), so $\varepsilon<1/(2\sum|c_h|)=0.118$ suffices for the whole completion — $O(1)$ bits, not $O(\log)$. **So inexactness was never the binding constraint**: section 286's load-bearing distinction ($\varepsilon$-accurate, not exact — cleared at the source in section 313) is real as a statement about what Hiary proves, but the quantity that actually blocks the route is the harmonic *count*. That is a sharpening of section 286, not a contradiction of it.

### 6. Consequence for the barrier case

Unchanged in direction, thinner in margin. Bulk repair above the balance point is the computation of $\Delta$ (section 316); the only exact linearisation costs $8\sqrt Y/x_0$ times enumeration (section 318); Fourier completion needs $\Theta(\ell)$ frequencies and fails outright at divisor-aligned cut points; lattice methods face $D/M$ targets and a rank-$1$ form; and the $\varepsilon$-accurate engine is circular. **No lower bound is proved and none is claimed.** What the three routes share is that each reduces to locating the elements of $S$, which is the near-divisor problem — so the hatch is open at the same single point as before, now with three more failed attempts priced against it.

### Clauses

**Failed: P1 (one piece), P3, P4, P8.**

- **P1**, partially: the $x_0\mid Y$ piece never converges (final error $0.998\ge\tfrac12$). Every other piece converges, and the mechanism (item 3) is a better result than the clause was.
- **P3** outright: median $H^{\ast}/(\ell\ln D)=0.0368$ against the registered band $[0.3,4.0]$ — out by a factor $\approx25\approx\ln D$, because the registered logarithm does not exist.
- **P4**, the headline clause, outright: median $H^{\ast}/\ell=\mathbf{0.886}$ against registered $\ge10$, and $H^{\ast}/\ell\ge1$ for $\mathbf{0.488}$ of pieces against registered $\ge0.90$.
- **P8** outright, in the harsher direction (item 4).

**Held:** P2 (weakly — $1.0$ within one SE, exponent not pinned), P5, P6, P7, P9, P10. **Held out, all six registered clauses hold**: $H^{\ast}/\ell=1.3798\in[0.4,2.0]$; $H^{\ast}/(\ell\ln D)=0.0507<0.1$, so P3's failure reproduces; $\mathrm{corr}=0.9501>0.7$; $\sum|c_h|=2.0174<5$; $(W+1)/\ell=8.818\cdot10^{7}\ge10^{4}$; $0$ edge hits.

**Owed.** $H^{\ast}$ was measured over $\ell\in[12,120]$ only (the measurement costs $H_{\mathrm{cap}}\cdot\ell$ per piece), so the largest band pieces, $\ell\asymp Y^{1/3}$, are extrapolated and not measured. The $d_{\min}$ law is an empirical correlation with a Gibbs derivation behind it, not a theorem with an error term. The partial sums are `float64` with accumulated rounding error $\le3\cdot10^{-8}$, four orders below the $\tfrac12$ threshold, but they are not exact arithmetic. And these three routes do not exhaust the non-enumerative methods.
