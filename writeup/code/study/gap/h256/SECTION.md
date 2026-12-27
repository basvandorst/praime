## 299. Idea 32 (thin-strip enumeration with Lenstra's test): **disproved — and the idea's own killer understates the damage by a further $Y^{1/6}$; the failure is entirely in the oracle's reach, not the tree and not the output size** (h256, registered 12:38:41 UTC, verdict hashed before the held-out $10^{13}$ run; [`../gap/h256/NOTE.md`](../gap/h256/NOTE.md), `strip.py`, `ctrl.py`, four json)

**The object.** The shell is the lattice points of $\{Y<xy\le Y+h\}$ over the band $z<x\le A$, $z=Y^{1/3}$, $A=\lfloor\sqrt Y\rfloor$. Every test below is the exact integer predicate
$$x \text{ carries a strip point}\iff x-(Y\bmod x)\le h .$$

**1. The trapezoid's reach, derived before measuring.** Over a range of length $L$ the chord of $y=Y/x$ deviates from the curve by the sagitta $L^2|f''|/8=L^2Y/(4x^3)$; the strip's vertical extent is $h/x$. Equating,
$$L^{\ast}(x)=2x\sqrt{h/Y},\qquad \frac{L^{\ast}}{\ell_1}=2\sqrt{h/x},\qquad L^{\ast}(\sqrt Y)=2\sqrt h .$$
Measured reach (largest $L$ with exact-rational sagitta $\le h/x$, binary search): $0.86$–$1.00$ times $L^{\ast}$ over all 14 $(Y,h,x)$ points, and $L^{\ast}/\ell_1$ agrees with $2\sqrt{h/x}$ **to four or five decimals at every point** ($0.03368$ vs $0.03368$ at $10^{13}$). So the certifiable range is *shorter* than a Farey cell by $2\sqrt{h/x}$ — idea 32 asserts the crossing is *at* the cell; it is below it, by a factor $\asymp\sqrt{h/x}$, which is $0.034$ at the top of the band at $10^{13}$.

**2. Hence $Y^{1/2}$, not $Y^{1/3}$.** Integrating, the recursion bottoms out at
$$N_{\rm nodes}=\int_z^A\frac{dx}{L^{\ast}(x)}=\frac{\sqrt Y\,\ln Y}{12\sqrt h}.$$

| $Y$ | $10^8$ | $10^{10}$ | $10^{12}$ | $10^{13}$ (held out) |
|---|---|---|---|---|
| trapezoid nodes, $h=\lceil\ln^2Y\rceil$ | 940 | 9557 | 90949 | 277344 |
| predicted | 833 | 8327 | 83305 | 263379 |
| ratio | 1.129 | 1.148 | 1.092 | **1.053** |
| nodes$/Y^{1/3}$ | 2.03 | 4.44 | 9.09 | **12.87** |

Local exponents $0.5036,\ 0.4892,\ 0.4842$; pooled $10^8\to10^{13}$: $\mathbf{0.4940}$. At **fixed** $h=100$, where no $h$-growth can be blamed: nodes $1810\to20585\to217387$, pooled exponent $\mathbf{0.5199}$. **The idea's stated killer ("visits $Y^{1/3}$ nodes") is too kind to itself by a further power $Y^{1/6}/\ln Y$.**

**3. Below $x=\sqrt Y/(2\sqrt h)$ the test certifies nothing at all** ($L^{\ast}<1$), so the method degenerates to column-by-column scanning there. That threshold enters the band exactly when $\ln^2Y=Y^{1/3}/4$, i.e. at $Y\approx10^{10}$: $x_{\rm deg}=271$ against $z=464$ at $10^8$ (absent), $2170$ against $2154$ at $10^{10}$ (entering), $18089$ against $10^4$ at $10^{12}$ ($0.8\,\%$ of the band), $52793$ against $21544$ at $10^{13}$ ($1.0\,\%$). **This is why the idea looks plausible at $10^8$**, where the trapezoid happens to reach about one cell and the node count $940$ sits on top of the cell count $\approx2Y^{1/3}=928$.

**4. The architecture is sound; only the oracle fails.** With an *exact* emptiness oracle the dyadic recursion visits $O(\#S\log(A-z))$ nodes: measured $\#S\log_2(A-z)$ multiples $0.511,\ 0.636,\ 0.729,\ 0.788$ at $h=\ln^2Y$ and $0.746,\ 0.905,\ 1.011$ at fixed $h$ — bounded, against the trapezoid tree's factor-$120$ growth over the same four decades. And the **output size is not the obstruction**: $\#S=h\ln(A/z)$, measured ratio $0.870$–$1.037$, which at $h\asymp\ln^2Y$ is $O(\log^3Y)$, far *below* $Y^{1/3}$. The shell is cheap to hold and expensive to **find** — precisely Theorem W's reading (section 141), now with the cost of one concrete attempt to pay the finding.

**5. Lenstra is the wrong algorithm class, for two independent reasons.** (i) It decides **feasibility in a convex body**, and the strip is **not** convex — $\{xy\le N\}$ is non-convex in the positive quadrant ($(1,N)$ and $(N,1)$ lie in it, their midpoint does not), while $\{xy\ge N\}$ *is* convex. The legitimate route is therefore the difference of two convex counts,
$$\#\{Y<xy\le Y+h\}=\#\{xy\ge Y+1\}-\#\{xy\ge Y+h+1\}\quad\text{over a box,}$$
verified exactly, **0 failures of 60 boxes** at $Y=10^6,10^8$ — so the "sandwiched between two convex curves" claim is true in this sharper form, but it demands **counting** (Barvinok) rather than feasibility, since emptiness of $A\setminus B$ is not a convex feasibility question. (ii) Both tools need **polyhedra**, and polygonalising the hyperbola reintroduces exactly the sagitta of item 1. The Stern–Brocot recursion is thus not optional, and item 2 prices it.

**6. ND3 does not apply, and idea 32 fails anyway.** Section 293's unconditional $2\sqrt2\,Y^{1/4}$ charges $\ge1$ per harmonic and $\ge1$ per unresolved point (the model of section 286, Prop 3). Idea 32 uses **no harmonics and rounds no approximation to $Y/x$**, so that charge is not in force: it is one of the few routes that escapes ND3 — and it is killed by a purely geometric defect instead.

**Clauses: three held (P3, P5, P6), four failed, and every failure is a registration error of mine, two of them running *against* my own verdict.** P2's threshold "$L^{\ast}/\ell_1<0.20$" fails at 5 of 8 points ($0.369$, $0.927$, $0.461$, $0.220$) although the *formula* $2\sqrt{h/x}$ is exact everywhere — the trapezoid reaches **further** than I registered, which favours idea 32. P4's "exponent below $0.10$" fails ($0.218$ at $h=\ln^2Y$, $0.135$ at fixed $h$) — the perfect-oracle tree grows faster than I registered, which tells against the "architecture is sound" half of the verdict; the invariant test (item 4's bounded ratio) is what carries it, and the fitted power is the polylog factors reading as a small exponent over four decades. P1 fails at exactly one of 14 points, by $0.001$ ($0.749$ against $[0.75,1.35]$, at $10^8$, $h_{\rm nd}$, $x=Y^{0.40}$). P7's second clause fails as written ($2.63$ against a factor $2$) because I dropped the $\ln Y/12$ from my own derived node count when registering it; in the corrected form $Y^{1/6}\ln Y/(12\sqrt h)$ it holds to $5\,\%$ at the held-out scale ($12.22$ against $12.87$).

**Owed.** The node count is a count of the leaves the trapezoid can certify, computed by an exact step-walk, not a simulation of a Stern–Brocot traversal; a genuine Stern–Brocot implementation could differ by a constant. And item 4's oracle is exact *by construction* (a range query on the pre-computed shell), so it prices the tree, never the oracle.

**What would be needed:** a certificate of emptiness valid across many cells at once — idea 33, which this idea itself points to.

Files: [`../gap/h256/`](../gap/h256/) (`strip.py`, `ctrl.py`, `main_1e8.json`, `main_big.json`, `ctrl.json`, `heldout.json`, `fits.txt`, `PREDICTION.txt`, `VERDICT_BEFORE_HELDOUT.txt`, `REGISTERED.sha256`).
