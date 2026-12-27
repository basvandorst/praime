## 300. Idea 33 (batch Kronecker decisions over the Farey family): **disproved — the emptiness premise is true and the output really is polylog, but a certificate's reach is at most one cell, so the tree has no internal nodes; degree $2$ buys exactly $Y^{1/12}$ of batching and lands on section 293's floor** (h257, registered $12{:}4x$ UTC, verdict hashed before the held-out $10^{14}$ run; [`../gap/h257/NOTE.md`](../gap/h257/NOTE.md), `mine.py`, `diag.py`, `rand.py`, `rcert.py`, `cert2.py`, five json)

**The object.** Band $z<x\le A$, $z=\lceil Y^{1/3}\rceil$, $A=\lfloor\sqrt Y\rfloor$, $h=\lceil\ln Y\rceil$. Exact integer predicate for a shell column, as in section 299: $x$ carries a shell point iff the least multiple of $x$ above $Y$ lies in $(Y,Y+h]$, i.e. $s=(-Y)\bmod x$ satisfies $(s \text{ if } s>0 \text{ else } x)\le h$; equivalently $\alpha_x\ge 1-h/x$. Farey cell $\ell(x)=\lfloor\gamma^{-1/2}\rfloor=\lfloor\sqrt{x^3/Y}\rfloor$, the longest range on which the tangent model of $Y/x$ holds to within one period ($\gamma\ell^2=1$ by construction). The tangent's fractional part is exact in integers: $\{L(t)\}=\bigl(Y(x_0-t)\bmod x_0^2\bigr)/x_0^2$.

**1. Idea 33's premise is right, and this is the one place output size does not bind.** Measured over the whole band:

| $Y$ | $10^8$ | $10^{10}$ | $10^{12}$ | $10^{14}$ (held out) |
|---|---|---|---|---|
| cells | 859 | 4283 | 20814 | 99558 |
| $2Y^{1/3}$ | 928 | 4308 | 20000 | 92832 |
| shell points, $h=\lceil\ln Y\rceil$ | 39 | 70 | 101 | 178 |
| non-empty cells | 39 | 69 | 101 | 178 |
| non-empty fraction of cells | $0.0454$ | $0.0161$ | $0.0049$ | $\mathbf{0.0018}$ |
| max shell points in one cell | 1 | 2 | 1 | 1 |

The $39$ at $10^8$ reproduces Theorem W's own numeric (section 141: 39 shell pieces at $Y=10^8$, $h=18$). **Nearly all cells are empty and the emptiness deepens with $Y$**; the output — the non-empty cells — is the shell count itself, $\asymp h\ln(A/z)=h\ln Y/6$, i.e. polylog. So the output-size floors of sections 286, 288 and 293 genuinely do **not** bind here, exactly as idea 33 hoped: this is the one surviving place where a polylog-shaped algorithm is not excluded before it starts.

**2. The certificate is sound and its reach is at most one cell.** A single-tangent certificate declares a block of $B$ consecutive cells empty when the arithmetic progression $\{L(t)\}$ avoids $[1-\delta-E,1)\cup[0,E)$, $\delta=h/x_0$, $E=YT^2/\bigl(x_0^2(x_0+T)\bigr)$ the exact model error over the block — one-sided, hence sound. Certified fraction of genuinely empty blocks:

| $B$ (cells) | 1 | 2 | 3 | 4 | 8 |
|---|---|---|---|---|---|
| $10^{8}$ | $0.0463$ | $\mathbf{0}$ | $\mathbf{0}$ | $\mathbf{0}$ | $\mathbf{0}$ |
| $10^{10}$ | $0.0456$ | $\mathbf{0}$ | $\mathbf{0}$ | $\mathbf{0}$ | $\mathbf{0}$ |
| $10^{12}$ | $0.0459$ | $\mathbf{0}$ | $\mathbf{0}$ | $\mathbf{0}$ | $\mathbf{0}$ |
| $10^{14}$ (held out) | $0.0433$ | $\mathbf{0}$ | — | — | — |
| random $Y$ (6 per scale) | $0.0516/0.0472/0.0444$ | $\mathbf{0}$ | $\mathbf{0}$ | $\mathbf{0}$ | — |

**Exactly zero blocks of $B\ge2$ are ever certified** — $310\,032$ empty multi-cell blocks across round and random $Y$ and the held-out scale — and there are **no false positives in $\approx 650\,000$ blocks** of any $B$. The reason is definitional and is visible in the error: median $E=0.808$ and $0.837$ periods per single cell, and certification needs $E<1/2$ (certified fraction $0.357/0.451$ at $E<0.3$, $0.183/0.173$ at $E\in[0.3,0.5)$, and $0.0000$ at every $E\ge0.5$). A block of $B$ cells carries $E\approx B^2$ periods, so the widened target covers the circle. This is the Kronecker-test analogue of section 299's trapezoid reach $L^{\ast}/\ell_1=2\sqrt{h/x}<1$: there the chord's sagitta must fit the strip, here the tangent's error must fit half a period, and both give **reach $\le$ one cell**.

**3. The smoothness the idea rests on does not exist.** Idea 33 proposes to exploit that consecutive cells' "inhomogeneous terms vary smoothly". The cell-to-cell increment of the foot phase, $d=(\alpha_{\rm next}-\alpha_{\rm this})\bmod 1$, is **exactly uniform**: median distance to $0$ equal to $0.2526$, $0.2588$, $0.2499$, $0.2497$ against $0.25$ for uniform, and fraction below $0.05$ equal to $0.1002$, $0.0943$, $0.0998$, $0.0989$ against $0.10$. There is nothing to interpolate between neighbouring cells.

**4. Consequence, and the exact price of degree (post-hoc, run after the held-out scale, not registered).** With no internal node certifiable, the tree degenerates to its leaves and costs $\Theta(Y^{1/3})$ — the wall it was meant to break, against a polylog output. The obstruction is the model's *degree*, and that is now measured rather than inferred: a degree-$2$ certificate (error $E_2=YT^3/(x_0^3(x_0+T))$, fractional part $\bigl(Y(x_0^2-x_0t+t^2)\bmod x_0^3\bigr)/x_0^3$, also sound — $0$ false positives) certifies

| $B$ | 1 | 2 | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|---|
| $10^{8}$, $Y^{1/12}=4.6$ | $0.921$ | $0.680$ | $0.364$ | $\mathbf{0}$ | $0$ | $0$ |
| $10^{10}$, $Y^{1/12}=6.8$ | $0.955$ | $0.794$ | $0.499$ | $0.121$ | $\mathbf{0}$ | $0$ |

so the reach grows with $Y$ as the derived $Y^{1/12}$ predicts (last non-zero $B$ moves $4\to8$ as $Y^{1/12}$ moves $4.6\to6.8$). The derivation: at $x_0\asymp\sqrt Y$ a degree-$d$ piece has length $Y^{d/(2(d+1))}$, so it spans $Y^{d/(2(d+1))-1/4}$ Farey cells, which is $Y^{1/12}$ at $d=2$ — the same $Y^{1/12}$ by which section 288's degree-$2$ piece overshoots Coppersmith's range. **A degree-$2$ certificate would therefore bring the cell walk to $Y^{1/3}/Y^{1/12}=Y^{1/4}$, exactly the unconditional floor $2\sqrt2\,Y^{1/4}$ of section 293**, and reaching polylog needs $d\asymp\ln Y/\ln\ln Y$ — precisely hypothesis (H1)/(H2) of section 298. Idea 33 is thus not an independent route: it is the degree ladder again, seen from the emptiness side, and it answers section 299's closing question ("a certificate of emptiness valid across many cells at once") in the negative at degree $1$ and with an exact exponent at degree $2$. Its own stated killer — emptiness across cells is a statement about $Y$'s band divisors, which is what we are computing — is correct and is the root-level form of this; by section 293's ND1 the root decision is "does $Y$ have a near-divisor in $[z,A]$". **The one hatch left open:** the emptiness *decision* over a super-cell range is weaker than the exact degree-$2$ floor *sum*, so section 285's class-number hardness does not transfer to it; nothing here excludes a degree-$2$ emptiness oracle, and that is what would have to be proved impossible.

**Clauses: two failed.** **C1 failed** at $h=\lceil\ln Y\rceil$ ($0.669$, $0.760$, $0.783$ against a registered $[0.80,1.25]$), because Theorem W's $O(h)$ term is a $20$–$33\,\%$ effect at $\ln(A/z)=3.1$–$4.6$ and my interval ignored it; it held at $h=\lceil\ln^2Y\rceil$ ($0.869$, $0.929$, $0.921$) and at the held-out $10^{14}$ ($1.004$). **C3's first clause failed**: the tangent certificate reaches only $0.046$ of single cells, not the $>0.5$ I registered — the certificate is *weaker* than I allowed, and the clause carrying the verdict ($B\ge2$ gives exactly $0$) is the one that held, at four scales and on random $Y$. C2, C4 (soundness), C5, C6 (the parent/mediant test is the $B=2$ column, vacuous as predicted) and both held-out clauses of C7 held.

**Two findings retracted as artefacts of $Y=10^k$, by the random-$Y$ control.** (i) The apparent law $\#S=h(\ln(A/z)-1)$, which fits $10^8,10^{10},10^{12}$ almost exactly ($39.3/39$, $68.2/70$, $101.1/101$), **is not a law**: on $12$ random $Y$ per scale the ratio to $h\ln(A/z)$ is $1.042$, $1.291$, $1.029$, consistent with no shortfall, and the held-out $10^{14}$ gives $1.004$. $10^k$ is divisor-rich and its divisors are never shell columns. (ii) "Every certified cell has $\ell=1$", true at $Y=10^k$ (max $\ell$ among certified $=1$ at both scales checked), **is also an artefact**: on random $Y$ certified cells reach $\ell=50$, $20$, $471$. The correct statement is "at most one cell, never two". **Owed:** item 4's degree-$2$ reach is measured at two scales and derived, not proved; and no cost exponent is measured anywhere here — the $\Theta(Y^{1/3})$ of item 4 is the leaf count, which is a lower bound on the tree's cost only because no internal node certifies.

Files: [`../gap/h257/`](../gap/h257/) (`mine.py`, `diag.py`, `rand.py`, `rcert.py`, `cert2.py`, `main_8/10/12.json`, `heldout_14.json`, `rand.json`, `rcert.json`).
