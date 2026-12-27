## 293. Idea 26 (hardness equivalences for the near-divisor problem): **claim (a) is an identity, not a reduction, and it is toothless at every power; claim (b) is false as stated (the shell is tapered); but the balance it implies is an unconditional $2\sqrt2\,Y^{1/4}$ floor** (h250, registered $12{:}15{:}23$ UTC, verdict hashed before the held-out $10^{13}$ run; [`../gap/h250/NOTE.md`](../gap/h250/NOTE.md), `nd.py`, `band.py`, four json)

**The object.** $A=\lfloor\sqrt Y\rfloor$, $\mathrm{ND}(Y,M)=\{x\le A:\|Y/x\|<1/M\}$. With
$r=Y\bmod x$ every test below is in exact integers,
$\|Y/x\|<1/M \iff M\min(r,x-r)<x$.

**1. Theorem ND1 (collapse; proved, 210/210).** For $M\ge A$,
$$\mathrm{ND}(Y,M)=\{x\le A: x\mid Y\}\quad\text{exactly.}$$
*Proof.* $x\le A\le M$ gives $x/M\le1$, and an integer $\min(r,x-r)<1$ is $0$; $x-r\ge1$
since $r<x$, so $r=0$. $\square$ Hence at $M\ge\sqrt Y$ the near-divisor problem **is** the
problem of listing the divisors of $Y$ below $\sqrt Y$, and since every $Y$ has at most one
prime factor above $\sqrt Y$, that list determines the factorisation. Both directions hold
up to $d(Y)\,\mathrm{polylog} = Y^{o(1)}$: factoring $\Rightarrow$ enumerate; enumerate
$\Rightarrow$ factor. **This is a set identity, not a reduction** — idea 26's "equivalent to
factoring" is true in the strongest possible sense and for the weakest possible reason.

**Refinement (proved, 600/600): the collapse is partial at every $M$.** Restricted to
$x\le M$ the same argument gives $\mathrm{ND}(Y,M)\cap[1,M]=\{x\le M: x\mid Y\}$ for *every*
$M$, which is the source of the $O(\ln M)$ term in item 3.

**2. Toothless at every power, and the reduction runs the algorithm's way.** A method
solving $\mathrm{ND}(Y,M\ge A)$ in $Y^{c}$ factors $Y$ in $Y^{c+o(1)}$ — the induced
exponent is $c$ with no loss. But factoring is *subexponential* ($L[1/3]$, **recall**), i.e.
$Y^{o(1)}$, so "as hard as factoring" implies **no power lower bound whatever**: the
statement bites only against polylog, hence only on point 50, never on 49 — which idea 26
itself concedes ("subexponential, fine for 49"). The sharper reading is that the
equivalence helps the *algorithm*: $\mathrm{ND}(Y,M\ge A)$ is solvable subexponentially,
faster than its own trivial $\sqrt Y$-division baseline. A hardness claim whose contrapositive
beats the naive algorithm is not a barrier.

**3. Theorem ND2 (the shell is tapered; proved, 0 failures of 104400).**
$$x\in\mathrm{ND}(Y,M)\iff x\mid N\ \text{for some } N \text{ with } |N-Y|<x/M .$$
The window is $x/M$, **not** $\sqrt Y/M$. So idea 26's claim (b) is an *inclusion*
$\mathrm{ND}(Y,M)\subseteq\mathrm{Rect}(Y,\sqrt Y/M)$, with equality of shape only at the top
$x\asymp\sqrt Y$ — where Theorem N lives, which is why the rectangular picture has worked so
far. Sizes, derived and then measured:
$$\mathbb E|\mathrm{ND}(Y,M)|=\frac{2A}{M}+O(\ln M),\qquad
\mathbb E|\mathrm{Rect}(Y,A/M)|=\frac{2A}{M}\Bigl(1+\ln\frac M2\Bigr).$$

| $Y$ | $M=10$ | $32$ | $100$ | $316$ | $1000$ |
|---|---|---|---|---|---|
| $|\mathrm{ND}|/(2A/M)$, $10^{8}$ | 0.997 | 1.005 | 1.009 | 1.011 | 1.061 |
| $10^{10}$ | 1.000 | 1.001 | 1.008 | 1.022 | 1.010 |
| $10^{12}$ | 0.999 | 0.998 | 0.996 | 0.994 | 0.992 |
| $\bigl(|\mathrm{Rect}|/|\mathrm{ND}|\bigr)/(1+\ln\frac M2)$, $10^{12}$ | 1.001 | 1.001 | 1.005 | 1.003 | 1.004 |

**The idea's rectangular shell overcounts by exactly $1+\ln(M/2)$**, confirmed to $1\,\%$ over
four decades of $M$ (full grid 0.893–1.005; the single 0.893 is $10^{8}$ at $M=1000$, where
$|\mathrm{ND}|=26$).

**4. Theorem ND3 (the global floor; unconditional).** In the model of section 286, Prop 3 —
$\ge 1$ unit per harmonic, $\ge 1$ unit to resolve each point the rounding cannot decide —
$$\mathrm{cost}\;\ge\;\min_M\Bigl[M+\frac{2\sqrt Y}{M}\Bigr]\;=\;2\sqrt2\,Y^{1/4}
\quad\text{at } M^{\ast}=\sqrt2\,Y^{1/4}.$$
Measured $1.0238,\ 1.0231,\ 1.0239$ times $2\sqrt2 Y^{1/4}$ at $10^{8},10^{10},10^{12}$ (the
excess is the discrete $M$-grid), with $M^{\ast}$ at $1.034, 0.999, 1.000$ times
$\sqrt2 Y^{1/4}$. **Held out at $10^{13}$ after the verdict was hashed: $1.0116$ and
$1.000$**, and the size law $0.9993$–$1.0333$.

This is the **global analogue of section 288's per-piece $\min_M[M+2\ell/M]=2\sqrt{2\ell}$, one
level up**, and it needs no factoring hypothesis. It does not touch point 49 ($1/4<1/3$); it
**blocks polylog outright** for every method of the type "approximate $Y/x$, round, repair the
exceptions". Assumption to break (in the shape of that paper's table): *that the exceptions
can be repaired in bulk rather than one at a time.*

**5. The self-similarity law, with its constant.** Combining ND2 and ND1: resolution and
shell length satisfy
$$M\cdot H=\sqrt Y\ \text{ exactly},\qquad H=\text{shell half-length},$$
fixed point $H=1$ at $M=\sqrt Y$ (where ND1 returns the exact divisors). Resolving a window of
length $h$ therefore needs $M\ge\sqrt Y/h$. The shell's own size is as Theorem W predicts:
band divisors of the $2H+1$ integers, $\sum_{z<x\le A}\#\{x\mid N\}$ against
$(2H+1)\ln(A/z)$ — ratios $0.967, 0.995, 0.997$ at $M=100$, $z=Y^{1/3}$.
**This supplies the proof that [`PAPER_BARRIER_27DEC.md`](PAPER_BARRIER_27DEC.md) §6 carries
as heuristic** ("this fixed-point statement was not proved on 26 December"), with two
corrections to the statement carried there: the shell is tapered, and the constant is exact.

**Registered clauses: none failed** (C1 210/210; C2 104400 triples; C3–C5, C7 as tabulated;
C6 held out). Two process notes, both against me: the first C2 run used 43200 triples against
the registered $\ge10^{5}$ and was rerun at full size before being reported; and the $1.02$ in
item 4 is grid coarseness, not a measured excess over $2\sqrt2$, so the floor should be quoted
as $2\sqrt2$ and not as $2.9$. **Owed:** ND3 assumes one unit per unresolved point; a method
that batches them is not covered, and nothing here rules one out. Literature (Pollard, ECM,
NFS, Coppersmith, Shanks) is **recall**: `references/` holds only Bourgain–Watt and Li–Yang.
