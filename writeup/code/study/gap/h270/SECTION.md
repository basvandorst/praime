## 314. Idea 50 (the self-similarity of the obstruction): **proved as Theorem SS, with the taper in the statement** — the exceptional set of every $M$-truncated method is the *tapered* shell of a longer window, flat density $2/M$ in $x$, and the fixed point of the recursion sits at window length exactly $Y^{1/4}/\sqrt2$; the "same kind" step is a model-relative necessity, **not** a reduction; and the one escape the theorem permits is exactness, not finer approximation (h270, registered $16{:}17{:}41$ UTC, verdict hashed before the held-out run; [`../gap/h270/NOTE.md`](../gap/h270/NOTE.md), `shell.py`, `bal.py`, `gaps.py`, `heldout.py`, `disp.py`, five json)

Idea 50 asks for the fixed-point statement as a theorem. Section 293 already found its claim (b) **false as stated** — the shell is tapered — and recorded two corrections. What follows is the corrected statement with the taper *in* it, its proof, and an exact account of what it forbids. All tests in exact integers; floats appear only in reported ratios.

**The objects.** $A=\lfloor\sqrt Y\rfloor$; for $x\le A$, $r=Y\bmod x$ and $t(x)=\min(r,x-r)$, so $\|Y/x\|=t(x)/x$. Then
$$\mathrm{ND}(Y,M)=\{x\le A:\ M\,t(x)<x\},\qquad \mathrm{Shell}(Y,H)=\{x\le A:\ t(x)\le H\}.$$

### Theorem SS (self-similarity, corrected)

**(i) Tapered shell identity.** $x\in\mathrm{ND}(Y,M)$ **iff** $x\mid N$ for some $N$ with $|N-Y|<x/M$. Hence $\mathrm{ND}(Y,M)$ is the shell whose half-length **at $x$** is $x/M$, growing linearly in $x$ — not the uniform shell of half-length $\sqrt Y/M$.

*Proof.* The multiples of $x$ nearest $Y$ are $x\lfloor Y/x\rfloor$ and $x\lceil Y/x\rceil$, at distances $r$ and $x-r$; so $\min_{x\mid N}|N-Y|=t(x)$, and $M\,t(x)<x\iff t(x)<x/M$. $\square$

**(ii) The two densities, with exact constants.** The local density of $\mathrm{ND}(Y,M)$ in $x$ is $2/M$, **constant in $x$**; the local density of $\mathrm{Shell}(Y,H)$ is $2H/x$, falling like $1/x$. Summing over $x\le A$,
$$\mathbb E|\mathrm{ND}(Y,M)|=\frac{2A}{M}+O(\ln M),\qquad
\mathbb E|\mathrm{Shell}(Y,H)|=2H+2H\ln\frac{A}{2H}+O(1),$$
so at the idea's uniform window $H=A/M$,
$$\frac{\mathbb E|\mathrm{Shell}(Y,A/M)|}{\mathbb E|\mathrm{ND}(Y,M)|}=1+\ln\frac M2\quad\textbf{exactly},$$
which is section 293's measured overcount, here derived rather than fitted. **This is the taper, quantified:** the idea's rectangular reading is right only at the top of the band, $x\asymp\sqrt Y$, and overcounts by a logarithm everywhere below it.

**(iii) Resolution–window duality, and the fixed point.** At the top of the band the tapered half-length is $A/M$, so
$$M\cdot H=\sqrt Y\ \ \text{exactly},\qquad H=1\iff M=A,$$
and at $M=A$ the set collapses to the divisors, $\mathrm{ND}(Y,A)=\{x\le A: x\mid Y\}$ (Theorem ND1). Resolving a window of length $h$ therefore requires $M\ge\sqrt Y/h$.

**(iv) The two branches and the exact crossover.** In the model of section 286, Prop 3 ($\ge1$ unit per harmonic, $\ge1$ unit per point the rounding cannot decide), computing the exact parity of a window of length $h$ at $Y$ costs at least $\min_M[M+|\mathrm{ND}(Y,M)|]$, and:

- **Branch 1, $M<\sqrt Y/h$:** the unresolved set is the tapered shell whose top-octave half-length is $\sqrt Y/M>h$ — *a problem of the same shape on a longer window*;
- **Branch 2, $M\ge\sqrt Y/h$:** the harmonic term alone is $\ge\sqrt Y/h$.

With $\mathbb E|\mathrm{ND}|=2A/M$ this gives, unconditionally in the model, $\min_M[M+2A/M]=2\sqrt2\,Y^{1/4}$ at $M^{\ast}=\sqrt2\,Y^{1/4}$ — Theorem ND3 — and therefore, read in **window** coordinates, the fixed point
$$\boxed{H^{\ast}=\frac{A}{M^{\ast}}=\frac{Y^{1/4}}{\sqrt2}}$$
*The self-similarity is broken at window length $Y^{1/4}/\sqrt2$ and nowhere else*: that is $1/\sqrt2$ times the degree-1 Farey cell $\ell_1=Y^{1/4}$ of section 288 item 5, so the lattice range of Coppersmith–Howgrave-Graham sits exactly at the self-similar point. Measured on the full integer $M$-grid: $H^{\ast}$ at $\mathbf{1.0183}$ and $\mathbf{1.0021}$ times $Y^{1/4}/\sqrt2$ at $10^8,10^{10}$ (24 random $Y$ each), **held out at a random $Y=1.887\cdot10^{13}$: $0.9875$**, with $M^{\ast}/\sqrt2Y^{1/4}=0.9891,\,0.9980,\,1.0127$.

**(v) Reduction or analogy?** Inside the approximate-and-round model the step is a **necessity**: parity at resolution $1/M$ requires resolving every element of $\mathrm{ND}(Y,M)$, at $\ge1$ unit each (section 286, Prop 3) — direction *parity $\Rightarrow$ shell*, cost $1$ per element. The converse direction (a shell oracle giving window parity in polylog extra) is **not** established, so this is **not a reduction between problems**; outside the model it is an analogy of shape only. Section 293 found exactly this distinction for idea 26's claim (a) — an identity mistaken for a reduction — and the same care is owed here.

### What the theorem forbids, and the one thing it permits

**Forbids** (within the model): any recursion whose window length is non-decreasing. Each step of branch 1 replaces a window of length $h$ by one of half-length $\sqrt Y/M>h$, so the recursion walks *away* from its base case and cannot terminate; polylog therefore requires breaking the self-similarity, which is idea 50's claim, now proved in that precise form.

**But asymptotically only** — and this is registered clause P6, which **failed**. At $h=\ln^2Y$ the branch-2 cost $\sqrt Y/h$ exceeds the project's own $Y^{1/3}$ baseline only from $Y\approx10^{20}$: the ratio is
$$0.0635,\quad 0.0875,\quad 0.1310,\quad 0.1638,\quad 0.3420,\quad 1.0159$$
at $Y=10^{8},10^{10},10^{12},10^{13},10^{16},10^{20}$. So at every scale this project computes at, the "forbidden" branch is **cheaper** than the baseline, and the theorem's bite is asymptotic. This is the same crossover phenomenon as section 298's own failed P6 ($Y^{1/4}$ against $\ln^3Y$, also crossing near $10^{20}$), and it belongs in the statement rather than in a footnote.

**Permits exactly one escape: exactness, not finer approximation.** $\mathrm{ND}(Y,M)$ is defined by the rounding tolerance $1/M$; a primitive that is exact has no tolerance and no exceptional set, so the recursion never starts. The degree-$d$ ladder of idea 17 is that escape and the only candidate the project has — and section 285 prices it at a **class number** at $d=2$ ($q^{1/4+\varepsilon}$, which is exactly the ladder's break-even), while section 298's status line makes point 50 equivalent to (H1) and (H2) uniformly to degree $\asymp\ln Y/\ln\ln Y$. Theorem SS is thus the formal content of "the wall is the near-divisors", and it says the wall is a property of *rounding*, not of the hyperbola.

### Verification

| clause | content | main batch ($10^8$, $10^{10}$) | held out ($Y=18\,872\,027\,948\,494$) |
|---|---|---|---|
| P1 | tapered identity (i), three independent implementations | **0 failures of $2\,879\,964$** | **0 failures of $13\,032\,582$** |
| P2 | $\mathrm{ND}$ density flat in $x$, $\mathrm{Shell}$ density $\propto1/x$ | $\mathrm{ND}$ $|\rho|\le0.50$; $\mathrm{Shell}$ $\rho=-0.90$ to $-1.00$ | bins $1.00$–$1.04$; $\mathrm{ND}$ $|\rho|\le0.52$, $\mathrm{Shell}$ $\rho=-1.00$ |
| P3 | overcount $=1+\ln(M/2)$ | $1.03,1.00,1.11,0.87$ ($M=32\ldots1000$, random $Y$) | $0.9975,\ 0.9964,\ 0.9764$ |
| P4 | $\mathrm{ND}(Y,A)=$ divisors below $A$ | 12 of 12 exact | exact ($8$ divisors) |
| P5 | $H^{\ast}=Y^{1/4}/\sqrt2$ | $1.0183,\ 1.0021$ | $0.9875$ |
| P7 | gap law, mean $M/2$ | $1.0064$; $\mathrm{Var}/\mathrm{mean}^2$ $0.75$–$1.05$ | $0.9945,\ 0.9943$; $\mathrm{Var}/\mathrm{mean}^2$ $1.486,\ 1.053$ |

**The $10^k$ control earned its place for the third time today.** $Y=10^k$ is divisor-rich and corrupts three of these clauses: the P3 overcount collapses to $0.91,0.76,0.62,0.29$ at $Y=10^8$ (against $1.03,1.00,1.11,0.87$ at a random $Y$ of the same size), and the P7 gap-$1$ excess reads $1.91,5.16,2.90$ at $10^k$ against $1.03$–$1.15$ at random $Y$ — because the divisors of $Y$ lie in $\mathrm{ND}(Y,M)$ for **every** $M$. A $10^k$-only check would have reported a small-gap excess that does not exist.

### The idea's last sentence, honestly

*"The near-divisors of $Y$ are the 'primes' of the lattice problem, and their distribution is the same question one level down."* Measured: **an analogy, not a theorem.** The near-divisor gaps are those of a Poisson process of **constant** intensity $2/M$ — mean gap $M/2$ to within $0.6\,\%$ at the held-out scale — whereas the primes have intensity $1/\ln x$; with no logarithmic thinning, the gap-*growth* question that defines the prime problem does not arise one level down, and that is the respect in which the analogy fails exactly where it would have to hold.

One deviation is real and now **located**, though not established. $\mathrm{Var}/\mathrm{mean}^2$ is not stable: $0.75$–$0.88$ at $M=100$ in the main batch (mild under-dispersion against the geometric value $1-2/M=0.98$) but $1.486$ at $M=32$ at $10^{13}$. A post-hoc octave split (`disp.py`, labelled post-hoc) shows the over-dispersion concentrated at the **top octave**, where $\gamma=Y/x^2=1$: $\mathrm{Var}/\mathrm{mean}^2=1.764,\,1.453,\,1.083,\,0.750$ for $\gamma=1,4,16,64$ at $M=32$, i.e. monotone in $\gamma$ — consistent with consecutive $x$ being correlated when $Y/x^2\approx1$ (the three-distance structure of section 285 item 4), and independent at the band foot. **It is not reproduced at $M=100$ or at $10^{10}$** ($0.670$ at the top octave there), so it is a located effect, not a law.

### Registered clauses: P6 failed outright, P2 failed as registered

- **P6 failed**, as above, and the theorem's statement was weakened accordingly: branch 2 beats the $Y^{1/3}$ baseline below $Y\approx10^{20}$. The clause was registered in the belief that the forbidden branch is forbidden at feasible scales; it is not.
- **P2 failed as registered, held in substance.** I registered a per-bin band $[0.85,1.15]$ without regard to the expected count per bin; at $10^8,M=1000$ that expectation is $\approx2.4$, so the observed $3.11$ and $0.44$ are Poisson noise, not a trend. The held-out run, where the counts are large, gives bins $1.00$–$1.04$ and vindicates the diagnosis. The *trend* half — the part that carries the taper — held everywhere. This is the third clause in today's batch (with h262's and h267's) to fail because a band was registered without its sampling error; the lesson is now a pattern.
- P1, P3, P4, P5, P7 held, P7 with the dispersion caveat above. P8 (the registered verdict) held, including its prediction that the "same kind" step would be model-relative rather than a reduction.

**Owed.** (a) Item (ii)'s densities are equidistribution heuristics with measured constants, not theorems with error terms — the $O(\ln M)$ and the $1+\ln(M/2)$ are derived from $t(x)/x$ behaving uniformly, which is itself what Theorem N is about; the *identity* (i) and the collapse (iii) are proved unconditionally, the densities are not. (b) The model-relative branch inherits section 293's open assumption that exceptions are charged one at a time, so a bulk-repair method is not covered here either — the same hatch section 286 and 293 leave open. (c) The top-octave clustering has a mechanism but no proof.

**Proposed text for the barrier paper** (*proposed only — `notes/PAPER_BARRIER_27DEC.md` is Bas's file and was not touched*):

> *The self-similarity face.* For $x\le\sqrt Y$, $x$ fails an $M$-harmonic rounding exactly when $x$ divides some $N$ with $|N-Y|<x/M$: the exceptional set is the shell of a longer window, **tapered**, with half-length $x/M$ at $x$ and hence constant density $2/M$ in $x$ — the uniform shell of half-length $\sqrt Y/M$ overcounts it by exactly $1+\ln(M/2)$. Resolution and window length obey $M\cdot H=\sqrt Y$, with fixed point $H=1$ at $M=\sqrt Y$, where the shell is the divisor list of $Y$. Consequently a method that resolves a window of length $h$ either takes $M\ge\sqrt Y/h$, paying $\sqrt Y/h$ in harmonics, or faces the shell of a window of half-length $\sqrt Y/M>h$: a problem of the same shape and larger size. The balance of the two is $2\sqrt2\,Y^{1/4}$, attained at window length $Y^{1/4}/\sqrt2$, which is the degree-1 Farey cell up to $\sqrt2$. A polylog method must therefore break the self-similarity rather than sharpen the approximation, and the only architecture that does so is an exact polynomial primitive — which at degree $2$ computes a class number. The statement is a necessity within the approximate-and-round model, not a reduction between problems, and its bite is asymptotic: below $Y\approx10^{20}$ the harmonic branch is cheaper than $Y^{1/3}$.

**Verdict.** Idea 50 is **confirmed as a theorem** in its corrected form, which is what it asked for; the wall is a property of rounding, and the self-similar point is $Y^{1/4}/\sqrt2$. No new point: Theorem SS formalises the obstruction, it does not break it, and point 50's status line (section 298) is unchanged. Score **47**.
