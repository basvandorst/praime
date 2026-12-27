## 318. Computing $\Delta$ (the hole section 316 left open): **not fast by any route tried, and no lower bound obtained — but the breaking step is priced exactly at $8\sqrt Y/x_0$, no exact splitting exists, and section 316's sign bias is a naive-SE artefact** (h274, registered $16{:}42{:}32$ UTC 27 Dec, verdict hashed before the held-out run; [`../gap/h274/NOTE.md`](../gap/h274/NOTE.md), `core.py`, `t1.py`, `t3.py`, `t4.py`, `heldout.py`, four json)

Section 316 reduced the bulk-repair hatch to one quantity and said what it could not do: *"What would close it properly is a lower bound for computing $\Delta$; nothing here forbids a non-enumerative method."* This section works both directions. **The positive direction fails and the negative direction is not reached** — stated first, because the honest outcome here is that the hatch is still open, with its price known.

**The object.** On the degree-2 piece at $x_0$: $\ell=\lfloor(x_0^4/Y)^{1/3}\rceil$, $D=x_0^3$, $r_t=Y(x_0^2-x_0t+t^2)\bmod D$, and with $W=\lfloor(D-1)/M\rfloor$,
$$S_-=\{t<\ell: r_t\le W\},\qquad S_+=\{t<\ell: r_t\ge D-W\},\qquad \Delta=|S_+|-|S_-|.$$
Every count, floor and divisibility test below is in exact integers.

### 1. Two structure identities (both proved, both measured)

**(a) The cut rule is exactly "Taylor remainder $1$".** $P(t)=r_t/D+\mathbb Z$ is the degree-2 Taylor polynomial of $Y/(x_0+t)$ at $t=0$, namely $\gamma t^2-\gamma x_0t+\gamma x_0^2$ with $\gamma=Y/x_0^3$, and the real-valued cut $\ell=(x_0^4/Y)^{1/3}$ satisfies
$$\frac{Y\ell^3}{x_0^4}=1,\qquad\text{equivalently}\qquad \gamma\ell^3=x_0 .$$
So the piece length is defined by the degree-3 remainder reaching exactly $1$. With $\ell$ rounded to an integer the ratio stays inside $1\pm4/\ell$: **0 of 70** pieces outside, worst $0.37$ of the band, and **0 of 60** at the held-out scale (worst $0.37$).

**(b) An exact congruence for the residue.** Since $x_0^2-x_0t+t^2=(x_0^3+t^3)/(x_0+t)$,
$$(x_0+t)\,r_t\;\equiv\;Y\,t^3 \pmod{x_0^3}\qquad\text{for every }t,$$
**0 failures of 44 950** $(x_0,t)$ pairs at $Y=10^8,10^9,10^{10}$ and **0 of 71 409** held out. It gives the residue in closed form whenever $\gcd(x_0+t,x_0)=1$, and it is the reason the obstruction is a *cubic* one level down: the numerator is $Yt^3$.

### 2. The linear case is fast — the baseline the quadratic has to beat

For a linear residue $(at+b)\bmod D$ the two-sided signed count is **four Euclidean `floor_sum` calls**, i.e. $O(\log D)$: $\#\{t<n:(at+b)\bmod D<w\}=F(b)-F(b-w)$ with $F$ the classical floor sum, since $\lfloor x/D\rfloor-\lfloor(x-w)/D\rfloor$ is $1$ exactly when $x\bmod D<w$. Verified against enumeration with **0 mismatches in 2408 cases** (five scales $10^8$–$10^{14}$, eight $M$ per piece), **maximum 48 descent steps** against the registered bound $2.5\log_2D+10\ (\ge130$ here$)$. This is the classical Ostrowski/Euclidean descent, and it is exact, not an approximation.

### 3. The step that breaks, priced exactly

Reinstating $\gamma t^2$ and linearising it to the tolerance $1/M$ needs sub-pieces short enough that the derivative's variation stays under tolerance, $L\lesssim1/(2\gamma\ell M)$, hence $N_{\mathrm{sub}}=2\gamma\ell^2M$ sub-pieces. Using $\gamma\ell^3=x_0$ and $\ell^{3/2}=x_0^2/\sqrt Y$, at the operating point $M=4\sqrt\ell$ this is
$$\boxed{\;\frac{N_{\mathrm{sub}}}{\ell}\;=\;\frac{2Mx_0}{\ell^{2}}\;=\;\frac{8\sqrt Y}{x_0}\;\ge\;8\;}$$
with **equality exactly at the band top $x_0=\sqrt Y$**. So linearisation is never cheaper than enumerating $S$; it is worse by $8\sqrt Y/x_0$, which grows as the piece moves down the band. Measured median $17.1,17.2,17.3$ at $10^8,10^9$ and a random $Y=1\,856\,349\,739$, minimum **$8.0$** attained at the top piece; held out, median $24.2$, minimum $18.0$, and the closed form verified to **$3.2\,\%$** across all 60 pieces.

### 4. No exact splitting exists (proved, and exact)

Translation cannot reduce the quadratic coefficient: $Y(t_0+s)^2=Yt_0^2+2Yt_0s+Ys^2$ has leading coefficient $Y$ in $s$ for every $t_0$. An exact reduction to a linear count therefore needs $Ys^2\bmod D$ to be linear in $s$ on the sub-range, and the longest prefix on which $Ys^2\bmod D$ is an arithmetic progression is **exactly $2$ in 24 of 24 pieces** — the trivial length. So the sub-piece route of item 3 is not merely expensive, it is the only linearisation available, and §287's involution says the alternative (a reciprocity for the quadratic floor sum) does not descend either.

### 5. The lower bound: not reached, and not claimed

- **Information: no bound, and there cannot be one.** $\Delta$ is a single integer of size $\asymp\sqrt{|S|}$, i.e. $O(\log\ell)$ bits; by section 307 a one-number input has no combinatorial dimension to lay a hard instance out along. Registered as P8 and confirmed.
- **Class numbers in the hard direction: unproved, and section 316 is too strong here.** Theorem BR(ii) gives containment of the exact primitive (H1) only at the $M=1$ **end** of the family, where $S=[0,\ell)$ and the repair is the whole sawtooth sum; at a **fixed** $M$ above the balance point, $\Delta$ is a quadratic-congruence count in a short interval, which is of the same *type* as the section 285/289 object but is **not shown equivalent to it**. Section 316's "it is the object we already have" therefore holds at the $M=1$ end and not at the operating point. This is a refinement against the project's own interest and is the one place where today's case is weaker than it read this morning.
- **Square-root cancellation**: $|\Delta|\asymp\sqrt{|S|}$ (median $|\Delta|/\sqrt{|S|}=0.7071,0.7071,0.5774$; held out $0.7746$) makes a polylog $\Delta$ an exact square-root-cancelling signed count, the same demand Theorem N makes one level up — an analogy, not a bound.

### 6. Section 316's sign bias: a naive-SE artefact, not an arithmetic effect

Section 316 measured $\mathrm{frac}(\Delta>0)=0.4116$ at $-3.28\sigma$ and refuted its own explanation (divisor-richness). **My registered explanation is refuted too**: the exact asymmetry does exist — $r_t=0$ lies in $S_-$ (since $M\cdot0<D$) and never in $S_+$, so the windows hold $W+1$ against $W$ residues — but it is worth $E[\Delta]=-\ell/D$ under uniformity, measured at most $1.06\cdot10^{-12}$ held out, and **0 of 30 random $Y$ carry any integer point at all** (0 again in the 60 held-out pieces), so it cannot be the effect. The actual mechanism, found during the work and not registered:

1. **$\Delta$ at different $M$ on the same piece is strongly correlated** — the windows are nested, so the same residues are reused: $r=0.739,0.625,0.723$ at $10^8$ and $0.690,0.446,0.744$ at $10^9$. Treating $(\text{piece},M)$ pairs as independent understates the SE by **$1.50$ and $1.47$**. At $10^9$ the naive $z$ is $\mathbf{-2.78}$ and the cluster-corrected $z$ is $\mathbf{-1.89}$ — a near-$3\sigma$ reading collapsing below $2\sigma$ on the same data, which is section 316's situation reproduced.
2. **Across $Y$ there is no bias.** Over 30 random $Y\in[10^8,10^9)$ the per-$Y$ means have sd $0.4312$ against mean nominal SE $0.4292$ — ratio $\mathbf{1.0045}$, so pieces *within* one $Y$ are independent after all — and the mean of means is $-0.0902$, $z=-1.15$; 1 of 30 exceeds $2$ nominal SE, as expected. Held out: $+0.633$, $z=+1.22$.

So the bias is the extreme of a few $Y$ examined with an SE inflated $\approx1.5$ by clustering. **Nothing arithmetic is left to explain**, and section 316's P5/P6 failure should be read as a measurement artefact rather than an open question.

### 7. Consequence for the barrier case

Unchanged, and now with a price. Bulk repair above the balance point is the computation of $\Delta$; the only exact linearisation costs $8\sqrt Y/x_0$ times enumeration, no exact splitting exists, and no lower bound forbids some other method. The hatch is therefore **open at exactly one point**: a non-enumerative exact evaluation of a quadratic-congruence count in a short interval. Points 49 and 50 rest on that gap, and item 5 narrows where it may be closed — the $M=1$ end inherits (H1)'s hardness, the operating point does not inherit anything yet.

### Clauses

**Failed: P4 as registered, and P6's mechanism half.** **P4** registered $N_{\mathrm{sub}}/\ell\ge10$ for every piece with $\ell\ge12$; the true floor is **$8$**, attained exactly at the band top, so the clause fails at one piece per scale ($8.0,8.2,8.1$) while the substance — linearisation strictly worse than enumeration — holds everywhere and is now an identity rather than a band. It held at the held-out scale only because that tiling stops short of $x_0=\sqrt Y$. **P6**: the window-asymmetry sub-clause held as registered (not the explanation, $\sim10^{-12}$), and "$\Delta+n_{\mathrm{int}}$ within $2$ SE of $0$" held trivially, but the mechanism I registered is refuted — there are no integer points to do the work, and the replacement (clustering plus look-elsewhere) was found during the run and is labelled unregistered. P1, P2, P3, P5, P7, P8, P9 held; P9 held in the form registered, that I expected to be unable to prove the hard direction and would report it unproved. Held out: P1 ($0$ bad, worst $0.37$), P2 ($0$ of $71\,409$), P4 (min $18.0$, law to $3.2\,\%$), P6 ($1.06\cdot10^{-12}$), P7 ($0.7746$ in $[0.45,1.35]$) all hold.

**Owed.** Item 3 prices *linearisation*, which with item 4 is the only exact sub-piece route, but it does not exhaust non-enumerative methods — Gauss-sum completion, lattice methods on the short-interval congruence, and the $\varepsilon$-accurate theta engine with exact correction are each unpriced here, and the first two are the natural next targets. The $\gcd(x_0+t,x_0)>1$ cases of item 1(b) are not given in closed form.
