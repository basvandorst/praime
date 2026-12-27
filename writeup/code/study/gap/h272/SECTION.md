## 316. The bulk-repair hatch (the clause sections 286 and 293 left owed): **closed as an independent escape and relocated — above the balance point the entire bulk repair is one signed count $\Delta$, and $\Delta$ is the section 285/289 object, not a new one**; mechanisms (i) and (iii) die outright (h272, registered $16{:}28{:}11$ UTC, verdict hashed before the held-out run; [`../gap/h272/NOTE.md`](../gap/h272/NOTE.md), `bulk.py`, `collapse.py`, `hofour.py`, `signtest.py`, five json)

Section 293 records the one thing the project's barrier case does not cover: *"ND3 assumes one unit per unresolved point; a method that batches them is not covered, and nothing here rules one out."* Section 286's Proposition 3 leaves the same opening, and section 298's (H1)/(H2) sit on the other side of it. This section settles what the hatch contains. **It does not prove $c(S)\ge|S|$** — that is stated first, because the result is weaker than a closed hatch and stronger than the open one.

**The object.** On the degree-2 piece of section 286: $P(t)=N_t/D$, $N_t=Y(x_0^2-x_0t+t^2)$, $D=x_0^3$, $t<\ell=\lfloor(x_0^4/Y)^{1/3}\rceil$, $r_t=N_t\bmod D$, $\psi(P(t))=r_t/D-\tfrac12$. With tolerance $1/M$,
$$S_-=\{t<\ell:\ Mr_t<D\},\qquad S_+=\{t<\ell:\ M(D-r_t)<D\},\qquad S=S_-\cup S_+,$$
$\Delta=|S_+|-|S_-|$, and the quantity a bulk repair must produce is $R(S)=\sum_{t\in S}\psi(P(t))$. Every membership test, count and identity below is in exact integers or exact rationals.

### Theorem BR (what a bulk repair must compute)

**(i) The repair is a signed count plus a bounded remainder.**
$$R(S)=\frac{\Delta}{2}+E,\qquad E=\sum_{t\in S_-}\frac{r_t}{D}-\sum_{t\in S_+}\Bigl(1-\frac{r_t}{D}\Bigr),\qquad |E|\le\frac{|S|}{M}.$$

*Proof.* For $t\in S_-$ write $r_t/D=s'\in[0,1/M)$, so $\psi=s'-\tfrac12$; for $t\in S_+$ write $r_t/D=1-s$ with $s\in(0,1/M)$, so $\psi=\tfrac12-s$. Summing gives $R(S)=\tfrac12(|S_+|-|S_-|)+\bigl(\sum_{S_-}s'-\sum_{S_+}s\bigr)$, and each of the two sums lies in $[0,|S|/M)$. $\square$

**Corollary (the balance point and above).** $|E|<\tfrac12$ as soon as $M>2\sqrt{\ell}$ generically, so **for $M\ge4\sqrt\ell$ the whole bulk repair is the single integer $\Delta$**. Measured: $|E|<\tfrac12$ in $\mathbf{100\,\%}$ of $57+38+32$ pairs at $Y=10^8,10^{10}$ and a random $Y=15\,279\,949\,699$, with median $|E|=0.00675,\ 0.00237,\ 0.00235$; held out, median $|E|=0.000232$. The identity itself: **0 failures of 352** (piece, $M$) pairs in the main batch and **0 of 24** held out.

**(ii) The family is bounded at both ends (12/12 exact).** At $M=1$ every $t$ satisfies $r_t<D$, so $S=[0,\ell)$ entirely and $R(S)=\Psi$ — *the whole sawtooth sum of the piece*; at $M=D$, $S$ is exactly the set of integer points of $P$. Hence a bulk primitive **uniform in $M$ contains the exact primitive (H1)** at its $M=1$ end, and cannot be cheap for all $M$. The hatch therefore lives only in the interior, which is where the balance point sits.

### The three mechanisms

**(i) Structure / telescoping: dead.** If $S$ were an arithmetic progression, a Farey orbit or any set with Fourier structure, its sum would telescope. It has none. With $F(S)=\max_{1\le k<\ell}\bigl|\sum_{t\in S}e(kt/\ell)\bigr|/|S|$, the ratio of $F(S)$ to the same statistic on a uniformly random subset of equal size has median
$$1.0215,\quad 1.0291,\quad 0.9871 \qquad (10^8,\ 10^{10},\ \text{random }Y),$$
range $0.733$–$2.278$, and **0.9990 at the held-out scale** (range $0.840$–$1.202$, 15 pairs): $S$ is as structureless as a random set of its size. Positional uniformity, re-measured independently here, holds at $\chi^2$ $p>0.05$ in $97.7\,\%$, $90.5\,\%$, $93.0\,\%$ and $100\,\%$ of pieces — **confirming section 312's uniformity finding from a second implementation**.

**(iii) Bounded cover: dead.** The number of maximal runs of consecutive $t$ in $S$ divided by $|S|$ has median $\mathbf{1.0000}$ at every scale (minimum $0.9756$): essentially every element of $S$ is isolated, so any cover by intervals needs $\Theta(|S|)$ of them. Section 300's finding that a certificate reaches at most one Farey cell is the same statement in the cell coordinate.

**(ii) An identity for the total: the survivor — and it is the object we already have.** By Theorem BR(i) the task is $\Delta$, i.e. counting $t<\ell$ with $N_t\bmod D$ in two intervals of length $D/M$. The modulus $D=x_0^3$ is **fixed** and $N_t$ is **quadratic** in $t$: this is a quadratic congruence in a short interval, which is the primitive of sections 285/289 — equivalent to a class number at $d=2$, best known $q^{1/4+\varepsilon}$. It is **not** the shell of Theorem SS (section 314), where the modulus varies with $x$ and the argument is linear; the two are the same *shape* and different *objects*, and after section 293's identity-mistaken-for-a-reduction and section 314's own care on this point, the distinction is stated rather than elided.

**What $\Delta$ is, structurally.** $P$ decreases across the piece with step $|P'|\approx Y/x_0^2$, which is $\asymp1$ at the band centre, so $\{P(t)\}$ is not a fine sweep but a quasi-rotation whose step is $\{Y/x_0^2\}$ — the continued fraction of section 286 item 3, one level down. $\Delta$ is that rotation's two-sided discrepancy, of size $\asymp\sqrt{|S|}$: median $|\Delta|/\sqrt{|S|}=0.6325,\ 0.6014,\ 1.1547$ and $0.5286$ held out. A polylog $\Delta$ would therefore be an **exact square-root-cancelling signed count** — the same demand Theorem N makes one level up.

### Verdict

The hatch is **closed as an independent escape and relocated, not shut**. Above the balance point bulk repair is exactly the computation of $\Delta$, and $\Delta$ is the exact-primitive question (H1)/(H2) of section 298, already named and already the stated obstruction; the two mechanisms that would have been genuinely new — telescoping over a structured $S$, and a bounded cover — are dead on measurement. So the owed clause of sections 286 and 293 does **not** hide an unexamined route: the barrier case is neither stronger nor weaker than it was this morning, and the hole is located. What is still not proved, and should not be claimed, is a lower bound $c(S)\ge|S|$: nothing here forbids a method that computes $\Delta$ by some means other than enumeration.

### Clauses

**Failed: P5's sign sub-clause, and P6 outright — and P6's failure refutes my own explanation.** P5 registered the fraction of pieces with $\Delta>0$ in $[0.4,0.6]$; measured $0.3740$ at $10^8$ ($n=131$), and on a dedicated 345-pair run $0.4116$, which is $\mathbf{-3.28\sigma}$, mean $\Delta=-1.519$. I registered (P6) that this would be the divisor-richness of $Y=10^k$, since the divisors of $Y$ lie in $\mathrm{ND}(Y,M)$ for every $M$ (sections 288, 314). **That explanation is false**: a size-matched random $Y=115\,988\,000$ with *more* divisors ($d=96$ against $81$) biases the other way, $+1.82\sigma$ with mean $\Delta=+0.937$, and at $10^9$ the two agree ($-1.00\sigma$ against $-0.21\sigma$, $d(Y)=100$ against $6$). So $\Delta$ carries a $Y$-dependent sign bias of order one that $d(Y)$ does not explain, while $|\Delta|$ per piece is $\asymp\sqrt{|S|}\approx10$ — the bias is far too small to supply the per-piece value, so the verdict is unaffected, but the clause failed and the reading I registered for it was wrong. P1, P2, P3, P3b, P4 held, P7 held in both halves.

**Process notes, both against me.** The held-out Fourier clause was skipped by a size guard I wrote ($\ell\le30\,000$, while the held-out pieces run to $\ell=67\,000$); it was then run separately on the five pieces with $\ell\le32\,000$ at the full $k$-range, and is reported as a separate script rather than folded in. And the held-out $Y=18\,872\,027\,948\,494$ **coincides with section 314's held-out $Y$** — the same seed convention, not independence; it is held out with respect to my own main batch but not with respect to that section's run.
