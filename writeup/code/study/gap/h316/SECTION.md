## 361. K$'''$, section 358's proposed replacement, stated with its quantifiers and tested: **it is not a model of $T_m$ at all. The "faithfulness in mean square" that proposed it is a coincidence of normalisations — at the octaves where the ratio is $\approx1$ both sums independently sit on the random-phase floor, with $r_E = r_T + r_{G}$ to $4.5\%$ over $40$ octave-rows at five $Y$ and $\lvert\mathrm{corr}(\lvert G_m\rvert^2,\lvert T_m\rvert^2)\rvert \le 0.22$ everywhere. The model's own mean square is carried $80$–$99.7\%$ by near-resonant runs, and the within-run drift exceeds the resonance width $1/L$ by a factor $2.54\,m$ — scale-free, hence $>1$ for every $m\ge1$: K$'''$ is never resonance-faithful at any $m$ at any $Y$. It is probably true and useless.** Two by-products that are worth more than the verdict: §358's displayed K$'''$ **omits the geometric sum's phase** $e(m\theta(L-1)/2)$, which its code includes, so a reader testing the display tests a different object; and §355's missing $M_0$ is **closed by derivation** — octaves with $M\ge\lvert N\rvert$ contribute $O(Y^{1/4})$ each unconditionally via Proposition SC, so the hypothesis need only be assumed for $M\le\lvert N\rvert$. (h316, registered $20{:}52{:}20$ UTC before any run of `oct.py`, `big.py`, `chk.py`, `curv.py`, `heldout.py`; verdict hashed $20{:}55{:}03$ before the held-out $Y$ was drawn; [`PREDICTION.txt`](../gap/h316/PREDICTION.txt), [`VERDICT_BEFORE_HELDOUT.txt`](../gap/h316/VERDICT_BEFORE_HELDOUT.txt), [`kl.py`](../gap/h316/kl.py), [`valid.py`](../gap/h316/valid.py), [`oct.py`](../gap/h316/oct.py), [`big.py`](../gap/h316/big.py), [`chk.py`](../gap/h316/chk.py), [`curv.py`](../gap/h316/curv.py), [`agg.py`](../gap/h316/agg.py), [`heldout.py`](../gap/h316/heldout.py), six json)

**0. Machinery, verified before registering (P0).** [`kl.py`](../gap/h316/kl.py) is my own per-$x$
code, written to `passlib.py`'s definitions and importing nothing from it at runtime. It reproduces
**all six** published h180/h280 figures at $Y=10^{10}$ to every digit ($\mathrm{npass}=961$, narrow
$956$, narrow net $-17.41970046697554$, narrow $\sum\lvert B\rvert=636.5297847669748$, all-passage
$786.8358777512076$, narrow rms $1.038876032783703$) and agrees with
[`../gap/h280/passlib.py`](../gap/h280/passlib.py) **element-by-element** on $k,n,j,\mathrm{cnt},
\mathrm{narrow}$ (exact equality) and on $B,x_c$ (max difference $0.0$). My closed-form
$\lvert G_m\rvert^2$ agrees with my own per-$x$ evaluation of the same model to $3.73\cdot10^{-10}$
relative. Floating-point budget: that $3.7\cdot10^{-10}$, and $\le\lvert N\rvert\epsilon\approx
2\cdot10^{-10}$ relative on $\lvert T_m\rvert^2$ — five orders below the smallest quantity reported
($\lvert T_1\rvert^2/\lvert N\rvert\sim10^{-3}$). Octave means are over $n_m=\min(M/2,256)$ values
of $m$ drawn with `default_rng(7316)`; since $\lvert T_m\rvert^2/\lvert N\rvert$ is approximately
exponential with mean $\approx1.4$, the sampling s.e. is $1.4/\sqrt{n_m}=0.0875$ at $n_m=256$, which
is the basis of every band below.

**1. K$'''$ stated.** §358 leaves two quantifiers open and its display drops a phase. Fixing both:

> **K$'''(\varepsilon)$.** There is $\varepsilon<1/6$ such that for every $Y$, every block
> $(X,2X]$ of the band and every dyadic $M$ with $2\le M\le\lvert N\rvert$,
> $$\sum_{m\sim M}\lvert G_m\rvert^2\;\le\;C\,M\,\lvert N\rvert\,Y^{\varepsilon},\qquad
> G_m=\sum_r e(mA_r)\,e\!\Bigl(\tfrac{m\theta_r(L_r-1)}{2}\Bigr)\,
> \frac{\sin(\pi L_r m\theta_r)}{\sin(\pi m\theta_r)},$$
> $\theta_r=-\beta_r=-\{Y/x_r^2\}$ at the run midpoint, $A_r=u$ at the run start, $r$ over the
> maximal $x$-intervals inside narrow passages.

**(a) The phase.** §358's display gives $\mathrm{geo}(L,\theta)=\sin(\pi L\theta)/\sin(\pi\theta)$,
which is the *magnitude*; the geometric sum is
$\sum_{i<L}e(i\theta)=e((L-1)\theta/2)\sin(\pi L\theta)/\sin(\pi\theta)$. Its code
(`h313/beta.py`) carries the factor $e(m\theta(L-1)/2)$ correctly, so the measurement is of the
right object and only the display is wrong — but a later session testing the display alone would
test a different object, since the dropped factor is **per run** and so does not cancel in a sum
over runs. Recorded as a correction to §358, not a defect in its figures.

**(b) The range of $M$, and §355's $M_0$ closed (C1, C2, P7).** By Proposition SC (§358),
$\mathrm{OD}(M)=\sum_{m\le M}\lvert T_m\rvert^2-M\lvert N\rvert\le\sum D_M^{+}\approx\lvert
N\rvert^2$, so $R(M)\le1+\lvert N\rvert/M$ and the octaves with $M\ge\lvert N\rvert$ contribute
$$\sum_{m\sim M}\frac{\lvert T_m\rvert}{\pi m}\;\le\;\frac{1}{\pi}\sqrt{\tfrac{\lvert N\rvert}{2}
\Bigl(1+\tfrac{\lvert N\rvert}{M}\Bigr)}\;=\;O(Y^{1/4})\quad\textbf{unconditionally.}$$
So **$M_0$ need not appear in the hypothesis at all**: above $\lvert N\rvert$ the required bound is a
theorem, and K$'''$/K$''$ need only be assumed for $M\le\lvert N\rvert\asymp Y^{1/2}$. This is the
third night running that a quantifier has been the defect, and it is the first one that closes rather
than needing repair. Measured, at the two scales where every $m\le4\lvert N\rvert$ is reachable:

| $M$ | $\lvert N\rvert$ | $1.5\lvert N\rvert$ | $2\lvert N\rvert$ | $3\lvert N\rvert$ | $4\lvert N\rvert$ |
|---|---|---|---|---|---|
| $R(M)$, $Y=10^6$ | $1.1594$ | $1.0706$ | $1.0136$ | $0.9668$ | $0.9481$ |
| $R(M)$, $Y=10^7$ | $1.2325$ | $1.1408$ | $1.0709$ | $0.9945$ | $0.9809$ |

against the derived ceiling $2.00,\,1.67,\,1.50,\,1.33,\,1.25$.

**(c) Does K$'''$ imply Theorem N? Only through faithfulness, and with $\varepsilon<1/6$** (C1, exact
rationals). Per octave, Cauchy–Schwarz over the $M/2$ terms gives
$\sum_{m\sim M}\lvert T_m\rvert/(\pi m)\ll\sqrt{\lvert N\rvert Y^{\varepsilon}}=Y^{1/4+\varepsilon/2}$,
and $\asymp\log Y$ octaves give $Y^{1/4+\varepsilon/2}\log Y=o(Y^{1/3})$ iff
$\varepsilon<2(\tfrac13-\tfrac14)=\tfrac16$ — **identical to §356's threshold for K$''$**, as it must
be, since the two differ only in which sum is bounded. But the implication runs
K$'''\Rightarrow$ K$''$ **only if $\lvert G_m\rvert$ controls $\lvert T_m\rvert$ in mean square**, and
item 2 is that it does not.

**2. The verdict: the faithfulness is a coincidence of normalisations (P1, P2 hold; the decisive
statistic is derived).** Writing $T=G+E$, if $G$ and $E$ were independent at the same scale then
$r_E=r_T+r_G$ exactly; if $G$ tracked $T$ then $r_E\ll r_T$. Over **40 octave-rows with $M\ge32$ at
five $Y$**:
$$\frac{r_E}{r_T+r_{G_\beta}}\;=\;0.9553\pm0.0095\ \text{(mean, s.e.)},\qquad
\text{median }0.9568,\qquad\text{range }0.8385\text{–}1.0680 .$$
Tracking is excluded by a factor of ten. At the registered octave $(1024,2048]$, $r_E=2.1364,\,
3.7499,\,2.7439$ at $10^8,10^9,10^{10}$ against the independence predictions $2.075,\,4.056,\,3.099$
— within $7$–$11\%$, inside the registered $[1.6,6.0]$, and nowhere near the falsifier $r_E<1.0$.
And $\mathrm{corr}(\lvert G_m\rvert^2,\lvert T_m\rvert^2)$ across $m$ within the octave is
$-0.056,\,+0.074,\,+0.027$ at those scales and $+0.105$ held out, against a derived s.e. of $0.0625$;
over every octave with $n_m\ge16$ the largest is $0.213$, inside the registered $0.22$ and far from
the falsifier $0.40$. **The reason the ratio $r_{G_\beta}/r_T$ approaches $1$ at $m\sim1500$ is that
both sums are there generic sums of $\asymp\lvert N\rvert$ quasi-random phases, so each sits
independently on the same floor:** at the two largest octaves $r_T=1.08$–$1.49$ and
$r_{G_\beta}=0.86$–$1.11$ at four of five $Y$. §358's "factor $0.62$, $2.10$, $0.89$ — faithful" is
two numbers that agree because both equal $1$.

The cross term is not exactly zero: pooled, $2\mathrm{Re}\langle T,\bar G\rangle/(r_T+r_G)=
+0.0447\pm0.0095$, $4.7$ s.e. from zero. But it **decays**, and my recorded expectation about it was
wrong in the direction that strengthens the verdict: per-$Y$ medians of $r_E/(r_T+r_G)$ are
$0.9110,\,0.9607,\,0.9732,\,0.9712,\,1.0033$ at $10^8,10^9,10^{10},10^{11}$ and the held-out
$1.997\cdot10^{11}$. `VERDICT_BEFORE_HELDOUT.txt` records *"I expect H1 to land near 0.95 rather than
at 1.00; if it lands above 1.00 the overlap is not systematic and my reading of the 5% is wrong."*
It landed at **1.0615**. The overlap is a small-$Y$ effect, not a property of the pair.

**3. The curvature question, answered against §350's threshold and in favour of a different one
(P4 holds 5/5, and this is the part that explains everything else).** §350's criterion
$\lvert f''\rvert\ell^2=1.21\,mY^{-1/6}$ exceeds $1$ for $m\gtrsim0.85\,Y^{1/6}$ ($18,\,27,\,39,\,58,
\,65$ at the five $Y$), so if curvature governed mean-square faithfulness the model would fail
*above* that. It fails **below** it, at every scale: the argmax of $r_{G_\beta}/r_T$ over dyadic
octaves is at $(4,8]$, $(4,8]$, $(4,8]$, $(2,4]$ and $(8,16]$, with values $35.1,\,40.3,\,53.6,\,
32.1,\,112.8$ — all strictly below the threshold, falsifier (argmax above, at $\ge2$ of $4$) never
approached. §358's "tension (ii)" is therefore not a tension but a wrong threshold, and the right one
is this:

> **The mean square of the model is carried by near-resonant runs, and their width is $1/L$, not
> $1$.** A run contributes $\approx L_r$ to $G_m$ when $\lVert m\beta_r\rVert<1/L_r$ and $O(1)$
> otherwise. Measured ([`curv.py`](../gap/h316/curv.py)): such runs are $10.6$–$20.7\%$ of all runs
> and carry **$79.7$–$99.7\%$** of $\sum_r\lvert D(L_r,m\beta_r)\rvert^2$ at $Y=10^8$ and $10^{10}$
> at three octaves. The true sum has that coherence only if the within-run phase drift is small
> *compared with the resonance width*, i.e. $1.21\,mY^{-1/6}<1/L$ with $L\approx2.1\,Y^{1/6}$ —
> $$\frac{\text{drift}}{\text{width}}\;=\;1.21\,m\,Y^{-1/6}\cdot2.1\,Y^{1/6}\;=\;2.54\,m,$$
> **independent of $Y$**, confirmed at $14.3,\,352.4,\,2319$ at $m\sim6,\,192,\,1536$ and *identical
> at both $Y$ to four digits*. Since $2.54\,m>1$ for every $m\ge1$, the model's resonances are
> destroyed at **every** $m$ at **every** $Y$.

So the correction term the directive asked after does not exist in any useful form: it would have to
remove $80$–$99.7\%$ of the model's own mean square, and what is left is the non-resonant part, which
is exactly the generic floor that item 2 shows carries no information about $T$. **A "correction"
that deletes $99\%$ of the object is a different model.**

**4. K$'''$ as a bound is probably true, and that is the worst case.** $r_{G_\beta}$ at
$(1024,2048]$ is $0.73,\,2.60,\,1.49,\,0.91,\,2.24$ over the five $Y$, and over all octaves it never
exceeds $32.4$; there is no growth in $Y$ at any fixed octave. So K$'''$ itself looks true at a
constant of a few tens — **true, and useless, because it bounds a quantity that does not control
$T_m$**. §358's own worry is also answered and then unanswered: the ratio at $(128,256]$ goes
$1.209,\,3.347,\,5.410$ (reproducing its $1.21,\,3.35,\,5.41$ at the full octave, no sampling), then
$2.511$ at $10^{11}$ — the rise does **not** continue, which was the registered question (P3b) — but
$6.165$ at the held-out $1.997\cdot10^{11}$. Over five scales the quantity scatters in $[1.2,6.2]$
with no trend: §358's fear is neither confirmed nor refuted, it is noise at this precision, and
saying so is the honest reading.

**4a. Unregistered, and a correction to §358 owed to two further scales.** §358 calls
$r_G$ with the Farey step **scale-free** (its $\max/\min=1.107$ over $10^8$–$10^{10}$). At
$(1024,2048]$ I reproduce it there ($17.78,\,19.91,\,19.71$ against its $19.32,\,19.29,\,21.35$), but
at $10^{11}$ and $1.997\cdot10^{11}$ it is $31.55$ and $32.60$, and across all octaves the level
rises from $\approx20$ to $\approx33$. Its derivation $r_G\approx\sum_r(L_r^2/k_r+(k_r^2-1)/12k_r)/
\sum_rL_r$ is tail-dominated — §358 reports one run carrying $41\%$ at $10^8$ — so a drift at two new
scales is what a tail-dominated statistic does, and I claim no exponent from two points. But
"scale-free" should not be quoted beyond $10^{10}$.

**5. Status line for point 48** (proposed; `notes/PLAN_GAP_25DEC.md` and
`notes/PAPER_BARRIER_27DEC.md` untouched): *48 remains conditional on K$''$, whose $\varepsilon$ must
satisfy $\varepsilon<1/6$ (§356) and which need only be assumed for $M\le\lvert N\rvert$, the range
$M\ge\lvert N\rvert$ being a theorem by Proposition SC. K$'''$ does not reduce it: the
arithmetic-progression model in $\beta$ is not a model of $T_m$ in mean square at any $m$, its own
mean square being carried $80$–$99.7\%$ by runs whose coherence the true sum destroys, the drift
exceeding the resonance width by $2.54\,m$ at every $m$ and every $Y$. Together with §§354 and 358
this closes the AP-decomposition family as well as the counting family: a proof of K$''$ must bound
an exponential sum over the true $u_x$, and no decomposition of the passage sums into progressions —
Farey-rounded or exact — survives passage to mean square.*

**For the barrier paper.** *The arithmetic-progression route.* Within a maximal $x$-run the phase
$u_x$ is an arithmetic progression up to curvature, and §358 observed that with the exact step
$-\{Y/x^2\}$ the model's octave mean square lands within a factor $0.6$–$2.1$ of the truth at
$m\sim1500$, proposing it as a hypothesis (K$'''$) free of the weight $w_{m,k}(j)$ whose total
variation obstructs §343's route. That agreement is spurious. Over $40$ octave-rows at five $Y$ the
residual satisfies $r_E=r_T+r_{G}$ to $4.5\%$, the signature of two independent quantities, and the
per-$m$ correlation of $\lvert G_m\rvert^2$ with $\lvert T_m\rvert^2$ is below $0.22$ everywhere: at
the octaves where the ratio is $\approx1$ both sums independently occupy the random-phase floor. The
model's mean square is in fact carried by near-resonant runs, $\lVert m\beta_r\rVert<1/L_r$, which are
$11$–$21\%$ of runs and $80$–$99.7\%$ of the mass, and the within-run drift exceeds the resonance
width by $2.54\,m$ uniformly in $Y$ — so the model is never resonance-faithful. A correction term
would have to delete almost all of it. With §§354 and 358 this closes decompositions into
progressions alongside counting arguments, and leaves the demand on a proof of K$''$ unchanged:
bound an exponential sum over the true $u_x$ on the passage set.

**Clauses. P1, P2, P3b, P4, P5, P6 hold; P3a fails as registered at $0.45$ prior; P7 fails by its
letter.** Held out: H1, H2, H3, H4, H5 all hold.
- **P3a fails** (prior $0.45$, so registered as the less likely of the pair): $2.511\le5.41$. P3b
  holds. Both sides were registered, which is why the held-out $6.165$ can be reported as scatter
  rather than argued either way.
- **P7 fails by its letter** ($0.9668,\,0.9481,\,0.9945,\,0.9809$ against a floor of $1.00$): I
  registered $R(M)\ge1$ from an assumption I never derived — that $\mathrm{OD}\ge0$ — when
  $D_M$ takes both signs and §354 had already measured $\mathrm{OD}<0$ at its held-out $10^{13}$ for
  $M\le250$. **A band whose edge came from a property of the object I assumed instead of deriving**:
  §338's P8, §340's P1/P6, §344's P1, §347's P4, §352's P5, §353's P6, §354's P4, §355's P4/P5,
  §357's P6, §358's P2/P3/P5/P6, §360's P3/P5, and now this. The substance — the ceiling
  $1+\lvert N\rvert/M$, which is the half that closes $M_0$ — holds with a factor $1.7$ to spare.
- **H1's content expectation was wrong** and I recorded it in advance: $1.0615$, above the $1.00$ I
  named as the value that would show my reading of the $5\%$ cross term to be wrong. It is wrong; the
  overlap decays with $Y$ and is consistent with zero at the largest scale.
- The $\mathrm{corr}$ values at octaves with $n_m\le8$ ($+0.597$, $+0.683$, $+0.980$) are **not**
  evidence of anything: $n_m=4$ gives an s.e. of $0.5$. Reported because they look like a signal and
  are not, and because P2 was deliberately registered only at $n_m\ge16$.

**Owed.** (i) The resonance mechanism is measured at two $Y$ and three octaves, not at all five
scales. (ii) $r_{G_\beta}$'s own scale behaviour rests on five $Y$ at one octave and is scattered;
no exponent is claimed. (iii) The octave means at $M\ge512$ use $256$ sampled $m$, so each carries
$\pm0.0875$; the pooled statistics average that away but single cells do not. (iv) Whether the
non-resonant part of $G$ alone correlates with $T$ is untested — item 3 shows it is the generic
floor, which is a reason to expect nothing, not a measurement. (v) §358's $r_G$ scale-freeness is
contradicted at two new scales but its derivation is not re-done here.
