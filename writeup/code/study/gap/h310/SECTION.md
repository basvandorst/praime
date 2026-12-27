## 355. Adversarial attack on Hypothesis K$''$: **it survives every attack I mounted, including my own refutation hypothesis, which is dead by a measurement that reverses its sign — but the constant $1.4$ is a genuine off-diagonal excess and not the Rayleigh restatement section 350 gives for it, and K$''$'s own $M_0$ is undefined.** The first octave sweep past $M=2000$ shows $R_{\rm oct}$ falling from $1.4$ to $1$ once $M\gtrsim2\lvert N\rvert$, exactly as the diagonal expansion demands (h310, registered $20{:}01{:}44$ UTC before any run, verdict hashed $20{:}08{:}02$ UTC before the held-out $Y$; [`../gap/h310/PREDICTION.txt`](../gap/h310/PREDICTION.txt), [`VERDICT_BEFORE_HELDOUT.txt`](../gap/h310/VERDICT_BEFORE_HELDOUT.txt), [`narrow.py`](../gap/h310/narrow.py), `oct.py`, `oct2.py`, `detail.py`, `mech.py`, `p78.py`, `p8.py`, `heldout.py`, seven json)

K was refuted four hours after becoming load-bearing (§347), and §353 then withdrew §347's own
argument for its first clause. K$''$ (§350) was three hours old and already carried point 48, so
it was tested before anything was built on it.

**0. Machinery (P1).** My own per-$x$ code ([`narrow.py`](../gap/h310/narrow.py)), written to
passlib's definitions, reproduces **6 of 6** published figures at $Y=10^{10}$ to every digit:
$\mathrm{npass}=961$, narrow $=956$, narrow net $-17.41970046697554$, narrow $\sum|B| =
636.5297847669748$, narrow rms $1.038876032783703$, all-passage $\sum|B| = 786.8358777512076$.
It also fixes a figure the plan has been loose about: $\lvert N\rvert = 91637$ at $Y=10^{10}$,
not $X=10^5$ — §347 writes $\lvert N\rvert\approx X$, and the $9\%$ matters for a normalisation.

**1. The null, derived, and what $1.4$ therefore is.** Expanding the square,
$$\sum_{m\le M}\lvert T_m\rvert^2 \;=\; M\lvert N\rvert \;+\; \sum_{x\ne x'} D_M(u_x-u_{x'}),$$
so the **diagonal alone gives exactly $M\lvert N\rvert$** and $R:=\sum_{m}\lvert
T_m\rvert^2/(M\lvert N\rvert)$ has null expectation $1$, not $1.4$. Hence the measured $1.4$ is a
$+40\%$ **off-diagonal** contribution. §350 explains $1.4427$ as the mean square of a Rayleigh
variable whose median sits at $\sqrt{\lvert N\rvert}$; that is true, and the same statement as
§353's "the median is $1.20\times$ the Rayleigh median", but **it is a restatement of the
measurement and not a mechanism** — a genuinely random set has off-diagonal zero and $R=1$
exactly, while a clustered set would give $\lvert N\rvert/M\approx50$ at $Y=10^{10}$, $M=2000$.
The $+40\%$ sits between $0$ and $50$: there is strong cancellation and a real residual. §353
records it is not short-range in $m$ ($\rho_m(1)=-0.006$); item 3 below rules out divisibility.
**Its mechanism is open and is now the one unexplained number in this branch.**

Sampling error, used for every band: if $\lvert T_m\rvert^2/\lvert N\rvert\sim\mathrm{Exp}(1.4)$
then one sample has sd $1.4$ and a mean of $n$ has sd $1.4/\sqrt n$; bands are $\pm4$ sd.

**2. Replication, then the regime nobody had entered (P2, P5).** $R_{\rm cum}(2000)$ reproduces
§350 **to every digit**: $1.4171,\ 1.3595,\ 1.4044$ at $10^8,10^9,10^{10}$ against its
$1.417,\ 1.360,\ 1.404$. No measurement in the project had passed $M=2000$ while $\lvert
N\rvert=10^4$–$10^6$, so $M\ll\lvert N\rvert$ everywhere until now. Octave means
$R_{\rm oct}=\mathrm{mean}_{m\sim M}\lvert T_m\rvert^2/\lvert N\rvert$:

| $M/\lvert N\rvert$ | $\ll1$ | $\approx1$ | $\ge2$ |
|---|---|---|---|
| $Y=10^{8}$ | $1.33$–$1.78$ | $0.83$ | $0.82,\ 1.15,\ 0.94$ |
| $Y=10^{10}$ | $1.22$–$1.89$ | $1.19$ | $0.87,\ 0.78,\ 0.97$ |
| held out $1.5186\cdot10^{11}$ | $1.03$–$1.79$ | $0.98$ | $0.86,\ 0.74,\ 0.99,\ 0.89$ |

**$R_{\rm oct}$ falls from $1.4$ to $1$ once the resolution $1/M$ passes the mean spacing
$1/\lvert N\rvert$** — which is what the diagonal expansion demands, now measured rather than
assumed. The largest octave mean anywhere is $1.885$ ($M=128$, $Y=10^{10}$, $n=64$), inside its
$4\sigma$ band. **No octave at any $Y$ exceeds $2$.**

**3. My own refutation hypothesis (P6) is dead, and the measurement reverses its sign.** Within a
passage $u_x$ is an AP of step $-j/k$ (§353: within-passage intercept sd $0.0088$ turns), so for
$k\mid m$ the passage should sum coherently to its full length $\ell$, giving
$$\lvert T_m\rvert^2/\lvert N\rvert \;\sim\; c\,\ell^2P/\lvert N\rvert \;=\; 2.08\,c\,Y^{1/6},$$
a **power** violation ($46.4$ at $10^{10}$). Measured, with $\mathrm{frac}$ the fraction of $N$ in
passages whose $k$ divides $m$:

| | $10^9$ | $10^{10}$ | held out |
|---|---|---|---|
| $\rho(R_m,\ \#\text{narrow divisors})$ | $-0.0371$ | $-0.0128$ | — |
| $\rho(R_m,\ \mathrm{frac})$ | $-0.0602$ | $-0.0879$ | $-0.1803$ |
| mean $R_m$ at $\mathrm{frac}>0.10$ | $1.223$ | $1.259$ | — |
| mean $R_m$ at $\mathrm{frac}=0$ | $1.409$ | $1.171$ | — |
| coherent model's max $R_m$ | $1995$ | $2774$ | — |
| measured max $R_m$, $m\le256$ | $13.44$ | $7.32$ | $7.67$ |

Every correlation is **negative**; the coherent model is low by a factor $150$–$380$; and the top
$m$ are $41$ and $79$, both **prime**, with a single narrow divisor and $\mathrm{frac}=0.0147$,
$0.0025$. The maximum **falls** from $13.44$ to $7.32$ where $Y^{1/6}$ predicts $+47\%$. This is
§347's $S/G=0.78$–$0.81$ and §353's weight collapse confirmed from a third side: the AP coherence
is destroyed by the within-passage non-linearity before any $k\mid m$ can act.

Isolated spikes do exist — $R_m=21.17$ in the octave $m\sim8192$ at $10^{10}$ — but a single spike
contributes $21/4096\approx0.005$ to its octave mean. **K$''$ is structurally robust to pointwise
excursions in a way K$'$ is not**, which is an argument for K$''$ being the right form that §350
does not make.

**4. Adversarial $Y$ and the block (P7), and the weight defect (P8).** §352's exposed family is
$g=\mathrm{dist}(c,x_0\mathbb Z)<x_0/M$. Inside it ($g/x_0=0.0097,\ 0.0031$) $R_{\rm cum}$ is
$1.4548,\ 1.3907$; outside ($0.4886,\ 0.2544$) it is $1.4052,\ 1.3849$ — **spread $0.0277$**
against a registered $0.30$. The grid worry does not reach the octave mean square, extending
§353's finding from medians to the second moment. $T_m$ contains no $w$, so §353's collapse
cannot apply by construction; numerically, recomputing the whole pipeline in `float128` gives
identical passage counts and agrees to $3.3\cdot10^{-13}$ on $R_{\rm cum}$, $1.1\cdot10^{-14}$ on
$\max R_m$ and $1.2\cdot10^{-10}$ for $m\in[2^{17},2^{18})$. **$T_m$ is exempt.**

**5. Verdict: (ii) K$''$ survives, with one quantifier gap and one owed repair to its evidence.**
*The gap.* K$''$ is stated "for every dyadic $M\le M_0$" and **$M_0$ is never defined**. Three
nights running a hypothesis of this project has carried a quantifier that does not carry its
conclusion — K over $m$ (§347), K$'$ over $\varepsilon$ (§351), now $M_0$. It should be fixed to
the cutoff of Theorem N's harmonic expansion and stated. *The repair.* §350 states K$''$ per
octave and measures the cumulative $\sum_{m\le M}$, which dilutes an octave by (octave
length)$/M$; no octave inside $m\le2000$ exceeds $1.9$, so nothing was hidden — but that was luck,
not design, and the per-octave measurement is this section's, not §350's.

**Clauses.** P1, P2, P3, P5, P7, P8 hold; **P4 and P6 fail, both by my own registration.**
- **P4 fails at the large-$M$ octaves** ($0.8347,\ 0.8249$ at $10^8$; $0.8747,\ 0.7841$ at
  $10^{10}$, against bands centred on $1.4$) **because I registered two clauses that contradict
  each other**: P4 centres *every* octave on $1.4$ while P5 predicts $R\to1$ at large $M$. In the
  overlap they cannot both hold, and the data obey P5. Within $M\ll\lvert N\rvert$ every octave
  with $n\ge64$ is inside its band.
- **P6's letter is satisfied and its mechanism refuted.** I registered "max $\ge3$ among $m\le128$
  with $\ge4$ narrow divisors"; $m=48$ at $10^9$ gives $5.016$, so the clause passes — but that is
  the exponential tail of a mean-$1.4$ variable over a subset, not coherence. **A max over a
  subset rewards luck; the group mean discriminates and shows nothing.** This is the fault the
  plan keeps logging, committed by me *after* naming it in my own prediction file. Registered
  prior on the elevation was $0.45$, deliberately two-sided; the side that won was §347's.
- Registered priors on the verdicts: refuted $0.25$, survives $0.45$, needs repair $0.30$.

**Held out, all five hold** ($Y=151\,859\,287\,431$, $c/x_0=0.5439$, $\lvert N\rvert=366\,995$):
H1 $R_{\rm cum}=1.4145\in[1.20,1.55]$; H2 four octaves with $n\ge64$, $M\le\lvert N\rvert/8$ all
inside; H3 $0.7401,\ 0.9926,\ 0.8892\in[0.70,1.35]$ — **$0.7401$ is a near miss on the floor, not
a comfortable pass**; H4 $\max R_m=7.668\le15$; H5 $\rho=-0.1803\in[-0.25,+0.15]$, the most
negative of the four $Y$ and still inside.

**Owed.** (i) The mechanism of the $+40\%$ off-diagonal excess — not short-range in $m$, not
divisibility, not the grid. (ii) Octaves above $11\lvert N\rvert$ are untested, so if $M_0$
exceeds that the quantifier is still open at the top. (iii) Octaves with $n<64$ fluctuate too
much to constrain and are reported, not tested.
