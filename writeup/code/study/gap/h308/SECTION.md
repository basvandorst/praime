## 353. Independent replication of section 347's refutation of Hypothesis K: **the verdict replicates and is if anything understated, but the argument for its first clause does not — 347's item 1 identifies K's left side with the true harmonic, its own item 3 shows that identification fails from $m \ge 4$, and item 2 does all its work at $m$ up to $2000$.** Every measured figure reproduces at three fresh $Y$; the grid worry of 349 does not reach the harmonics; and 347's "exactly on the random-phase floor" is a median read against the null's *rms*, which overstates the floor's median by $20\%$ (h308, registered $19{:}43{:}05$ UTC before any run, verdict hashed $19{:}48{:}52$ UTC before the held-out $Y$; [`../gap/h308/NOTE.md`](../gap/h308/NOTE.md), [`PREDICTION.txt`](../gap/h308/PREDICTION.txt), [`harm.py`](../gap/h308/harm.py), `main.py`, `ident.py`, `valid2.py`, `phase.py`, `excess.py`, `heldout.py`, four json)

Own implementation throughout: `harm.py` rebuilds passlib's per-$x$ definitions and computes
$T_m=\sum_{x\in N}e(mu_x)$ by direct exponentials with the phase reduced mod $1$, not h302's trig
or its complex recurrence. **Machinery, 4 of 4 exact** at $Y=10^{10}$: npass $961$, narrow $956$,
narrow net $-17.41970046697554$ to every digit, narrow $\sum|B| = 636.5297847669748$ — the figure
347 identified as its own mislabel.

**1. What replicates (P2, P4, P5, P7, P8 hold; three fresh random $Y$ per scale plus a held-out
$Y=100783096444$ with $c/X=1.07$).**

| | $10^9$ (3 random) | $10^{10}$ (3 random) | $10^{10}$ exact | held out $\approx10^{11}$ | 347 |
|---|---|---|---|---|---|
| median $\lvert T_m\rvert/\sqrt{\lvert N\rvert}$, $m\in[1000,2000]$ | $1.003,1.009,0.989$ | $1.011,0.985,1.028$ | $0.976$ | $1.001$ | $1.015,0.994,0.997$ |
| flatness med$[1000,2000]$/med$[200,400]$ | $0.949,1.048,0.966$ | $1.004,0.962,1.171$ | $1.042$ | $0.988$ | $1.025,1.119,0.990$ |
| $\lvert T_1\rvert/\sqrt{\lvert N\rvert}$ | $0.0337,0.0293,0.0208$ | $0.0283,0.0180,0.0196$ | $0.0152$ | $0.0107$ | median $0.0149$ |
| $\max_{4\le m\le2000}\lvert T_m\rvert/\sqrt{\lvert N\rvert\ln 2000}$ | $1.199,1.314,1.227$ | $1.320,1.193,1.195$ | $1.274$ | $1.224$ | $1.331$ |
| $W/Y^{1/3}$ | mean $0.3216$ | mean $0.2506$ | $0.2636$ | $0.2088$ | $0.3188,0.2513$ |

So: the harmonics are flat in $m$ ($9$ of $9$ inside the registered $[0.80,1.25]$), $|T_1|$ is one to
three percent of the floor, and $\sup_{m\le M}|T_m|\asymp\sqrt{|N|\ln M}$ with the constant stable at
$1.19$–$1.33$ over nine $Y$. **The $Y^{-1/12}$ law now has three scales instead of two**: consecutive
ratios $0.779$ and $0.833$ against $10^{-1/12}=0.82540$, i.e. $-5.6\%$ then $+0.9\%$ — confirming
351's correction that a one-decade step must be compared with $10^{-1/12}$ and not $100^{-1/12}$,
and §347's $W$ figures to $1\%$ and $0.3\%$ at the two scales it reported.

**2. The grid worry does not reach the harmonics (the brief's own item, answered).** $Y=10^{10}$ is a
perfect square with $c=Y-\lfloor\sqrt Y\rfloor^2=0$; the three random $Y$ at that scale have
$c/X=0.61,1.19,1.60$. Their medians, flatness and $|T_1|$ suppression are indistinguishable from the
$c=0$ case (column 3 against column 2 above). **349's $c=o(x_0)$ side condition, which inflates
first-piece statistics by a factor $\approx2$, does not touch $T_m$** — and 347 had in any case used
three random $Y$ per scale, not $10^k$.

**3. P1 upheld, and it is the finding: the algebraic identification fails from $m\ge4$.** 347 item 1
writes $w_{m,k}(j)=\sum_{x\in I}e(-mjx/k)$ and concludes that K's left side **is** $T_m$, so that
"testing $T_m$ is implementation-independent". The identification needs $u_x$ to be linear in $x$ on
a passage, and it is not: passlib builds $u$ from $\gamma=Y/x^3$ and $\beta=\{Y/x^2\}$, both varying
across the passage. Measuring the aggregate ratio
$R(m)=\sum_{\rm pass}|\sum_{x\in I}e(mu_x)|\big/\sum_{\rm pass}|w_{m,k}(j)|$:

| $m$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 20 | 50 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $Y=10^{10}$ | $0.998$ | $1.001$ | $1.004$ | $0.732$ | $0.477$ | $0.812$ | $0.489$ | $0.499$ | $0.323$ | $0.388$ | $0.382$ |
| random $10^{10}$ | $0.999$ | $0.994$ | $0.998$ | $0.731$ | $0.486$ | $0.811$ | $0.484$ | $0.503$ | $0.322$ | $0.389$ | $0.378$ |
| held out | $0.997$ | $0.997$ | $0.996$ | $0.738$ | $0.483$ | $0.809$ | $0.476$ | $0.508$ | — | — | — |

Three independent $Y$ agree to $0.01$, and the registered falsifier ($R\in[0.95,1.05]$ for all
$m\le100$) is not met at any. This reproduces 347's own `mech.py` ($1.044,1.058,1.059$ then
$0.779,0.524,0.516,0.586$) by a second implementation. **Consequence.** K's left side is $T_m$ only
for $m\le3$. Item 2's refutation — "$|m|^{-\delta}Y^{1/3-\delta}\to0$ while $|T_m|$ does not" — is
measured over $m$ up to $2000$, i.e. entirely outside the range where the two objects agree, so it
does not establish that K's literal $|m|^{-\delta}$ is false. **347's verdict is right; its stated
argument for clause one is not. Item 3 — the weight representing the truth only to $m^{\ast}=2$–$4$
— is the valid refutation, and it alone suffices.** This is 351's seventh axis in its purest form:
the hypothesis is not a false statement about the sum beyond $m^{\ast}$, it is not a statement about
the sum at all, and 347 proves that in item 3 while relying on the contrary in item 1.

**4. K's phase $2\sqrt{YL}$ is correct, which adds the second face of 347's mechanism.** Fitting
$u_x \equiv C - (j/k)x \pmod 1$ per passage: the implied intercept has within-passage sd $0.0088$
(median over $400$ narrow passages), so the slope $-j/k$ is right; and $C$ sits at circular distance
$0.0176$ from $2\sqrt{YL}\bmod 1$ against $0.2434$ from $\sqrt{YL}$ and $0.2543$ from a random phase.
So the closed form is the right one — my own naive stationary-phase derivation giving $\sqrt{YL}$ is
the wrong one, the factor $2$ coming from the dual saddle $2\sqrt{mY\nu}$. **But a phase good to
$0.0176$ turns is randomised once $m\cdot0.0176\gtrsim0.1$, i.e. at $m\gtrsim5.7$ — the same
threshold as the weight's collapse.** 347's item 4 calls the suppression and $m^{\ast}$ "one
mechanism, two faces"; there are three, and the third is that K's phase stops locating the passage
at exactly the same $m$ at which its weight stops sizing it. P5 confirms the coincidence
numerically: $M_{\rm supp}=M_{\rm valid}=3$ at $3$ of $3$ $Y$, difference $0$.

**5. P3 upheld: 347's floor is its null's rms, not its median.** Under random phases $T_m$ is complex
Gaussian with $\mathbb E|T_m|^2=|N|$, so $|T_m|$ is Rayleigh with **median**
$\sqrt{|N|/2}\sqrt{2\ln2}=0.83255\sqrt{|N|}$, mean $0.88623\sqrt{|N|}$ and rms $1.0\sqrt{|N|}$. My
control reproduces the median as $0.8315$ ($0.1\%$) and the rms as $0.9901$. The measured medians are
$0.976$–$1.028$, i.e. $\mathbf{1.12}$–$\mathbf{1.29}$ (mean $1.20$) **above the null median**, so the
harmonics do not sit "exactly on" the floor — they sit a fifth above its median. The measured second
moment is $\mathbb E|T_m|^2/|N| = 1.368,\ 1.496,\ 1.420$ at three $Y$: a real $40\%$ excess. It is
**not** short-range: $\rho_m(1)=-0.0056,-0.0057$ and $\rho_m(2)=-0.0003,-0.0005$ over $m\in[1000,2000]$
reconstruct $0.988$, not $1.4$. **And it is 350's constant.** Section 350, written
concurrently and without contact, reports that the hypothesis point 48 actually needs is a **mean
square per octave**, "measured true at a stable constant $1.4$" — and $\mathbb E|T_m|^2/|N|$ *is*
that mean square. I measure it at $1.368, 1.496, 1.420$, mean $1.428$, by an independent
implementation, having reached it as a $20\%$ discrepancy in 347's floor rather than as a quantity
of interest. Two routes, one constant. **Owed:** only its mechanism — the excess is not short-range,
and a sum of many small positive correlations out to the passage length $\approx96$ is the obvious
candidate, untested here. Nothing in it threatens K$'$, since a constant factor lives inside $Y^\varepsilon$ —
but "exactly on the floor" should not be repeated, and the slip is revision 4's own sixth axis
occurring inside the section that was hunting a quantifier error.

**6. P6 refuted by its own falsifier, and the test was invalid as designed — my fault, and the
night's recurring one.** I predicted K's literal left side $L_m=\sum_{\rm pass}e(2m\sqrt{YL})w_{m,k}(j)$
would stay below $0.5\sqrt{|N|}$ through Dirichlet cancellation. Measured median over $m\in[1000,2000]$:
$7.07$ and $6.58$ times $\sqrt{|N|}$ — in absolute terms a median of $2140$ against $Y^{1/3}=2154$, a
ratio of $0.99$, i.e. **no saving over trivial at all**, because $739$ of the $1001$ $m$ in that range
are divisible by one of the $89$ distinct narrow $k$ (range $4$–$98$) and those passages contribute
$w=|I|\approx96$ with no cancellation. Suggestive, but **I cannot rest anything on it**: $L_m$ fails
to reproduce $T_m$ even at $m\le3$ ($|L-T|/|T| = 3.43,\ 2.20,\ 1.25$) where the magnitudes agree to
$0.2\%$, because there $|T_m|$ is $1.5\%$ of the floor and a $0.0176$-turn phase error swamps it. So
the literal expression is below the resolution of its own closed forms at small $m$ and not about the
sum at large $m$. I registered a band from an assumed mechanism without first checking that my
evaluation reproduces the object it models — the same fault logged in 338's P8, 340's P1/P6, 344's
P1, 347's P4 and nine main-session briefs.

**7. Verdict.** §347 replicates. Its conclusion that **K is false as stated** stands and is
understated: not only is there no $|m|^{-\delta}$ decay in the object, the formal expression carries
no $Y^{1/3-\delta}$ saving either, on the one reading I could evaluate. Its **argument** for the first
clause needs replacing by its own item 3. Concurrently 350 finds K$'$ itself unprovable at a named
step, while the weaker mean-square-per-octave form is what 48 needs and is true; nothing here bears
on provability, but the constant that form turns on is the one measured in item 5. **K$'$ is
supported by these data at both the median and the maximum** —
$\sup_{m\le M}|T_m|/\sqrt{|N|\ln M}$ is $1.19$–$1.33$ across nine $Y$ spanning $10^9$ to $10^{11}$,
with no trend — so 351's universally quantified form, $\sup_m|T_m|=Y^{1/4+o(1)}$, is what the data
support, and the margin $Y^{1/12}/\ln Y$ is not threatened by the $20\%$ floor correction. **Clauses:**
P1, P2, P3, P4, P5, P7, P8 hold (P7 held out at $1.224$ in $[0.9,1.6]$; disclosed in the verdict file
that the open scales had already shown $1.19$–$1.33$, so P7 is an out-of-sample check at a new $Y$ and
scale rather than first sight of the statistic). **P6 fails.** Registered prior "347 replicates in
full" $0.60$: the outcome is replication of every number with its first clause's argument withdrawn,
which I had not listed.
