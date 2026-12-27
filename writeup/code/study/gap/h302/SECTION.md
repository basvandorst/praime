## 347. Is Hypothesis K true? **No — it is refuted as stated, twice over, and point 48 survives the repair: what the data show is square-root cancellation in $x$, not decay in $m$.** The true harmonics sit *on* the random-phase floor $\sqrt{\lvert N\rvert}\asymp Y^{1/4}$ for every $m \ge 4$, flat out to $m = 2000$; and K's own weight $w_{m,k}(j)$ represents the truth only for $\lvert m\rvert \le 2$–$4$ (h302, registered $19{:}09{:}31$ UTC before any run, verdict hashed $19{:}16{:}04$ UTC before the held-out $10^{12}$; [`../gap/h302/NOTE.md`](../gap/h302/NOTE.md), [`../gap/h302/PREDICTION.txt`](../gap/h302/PREDICTION.txt), `xlevel.py`, `p1.py`, `main.py`, `mech.py`, `blocks.py`, `heldout.py`, `valid.py`, six json)

Point 48 rests on Hypothesis K alone: sections 284, 324, 339 and 342 price every elementary degree
of freedom in the narrow-passage sum (as 345 corrects, two of those four are constants, $1.10$ and
$1.41$, while the $8\%$ sign-bias item is a null and 284's triangle inequality an identification),
and 343 prices the analytic routes. **K had become load-bearing without anyone asking whether it is
true**, as opposed to consistent with the data: every supporting measurement was of the $m$-summed
quantity $B$, and no run had ever varied $m$.

**1. The statement and the object.** K (§328 item 1) asserts a $\delta>0$ with, for **every** $Y$,
**every** top-of-band block and **every** $m \ne 0$,
$$\Bigl|\sum_{k_1<k\le K_0}\ \sideset{}{^{\ast}}\sum_{j\bmod k}\ \sum_n w_{m,k}(j;n)\,e\bigl(2m\sqrt{Y(nk+j)/k}\bigr)\Bigr| \;\ll\; |m|^{-\delta}Y^{1/3-\delta}.$$
By §324's mechanism paragraph $w_{m,k}(j)=\sum_{x\in I}e(-mjx/k)$, so the left side, with $w$ and the
phase recombined, **is** the true $m$-th harmonic of the narrow-passage sum,
$$T_m \;=\; \sum_{x\in N} e(m\,u_x),\qquad N=\text{the narrow-passage }x\text{'s},\ u_x=\text{the sawtooth argument}.$$
Testing $T_m$ is implementation-independent and needs no rebuilding of the jet expansion. **Machinery
(P1, holds):** `passlib.py` reproduces **all eight** of h180's figures at $Y=10^{10}$ — my two
apparent misses were my own labels, $636.5298$ and $1.038876$ being the *narrow* $\sum|B|$ and
*narrow* rms, confirmed exactly — and my own x-level code (`xlevel.py`, written to passlib's
definitions but returning per-$x$ data, which passlib aggregates away) reproduces its $\mathrm{npass}=961$,
narrow $=956$, narrow net $-17.41970046697554$ and $\sum|B|=786.8358777512076$ exactly.

**2. There is no decay in $m$ (P2, P3 hold; K's $|m|^{-\delta}$ is false).** Three random $Y$ at each
scale, $m=1\ldots2000$, $|N|\approx X=\sqrt Y$:

| | $10^9$ | $10^{10}$ | $10^{12}$ (held out) |
|---|---|---|---|
| median $\lvert T_m\rvert/\sqrt{\lvert N\rvert}$, $m\in[1000,2000]$ | $1.015$ | $0.994$ | $0.997$ |
| flatness med$[1000,2000]$/med$[200,400]$ | $1.025$ | $1.119$ | $0.990$ |
| $\lvert T_1\rvert$ | $2.6$ | $6.6$ | $11.8$ |
| noise floor $\sqrt{\lvert N\rvert}$ | $177$ | $312$ | $983$ |
| $W/Y^{1/3}$, $W=\sum_{m\le2000}\lvert T_m\rvert/(\pi m)$ | $0.3188$ | $0.2513$ | $0.1671$ |

The harmonics sit **exactly on** the random-phase floor at all three scales and are **flat in $m$**.
Since $|m|^{-\delta}Y^{1/3-\delta}\to0$ as $m\to\infty$ while $|T_m|$ does not, **K fails for every
fixed $\delta$** once $|m|$ exceeds $Y^{(1/12-\delta)/\delta}$ — at $\delta=1/12$ already at $m=O(1)$.
The maximum is logarithmic, not a power: $\max_{4\le m\le M}|T_m|/\sqrt{|N|}$ grows by $1.318$ from
$M=100$ to $M=2000$ against the Rayleigh law $\sqrt{\ln 2000/\ln 100}=1.285$ ($2.6\%$), sitting at
$3.67$ against $\sqrt{\ln 2000}=2.757$. So $\sup_{m\le M}|T_m| \asymp \sqrt{|N|\ln M}$.

**3. Why there is no $k\mid m$ spike (P4 fails, in the direction opposite to the one I registered).**
Since $\gcd(j,k)=1$, $k\mid mj$ iff $k\mid m$, and then $w_{m,k}(j)=|I|$ exactly — the full passage
length, **no weight cancellation at all** — so I registered a spike of $2$–$100$. Measured
$S/G$ (median $|T_m|$ over $m$ divisible by a narrow $k$, against $m$ divisible by none) is
$$0.791,\quad 0.776,\quad 0.807 \qquad (10^9,\ 10^{10},\ 10^{12}\ \text{held out}),$$
i.e. special $m$ are consistently **smaller**, by a stable factor $0.78$–$0.81$, and never larger.
`mech.py` gives the reason, and it is about K's formulation rather than about the sum: comparing each
narrow passage's true $|\sum_{x\in I}e(mu_x)|$ with the geometric-sum model, the aggregate ratio is
$1.044,\ 1.058,\ 1.059$ at $m=1,2,3$ and then collapses to $0.779,\ 0.524,\ 0.516,\ 0.586$ at
$m=4,5,7,8$, with worst per-passage error rising from $4.1$ to $624$–$915$ against passage lengths
$\approx100$. **$k\mid m$ cannot spike because $w$ stops representing the truth before any $k\mid m$
matters.** Writing $m^{\ast}$ for the largest $m$ at which the model holds to $15\%$ in aggregate,
$$m^{\ast} = 2,\ 2,\ 3,\ 4 \qquad\text{at } Y=10^{8},10^{9},10^{10},10^{12}.$$
My derived $m^{\ast}\asymp Y^{1/6}$ ($21.5$, $31.6$, $46.4$, $100$) is **refuted**. The overall
exponent $0.0753$ over four decades is nearer $1/12=0.0833$ — the size of $k_1$, the *lower* edge of
the narrow range, where passages are longest — than $1/6$; but four integer values cannot pin an
exponent and I record this as a reading, not a measurement.

**4. The low harmonics are suppressed, and exactly on the same range.** $|T_1|/\sqrt{|N|}$ has median
$0.0149$ over all nine $Y$ — **the $m=1$ harmonic is a factor $67$ below the noise floor**, not at it
— with $|T_1|,|T_2|,|T_3| = 5.6,\ 6.4,\ 2.2$ at one $Y$ against a floor of $312$. The range on which
$|T_m|<0.2\sqrt{|N|}$ is $2,2,2$ at $10^9$ and $3,3,3$ at $10^{10}$: **identical to $m^{\ast}$ at
$6$ of $6$ $Y$.** So the suppression *is* the geometric-sum cancellation — the Dirichlet kernel being
small — and beyond $m^{\ast}$ the model breaks and the sum goes to noise. One mechanism, two faces.
*Unregistered.*

**5. The block and $Y$ quantifiers do not break it.** P7 holds: a perfect square, a square plus one
and a highly composite $Y$ give $0.631$, $0.631$, $0.779$ of the random-$Y$ median of $T_1/Y^{1/3}$,
with floors $0.977$, $0.976$, $1.095$ — all *below* random, none near the $3\times$ falsifier.
(Registered in advance: §328's control point $10^{10}=(10^5)^2$ is itself a perfect square.)
**P6 fails by its letter and the fault is my statistic, not the blocks:** $T_1/Y^{1/3}$ is
$0.00250$, $0.000091$, $0.00081$ at $X_f=1.0,1.3,1.6$, a factor $27.5$ — but these are ratios of a
quantity that is essentially *zero*, so the ratio measures only how near zero each landed. The
meaningful block statistic, the floor, is $0.992$, $0.974$, $0.917$: stable to $8\%$. Under the
repaired statement of item 6 the block quantifier is safe; under the registered one the test was
meaningless. Section 344's $\beta\to1$ at the band top does **not** propagate to the harmonics.

**6. Verdict: (ii) refuted as stated, repairable, and 48 survives the repair.** K is false twice:
its $|m|^{-\delta}$ decay (item 2), and its weight, in which the left side is *written*, representing
the truth only for $|m|\le m^{\ast}=2$–$4$ (item 3). The repair is forced by the data and is
weaker in form but stronger in content:

> **Hypothesis K$'$.** There is $\varepsilon\ge0$ with $|T_m| \ll Y^{1/4+\varepsilon}$ uniformly in
> $Y$, in the block and in $m$, where $T_m=\sum_{x\in N}e(mu_x)$ is the true $m$-th harmonic.

**Point 48 survives.** Theorem N needs $\sum_m |T_m|/(\pi m)=o(Y^{1/3})$; K$'$ gives
$Y^{1/4+\varepsilon}\ln M$, which is $o(Y^{1/3})$ for any $M$ polynomial in $Y$. Measured, $W/Y^{1/3}$
is $0.3188$, $0.2513$, $0.1671$, and its scale law is **derived then confirmed**: $W\asymp Y^{1/4}$
forces $W/Y^{1/3}\asymp Y^{-1/12}$, predicted ratio $100^{-1/12}=0.6813$ from $10^{10}$ to $10^{12}$
against measured $0.6650$ — $2.4\%$. So the saving Theorem N requires is present with a factor
$Y^{1/12}/\log$ to spare, and it is square-root cancellation **in $x$** (over $|N|\asymp\sqrt Y$
points), not decay **in $m$**. K$'$ is the honest form of the project's analytic conjecture, and
§328's reduction constant $\asymp1/\delta$ disappears with it.

**7. Validation** ([`valid.py`](../gap/h302/valid.py), independent route — complex recurrence
$e(mu)=e((m-1)u)e(u)$ rather than main.py's trig). My $\sum_{x\in N}\psi(u_x)$ reproduces passlib's
narrow net to $7.1\cdot10^{-15}$ ($-17.4197004670$ both ways), and the harmonic expansion
$-\sum_m \mathrm{Im}(S_m)/(\pi m)$ converges on it: partial sums $-17.589$, $-17.015$, $-18.204$,
$-17.569$ at $M=10,10^3,5\cdot10^3,6\cdot10^4$, relative error $-0.86\%$ at $M=6\cdot10^4$. So the
$T_m$ measured here are the harmonics of the right object, and not of a reconstruction of it.

**8. The cheapest decisive test for K$'$**, in concrete terms. K$'$ is refuted by any $(Y,\text{block},m)$
with $|T_m| \ge Y^{1/4+c}$ for a fixed $c>0$. Since $\sup_{m\le M}|T_m|\asymp\sqrt{|N|\ln M}$ (item 2),
the test is to push $M$ past $|N|$ itself — $m$ up to $Y^{3/4}$, where the $e(mu_x)$ can no longer be
treated as independent across $x$ — and check whether $\max_m|T_m|/\sqrt{|N|}$ continues to track
$\sqrt{\ln M}$ or turns into a power. That is one pass per $m$ over $|N|$ points, so it is
$O(Y^{5/4})$ work at the honest scale and $O(Y^{3/4})$ on a subsample; the subsampled version is a
few minutes at $10^{10}$ and is where the next session should start.

**Clauses.** P1, P2, P3, P5, P7 hold; **P4 and P6 fail**, P4 twice (open and held-out scales), and
both failures are mine rather than the project's:
- **P4's literal wording is an empty set** — "$m\in[k_1,K_0]$ with no divisor in the narrow range" is
  unsatisfiable, since every such $m$ divides itself. I tested the repaired form (divisible by some
  narrow $k$ against by none) and report it as repaired. Its *substance* also failed: I registered a
  spike $2$–$100$ and the truth is $0.78$–$0.81$, because I reasoned from the weight's algebra
  without asking over what range of $m$ the weight is valid. **Same fault as the four other forks of
  this evening**: a quantity asserted from its shape instead of integrated.
- **P6 registered a ratio of a near-zero quantity**, which has no stable value; the derived scale I
  should have used is the floor, and under it the block quantifier is safe.
Held out, all six verdict predictions hold: H1 $0.990, 1.089, 0.798$; H2 $1.021, 0.997, 0.986$;
**H3 confirmed my stated expectation against my own registered band** ($S/G = 0.807, 0.862, 0.770$,
all below $1$); H4 $0.1639, 0.1672, 0.1671$ inside $[0.13,0.22]$ against the derived $0.171$;
H5 $|T_1| = 12.01, 7.91, 11.85$ against a floor of $983$; H6 $m^{\ast}=4\in[2,6]$.
Registered priors: fatal $0.10$, repairable $0.65$, survives $0.25$ — the outcome is the one I
gave $0.65$, but for a reason I had not listed (the weight's range of validity, not the $m$-decay).

**Owed.** $|T_1|$ is $0.95$–$12.01$ over nine $Y$, a within-scale spread of a factor $6.4$ at $10^9$
alone, so its growth cannot be read from these data: whether $|T_1|$ is $O(1)$, or a constant
$1.5\%$ of the floor, or something between, is **not** settled here, and item 4's factor $67$ is a
median and not a law. The $m^{\ast}$ exponent rests on four integers. And nothing here proves K$'$ —
it moves the conjecture to a form the data support, which is a repair and not a theorem.

**For §298's status line** (proposed; `notes/PLAN_GAP_25DEC.md` and `notes/PAPER_BARRIER_27DEC.md`
untouched): *48 is conditional on Hypothesis K$'$ — $|T_m|\ll Y^{1/4+\varepsilon}$ uniformly in $Y$,
block and $m$ — which is square-root cancellation in $x$ and is measured at its value at three
scales, with the Theorem N integral at $0.17$–$0.32$ of $Y^{1/3}$ and falling like $Y^{-1/12}$ as
derived. Hypothesis K as stated in §328 is refuted: there is no decay in $m$, and its weight
represents the sum only for $|m|\lesssim Y^{1/12}$.*
