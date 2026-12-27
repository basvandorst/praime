## 358. Can a *signed* counting argument prove K$''$ — the one route section 354 left open? **No: keeping the kernel's sign is worth exactly a factor $1.95$ and no power, because for an upper bound only the positive part of $D_M$ is needed and that is half the absolute mass. Counting therefore settles K$''$ only for $M\gtrsim\lvert N\rvert$, where section 355 already measured it to be trivial. But the directive's second question has the opposite answer to the one my own registered test gives: the arithmetic-progression decomposition is useless with the Farey-rounded step $-j/k$ (model and residual each $\approx20\times$ the target, cancelling to the measured $1.4$) and *faithful* with the exact step $-\beta=-\{Y/x^2\}$, which reduces K$''$ to a statement carrying no $k$, no $j$ and no weight $w$ — unregistered, three scales, and the lead this section hands on.** Side result, against my own registration: §354's $\lvert N\rvert^2(1+\ln M)$ is the *envelope* $\sum\min(M,1/(2\lVert t\rVert))$ and not $\sum\lvert D_M\rvert$, whose law is $\lvert N\rvert^2[(2/\pi^2)\ln(4M/\pi)+0.74]$ — a factor $3.5$ smaller, and still losing (h313, registered $20{:}19{:}54$ UTC before any run of `main.py`, verdict hashed before the held-out $Y$ was drawn; [`../gap/h313/PREDICTION.txt`](../gap/h313/PREDICTION.txt), [`VERDICT_BEFORE_HELDOUT.txt`](../gap/h313/VERDICT_BEFORE_HELDOUT.txt), [`pl.py`](../gap/h313/pl.py), `main.py`, `oct.py`, `diag.py`, `lowm.py`, `fit.py`, `beta.py`, `heldout.py`, seven json)

**0. Machinery, verified before registering (P0).** My own per-$x$ code
[`pl.py`](../gap/h313/pl.py), written to `passlib.py`'s definitions and importing nothing from it,
reproduces **all six** published h180/h280 figures at $Y=10^{10}$: $\mathrm{npass}=961$, narrow
$=956$, narrow net $-17.41970046697554$, narrow $\sum\lvert B\rvert=636.5297847669748$, all-passage
$786.8358777512076$, narrow rms $1.038876032783703$. It also reproduces §353's suppression
($\lvert T_1\rvert/\sqrt{\lvert N\rvert}=0.0243$ at $10^8$, $0.0152$ at $10^{10}$, against §353's
$1$–$3\%$) and §342's finding that passages are not all $x$-intervals ($78$–$84\%$ are), so the
model of item 3 is built on maximal $x$-**runs**, not on passages. Within a run the step agrees with
$-j/k$ to $5.1\cdot10^{-4}$ ($10^8$) and $1.7\cdot10^{-4}$ ($10^{10}$).

**1. Lemma PC reproduced, and §354's absolute mass corrected (P1 holds, P2 fails).** The identity
$\sum_{m\le M}\lvert T_m\rvert^2=\sum_{x,x'}D_M(u_x-u_{x'})$ reproduces to relative
$3.20\cdot10^{-15}$, $2.43\cdot10^{-15}$, $4.37\cdot10^{-15}$ and $8.57\cdot10^{-15}$ held out.

But $A(M)=\sum_{x\ne x'}\lvert D_M\rvert$ is **not** $\lvert N\rvert^2(1+\ln M)$: measured
$A/(\lvert N\rvert^2(1+\ln M))=0.29332,\,0.28808,\,0.27691$. §354's confirmed quantity is the
*envelope* $L(M)=\sum\min(M,1/(2\lVert t\rVert))$, which dominates $\lvert D_M\rvert$ but is
$3.5\times$ larger, because $\lvert\sin((2M+1)\pi t)\rvert$ averages to $2/\pi$ rather than $1$.
Derived: with the differences equidistributed at density $\lvert N\rvert^2\,dt$,
$$\frac{A(M)}{\lvert N\rvert^2}\;=\;\frac{2}{\pi^2}\ln\frac{4M}{\pi}\;+\;c_0 ,$$
the coefficient $2/\pi^2=0.2026$ **derived** (mean of $\lvert\sin\rvert$ times
$\int dt/\sin\pi t$) and confirmed by the consecutive differences $0.241$ and $0.192$; $c_0=0.74$ is
**fitted** on the three open scales.

| | $10^6$, $M{=}200$ | $10^7$, $M{=}400$ | $10^8$, $M{=}1000$ | $3\,191\,165\,873$ **held out**, $M{=}1000$ |
|---|---|---|---|---|
| $\lvert N\rvert$ | $944$ | $2803$ | $9225$ | $51\,586$ |
| $A/\lvert N\rvert^2$ measured | $1.8474$ | $2.0141$ | $2.1898$ | $2.1518$ |
| $A/\lvert N\rvert^2$ derived | $1.8626$ | $2.0031$ | $2.1888$ | $2.1888$ |
| $R=\sum_{m\le M}\lvert T_m\rvert^2/(M\lvert N\rvert)$ | $1.2028$ | $1.4541$ | $1.4785$ | $1.4160$ |

The law holds to $0.8\%$, $0.5\%$, $0.005\%$ across a fivefold range of $M$, and to $1.7\%$ at a
held-out $Y$ **$340$ times larger** than the scale $c_0$ was fitted at. $R$ lands inside §§354/355's
$1.26$–$1.52$ at three of four scales; $Y=10^6$ gives $1.2028$, slightly below that range and in the
direction that favours K$''$.

**2. Proposition SC (the price of the sign), and the answer to the directive.** For an **upper**
bound on $\mathrm{OD}(M)=\sum_{m\le M}\lvert T_m\rvert^2-M\lvert N\rvert$ only the positive part of
the kernel is needed: $\mathrm{OD}\le\sum_{x\ne x'}D_M^{+}$. So the exact price of "keeping the
sign" is the positive-mass fraction $\rho^{+}=\sum D_M^{+}/A$.

| | $10^6$ | $10^7$ | $10^8$ | **held out** |
|---|---|---|---|---|
| $\rho^{+}$ (derived $\approx(1+1/(1+\ln M))/2$) | $0.5116$ | $0.5161$ | $0.5118$ | $0.5019$ |
| $L^{+}=\sum D_M^{+}/(M\lvert N\rvert)$ | $4.46$ | $7.28$ | $10.34$ | $55.71$ |
| $L^{+}\big/(\lvert N\rvert/M)$ | $0.945$ | $1.039$ | $1.120$ | $1.080$ |
| $C=A/\lvert\mathrm{OD}\rvert$ | $43.0$ | $31.1$ | $42.2$ | $266.8$ |

> **Proposition SC.** Any bound on $\mathrm{OD}(M)$ obtained by estimating the kernel pointwise and
> then counting — i.e. of the form $\mathrm{OD}\le\sum_{x\ne x'}\Phi(u_x-u_{x'})$ with $\Phi\ge D_M$
> pointwise — is at best $\sum D_M^{+}=(0.51\pm0.01)\,A(M)$, and
> $$\sum_{x\ne x'}D_M^{+}\;\approx\;\lvert N\rvert^2 ,\qquad\text{i.e.}\qquad
> \frac{\sum D_M^{+}}{M\lvert N\rvert}\;\approx\;\frac{\lvert N\rvert}{M}\;=\;\frac{Y^{1/2}}{M}.$$
> **Keeping the kernel's sign improves §354's absolute-value bound by exactly the factor
> $1/0.512=1.95$ and by no power.** The resulting bound beats the trivial $M\lvert N\rvert^2$ by a
> factor $\asymp M$ and misses the target $M\lvert N\rvert Y^{\varepsilon}$ by $\asymp\lvert
> N\rvert/M$; it reaches the target only at $M\gtrsim\lvert N\rvert\asymp Y^{1/2}$ — precisely where
> §355 measured $R_{\rm oct}\to1$ and K$''$ holds for free. **So a counting argument proves K$''$
> exactly in the range where K$''$ is trivial, and nowhere else.**

$\rho^{+}\approx\tfrac12$ is also the equidistribution value, so $\rho^{+}$ is not a detection
statistic and was registered as a deterministic property of the kernel; it is nonetheless not
invariant under the null in the direction that matters, since a set placing its near-coincidences on
the negative lobes would give $\rho^{+}\ll\tfrac12$ and open the route. It does not: the
registered falsifier $\rho^{+}<0.30$ is missed by a factor $1.7$ at four scales.

**3. The registered test: with the Farey-rounded step the decomposition is useless (item 2, P6).** On each run, $u$ is an arithmetic
progression of step $\theta_r=-j_r/k_r$ (item 0), so the exact decomposition is
$T_m=G_m+E_m$ with $G_m=\sum_r e(mA_r)\sum_{i<L_r}e(mi\theta_r)$. Over the octave
$m\in(1024,2048]$, writing $r_\bullet$ for the octave mean square divided by $\tfrac{M}{2}\lvert
N\rvert$:

| | $10^8$ | $10^9$ | $10^{10}$ | **held out** |
|---|---|---|---|---|
| $r_T$ | $1.3491$ | $1.3702$ | $1.4196$ | $1.3917$ |
| $r_G$ | $19.3174$ | $19.2894$ | $21.3517$ | $20.5689$ |
| $r_E$ | $20.5381$ | $20.2734$ | $22.8653$ | $21.9040$ |
| $r_G$ derived | $20.245$ | $19.085$ | $20.630$ | — |

**Model and residual are each $\approx14\times$ the target, and the truth is their near-total mutual
cancellation.** There are therefore no "endpoint terms" whose cancellation could be exhibited: the
decomposition destroys exactly the cancellation a proof would need. The size is derived, not fitted
— averaging $\lvert\sum_{i<L}e(mi\theta)\rvert^2$ over $m\bmod k$ gives $L^2/k+(k^2-1)/(12k)$, so
$$r_G\;\approx\;\frac{\sum_r\bigl(L_r^2/k_r+(k_r^2-1)/(12k_r)\bigr)}{\sum_r L_r},$$
which matches to $5\%$, $1\%$, $3.5\%$ and is **scale-free** ($\max/\min=1.107$) because $L\asymp
k\asymp Y^{1/6}$. The $L^2/k$ term is $99.8\%$ of it and is carried by the longest runs: at
$Y=10^8$ the single largest contributes $76\,161$ of $\sum_r L_r^2/k_r$ against $\sum_r L_r=9225$,
i.e. **one run is $41\%$ of $r_G$**.

Within the registered model the failure is not confined to large $m$ ([`lowm.py`](../gap/h313/lowm.py)): $r_G/r_T$ is
$3.36$ and $1.27$ on $(1,2]$, then $14.79$, $21.90$, $13.59$, $13.06$ at $10^8$ and $37.30$,
$21.86$, $33.07$, $16.05$ at $10^{10}$ on $(2,4],(4,8],(16,32],(128,256]$. **The AP decomposition is
mean-square-faithful only for $m\le2$**, which carries under $1\%$ of $W$ (§350 item 6) — matching
§353's pointwise collapse at $m\ge4$ from the mean-square side, and consistent with §350 item 2,
whose median $\lvert f''\rvert\ell^2=1.21\,mY^{-1/6}$ already exceeds $1$ for every run once
$m\gtrsim0.85\,Y^{1/6}$ ($=18$ at $10^8$, $39$ at $10^{10}$). **So §350's horn-(a)/(b) dichotomy
survives passage to mean square**: for $m\le m^{\ast}$ the decomposition reduces K$''$ to K in mean
square, and above it the decomposition is not faithful at all.

**3a. Unregistered, and it reverses the reading of item 3: the step is the whole story.** P6 fixed
the step at the Farey value $-j_r/k_r$ because that is the progression §355 describes and the one
K's weight $w_{m,k}(j)$ encodes. A least-squares AP fit per run shifts the step by a median
$1.26\cdot10^{-4}$ ($10^8$) and $2.27\cdot10^{-5}$ ($10^{10}$) — and at $m\approx1500$ that shift is
$0.13$–$0.26$ of a turn, which is the entire failure. The shift is not a fitted artefact: it is the
Farey approximation error $\beta-j/k$, median $4.01\cdot10^{-5}$, $1.67\cdot10^{-5}$,
$7.09\cdot10^{-6}$, and replacing the step by the **exact** $-\beta=-\{Y/x^2\}$ at the run's
midpoint (integer remainders, no fitting) gives, with $r_T$ beside it:

| step | $m\in(4,8]$ | $m\in(128,256]$ | $m\in(1024,2048]$ |
|---|---|---|---|
| $r_T$ | $0.3986,\ 0.3944,\ 0.5134$ | $1.4942,\ 1.5049,\ 1.2365$ | $1.3491,\ 1.3702,\ 1.4196$ |
| $r_G$, step $-j/k$ | $8.73,\ 13.41,\ 11.22$ | $19.52,\ 19.96,\ 19.84$ | $19.32,\ 19.29,\ 21.35$ |
| $r_G$, step $-\beta$ | $14.01,\ 15.90,\ 27.52$ | $1.81,\ 5.04,\ 6.69$ | $0.8411,\ 2.8749,\ 1.2704$ |

($Y=10^8,10^9,10^{10}$ in each cell.) At the octave carrying the weight the exact-$\beta$ model is
within a factor $0.62$, $2.10$, $0.89$ of the truth — **faithful** — where the Farey-rounded model is
out by $14$–$15$. **So item 3's finding is a fact about the Farey rounding, not about AP
decompositions**, and my verdict line "the decomposition destroys the cancellation" is false as
stated; it holds only for the step K's weight encodes. Three cautions, because this is the part a
later session will want to use: it was **never registered**, so it is an exploration and not a test;
at $(128,256]$ the ratio $r_G/r_T$ *rises* with $Y$ ($1.21$, $3.35$, $5.41$), which if it continued
would kill the reduction; and at $(4,8]$ the $\beta$ model is worse than useless ($35$–$54\times$),
since neither model reproduces §347's suppression. What it suggests, as a target for a registered
run rather than a claim:

> **K$'''$ (proposed, unproved, untested as such).** $\sum_{m\sim M}\bigl\lvert\sum_r e(mA_r)\,
> \mathrm{geo}(L_r,m\beta_r)\bigr\rvert^2\ \ll\ M\lvert N\rvert Y^{\varepsilon}$, where
> $\beta_r=\{Y/x_r^2\}$ and $\mathrm{geo}(L,\theta)=\sin(\pi L\theta)/\sin(\pi\theta)$.

Its interest is what it does **not** contain: no $k$, no $j$, no $w_{m,k}(j)$. §343's fatal
obstruction was the total variation of $w$, which exists only because the step is rounded to a Farey
fraction; a statement in $\beta$ alone is not obviously subject to it. Whether K$'''$ implies K$''$
is exactly the faithfulness question above, measured at three scales and registered at none.

Two tensions I should name rather than leave for a reader to find. **(i)** §357, landing while I
worked, shows that for the *pair* condition the exact first-order difference $\lVert
Yd/(x(x+d))\rVert$ is the right object and $\lVert d\beta\rVert$ hides the effect by dropping the
$d^2\gamma$ term. K$'''$ treats a run as an exact AP in $\beta$ and so drops the same $\gamma$
term; that §357 finds it fatal for the pair condition is a reason to expect K$'''$ to need a
curvature correction, and a reason not to call item 3a a reduction. **(ii)** §350 item 2's criterion
$\lvert f''\rvert\ell^2 = 1.21\,mY^{-1/6}$ exceeds $1$ for every run once $m\gtrsim0.85\,Y^{1/6}$
($18$ at $10^8$, $39$ at $10^{10}$), so at $m\sim1500$ the within-run curvature is nominally large —
yet the $\beta$ model is faithful there in mean square. Faithfulness in mean square over an octave is
a weaker demand than pointwise accuracy, so there is no contradiction, but the gap between the two is
unexplained and is the first thing a registered follow-up should pin down.

**4. What this closes, and what it does not.** Closed: every bound that majorises $D_M$ pointwise and
then counts pairs, signed or not. Not closed, and stated so it is not over-quoted: (i) a bound on
$\sum_{(x,x')\in C}e(m(u_x-u_{x'}))$ over an arithmetically defined class $C$ — that is an
exponential-sum bound, not a count, and is where §354's "arithmetic of the differences at the Farey
scale $d^{\ast}\approx0.74\ell$" lives; (ii) a majorant $\Phi\ge D_M$ whose own pair sum is
*evaluated* rather than counted — but expanding $\sum\Phi=\sum_h\hat\Phi(h)(\lvert
T_h\rvert^2-\lvert N\rvert)$ reinstates the $\lvert T_h\rvert^2$ one started from, which is the
large sieve and is already dead by §350 item 5. **Together with §354 this is a complete barrier for
counting: a proof of K$''$ must bound an exponential sum, not count pairs.** Item 3a says which
exponential sum to try: the one in $\beta$, not the one in $j/k$.

**5. Status line for point 48** (proposed; `notes/PLAN_GAP_25DEC.md` and
`notes/PAPER_BARRIER_27DEC.md` untouched): *48 is conditional on K$''$. Counting routes are now
closed completely: by §354 no absolute-value bound works, and by Proposition SC keeping the kernel's
sign buys exactly $1.95$ and leaves a loss of $\asymp Y^{1/2}/M$, so counting settles K$''$ only for
$M\gtrsim\lvert N\rvert$ where it is trivial. The arithmetic-progression decomposition of the
passage sums is mean-square-faithful only for $m\le2$ **when the step is the Farey fraction
$-j/k$**; with the exact step $-\{Y/x^2\}$ it is faithful at the octaves carrying the weight
(factor $0.62$–$2.10$ at $m\sim1500$ over three scales, unregistered), which proposes K$'''$ — a
mean square with no $k$, no $j$ and no weight $w$, and so not obviously subject to §343's
total-variation obstruction. K$''$ itself is confirmed a fourth time, $R=1.20$–$1.48$ over four
further $Y$ including one held out.*

**Clauses. P1, P4 and the scale-free and $r_E$ halves of P6 hold; P2, P3, P5 and P6's $r_G$ band
fail; the held-out $C$ band fails.** Four of five failures are one fault, and it is the fault this
project keeps logging.
- **P2 fails, falsifier met** ($0.277$–$0.293$ against $[0.90,1.12]$): I asserted §354's envelope
  law for a different quantity instead of integrating $\lvert D_M\rvert$. The corrected law's log
  coefficient is derived and held out to $1.7\%$.
- **P3 fails, falsifier met at two of three** ($1.446$, $0.634$, $0.579$ against $[1.6,4.5]$) —
  entirely P2's normalisation; re-normalised by the corrected law the statistic is $1/c=4.93$,
  $2.20$, $2.09$.
- **P5 fails** ($L^{+}\ge5$ fails at $10^6$ with $4.46$; $L^{+}/$derived $=0.253$–$0.268$ against
  $[0.8,1.3]$), again P2's normalisation. Substance holds: $L^{+}\approx\lvert N\rvert/M$ to
  $12\%$ at four scales.
- **P6's $r_G$ band fails** ($19.3$–$21.4$ against $[1.2,8]$) while its *formula* matches to
  $1$–$5\%$: I substituted the **mean** $L$ and $k$ into a sum dominated by its tail, where one run
  carries $41\%$. **A mean asserted from a shape instead of integrated against the distribution** —
  §338's P8, §340's P1/P6, §344's P1, §347's P4, §352's P5, §353's P6, §354's P4, and now this,
  committed after I had written the warning into my own prediction file. **And a second fault of a
  different kind, the worse one:** P6 registered a single model — the Farey-rounded step — and I drew
  a general conclusion from it. Item 3a shows the step was the whole question, so the registered test
  answered a narrower question than the one the directive asked, and I would have reported the
  opposite verdict had I not checked my own owed item before committing.
- **The held-out $C$ band fails** ($266.8$ against the $[25,50]$ I recorded in
  `VERDICT_BEFORE_HELDOUT.txt`): I took the band from the open scales' *values* without carrying the
  derived scaling $C\asymp\lvert N\rvert/(cM)$, and $\lvert N\rvert$ is $5.6\times$ larger there.
  The derived form gives $268.8$ against $266.8$ measured — **$0.8\%$**. Same fault, second instance
  in one run.
- Held out, every clause I wrote down before drawing $Y$ holds except that $C$ band:
  $\rho^{+}=0.5019\in[0.45,0.65]$, $r_G=20.57\in[17,24]$, $r_E=21.90\in[18,26]$,
  $r_T=1.3917\in[1.15,1.55]$. Registered priors: verdict (iii) at $0.72$ — upheld; $\rho^{+}$ in
  band at $0.90$ — upheld; $r_E\ge1$ at $0.75$ — upheld.

**Owed.** (i) $c_0=0.74$ is fitted, not derived; only the log coefficient is proved. (ii) Proposition
SC is a statement about pointwise majorants and is *measured*, not proved, in its constant
$\rho^{+}\approx0.512$ — the derivation gives $0.55$–$0.57$, a $9\%$ discrepancy I have not
explained. (iii) The pair sums are computed where all pairs can be formed ($\lvert N\rvert\le
5.2\cdot10^4$); at larger $Y$ nothing here is tested. (iv) **Closed during the run, and it is item 3a:** the least-squares fit and the exact
$-\beta$ step both reduce $r_G$ from $\approx20$ to $\approx1$ at $m\sim1500$, so $r_G\approx20$
is a fact about the Farey step alone. (v) K$'''$ is measured at three scales, at one octave, with
no registration, no held-out scale and a ratio that rises with $Y$ at $(128,256]$; it is a target,
not a finding, and should not be quoted as a reduction of K$''$ until a registered run says so.
(vi) Whether the $-\beta$ model's faithfulness survives at $m\lesssim m^{\ast}$ is answered in the
negative here and not explained — neither model reproduces §347's suppression.
