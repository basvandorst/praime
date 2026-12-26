# h227 — point 49: the batch three-distance object, and the sub-piece barrier

Registered `PREDICTION.txt` 23:19:09 UTC 26 Dec 2026 (`REGISTERED.sha256`), before any run.
Scripts: `theory2.py` (band exponents, closed-form inner optimum), `ap.py` (AP structure, CF
sharing, merge tolerance, domain, exact `Fraction`), `verify.py` (independent symbolic
re-derivation, no shared code), `diag.py`, `theory.py` (superseded, kept for provenance).
Data: `theory.json`, `theory2.json`, `ap.json`.

## 1. The batch premise is false: consecutive sub-piece slopes do **not** share continued fractions

Section 268 (h225), idea 33, and my own P2 all rest on "the slopes of consecutive sub-pieces form
an arithmetic progression of common difference $2A\ell'$, so their continued fractions nearly
agree". The first half is exact; the second is wrong.

**Lemma 1 (proved, exact, `ap.py`).** Writing $t=i\ell'+s$ in $P(t)=At^2+Bt+C$,

$$P(i\ell'+s)=As^2+\alpha_i s+\beta_i,\qquad \alpha_i=B+i\delta,\quad \delta=2A\ell',\quad
\beta_i=P(i\ell').$$

Verified in `Fraction` arithmetic on four real degree-2 ladder pieces ($Y=10^{10},10^{12},10^{14}$;
$\theta=0.42,0.5$), **0 slope failures and 0 offset failures** of 400 sub-pieces each.
*Corollary, worth stating:* the batch of $m$ linear problems indexed by $(i,s)$ **reconstructs the
original quadratic location problem** $\{t<\ell:\|P(t)\|<1/M\}$. It is not a sub-problem one level
down; it is the same problem re-indexed, so no gain is available merely by re-indexing.

**Lemma 2 (proved, `verify.py` V3).** At the optimal $M$ (section 2 below) $\ell'=A_2^{-1/3}$ and
$\delta=2A_2\ell'=2\ell'^{-2}$, hence

$$\ell'\big/\delta^{-1/2}=\sqrt2\quad\text{exactly.}$$

Measured $1.3952,\ 1.4142,\ 1.2317,\ 1.4098$ on the four pieces. Two slopes differing by $\delta$
can agree only while convergent denominators stay below $\asymp\delta^{-1/2}=\ell'/\sqrt2$, while
the sub-problem needs the expansion to depth $\ell'$: **the ceiling on sharing falls short of the
requirement by exactly $\sqrt2$** — tight by construction, as the registered reading said.

**But the realised sharing is far below even that ceiling (P2 fails).** Median number of shared
leading partial quotients between $\alpha_i$ and $\alpha_{i+1}$ is **1** (2 on the $\theta=0.42$
piece), and the median of (largest shared convergent denominator)$/\ell'$ is
$0.0217,\ 0.0100,\ 0.2000,\ 0.0047$ against my registered $[0.3,3]$. Continued fractions are not
continuous in the slope: a perturbation of $10^{-4}$ destroys the expansion at depth $\gg1$. So
levers (a) and (b) of the directive — "perturb the Ostrowski digits", "reuse $\alpha_0$'s
three-distance structure with a correction $i\delta$" — have no foothold in the data.

**Lemma 3 (proved, and lever (c) with it).** Merging $w$ consecutive sub-pieces leaves the
quadratic residual $A(w\ell')^2=w^2/M$: measured residual$/(w^2/M)=0.9734,\ 1.0000,\ 0.8345,\
0.9938$, **independent of $w$** for $w=1,2,4,8$ (that $w$-independence *is* the content). The
tolerance is violated quadratically in the block width, so no hierarchical emptiness certificate
over $w\ge2$ sub-pieces is admissible at tolerance $1/M$ — merging $w$ of them simply *is* taking a
sub-piece $w$ times too long.

## 2. The sub-piece barrier: $Y^{1/3}$ at every scale, for every degree, for every batch

Let $A_2=Y/x^3$ be the second-derivative scale (the same for every outer degree $d$, since it is
$f''/2$ of $Y/x$). Two facts, derived independently in `verify.py` with no shared code:

**(i) Domain (V1).** $\ell'=(A_2M)^{-1/2}$ and $M\ge1$ force $\ell'\le A_2^{-1/2}$, so
$\ell'\ge1\iff x\ge Y^{1/3}$. Measured $\ell'(M{=}1)=1.0000$ at $\theta=1/3$ for
$Y=10^8,10^{10},10^{12}$ alike, $0.398$ and $0.251$ at $\theta=0.30$, $6.30$ and $15.85$ at
$\theta=0.40$. **The sub-piece method cannot operate below $x=Y^{1/3}$** — exactly where the $d=1$
Farey cell also reaches length 1.

**(ii) Flat per-scale cost (V2), the decisive identity.** Where it does operate, the three terms
$M$, $\ell/M$, $m=\ell\sqrt{A_2M}$ are balanced at

$$M=\ell'=A_2^{-1/3}=x/Y^{1/3},\qquad
(\text{pieces at the scale})\times(\text{per-piece cost})=\frac{x}{M}=x\,A_2^{1/3}=Y^{1/3},$$

**independently of $d$ and of $x$**, because $A_2^{1/3}=Y^{1/3}/x$ cancels $x$ exactly. Numerically
$x/M_{\rm opt}=464.2$ at $Y=10^8$ for $\theta=1/3,2/5,1/2$ alike; $1.000\cdot10^4$ at $10^{12}$;
$2.154\cdot10^5$ at $10^{16}$ — identical across $\theta$ to four digits. The optimiser agrees:
over the 68 $(d,\theta)$ pairs with $d=2,3,4,5$, $\theta\in[0.26,0.5]$ at which the sub-piece
optimum (not the degenerate scan branch) binds, $\max|{\rm total}-1/3|=3.3\cdot10^{-9}$ (P4 holds;
the deviations in `theory.json` are all the scan branch, all negative, and are scales below the
domain).

**Theorem 1 (sub-piece barrier).** Under the sub-piece architecture — approximate $Y/x$ by a
degree-$d$ polynomial on pieces, linearise on sub-pieces to tolerance $1/M$, locate each
sub-piece's near-integer points by the polylog linear primitive, however the $m$ sub-problems are
batched — the band total is $\asymp Y^{1/3}\log Y$ for **every** $d\ge2$ and **every** batch cost
$m^{1-\eta}$, $\eta\in[0,1]$, a free batch included. Proof: scales $x<Y^{1/3}$ are outside the
domain by (i) and cost $\asymp Y^{1/3}$ by direct evaluation; scales above cost exactly $Y^{1/3}$
each by (ii), and there are $\asymp\log Y$ of them. $\square$

The corrected band optimiser (`theory2.py`, which also chooses the cut $z$ properly, unlike my
first version) returns $1/3$ at $d=2,3,4,6,10,20$ for $\eta=0,0.1,0.2,0.25,0.3,0.4,0.5,0.7,0.9,1.0$
alike — flat in both arguments — and $3/8$ at $d=1$.

**So the directive's quantitative target was wrong, and so was P6.** The batch does not need to buy
$\ell^{1/4}$; it cannot help at any strength, because what binds at the dominant scale is the
*domain*, not the cost. My registered $\eta_{\min}(d=3)\in[0.12,0.17]$ is refuted: there is no
$\eta_{\min}$.

## 3. What a locator outside the architecture would give (P5 holds)

Dropping the sub-piece term and its domain constraint — a hypothetical locator of cost $\ell^{1/2}$
with no linearisation — the band total is top-dominated at

$$Y^{\frac{1+cd}{2(d+1)}}\Big|_{c=1/2}=Y^{\frac{2+d}{4(d+1)}}
=Y^{3/8},\ Y^{1/3},\ Y^{5/16},\ Y^{3/10},\ \dots\to Y^{1/4},$$

confirmed symbolically (V5) and by the optimiser at $d=1,2,3,4,6,10,20$ (dominant scale
$\theta=1/2$ in every case, measured $=$ closed form to six decimals). **Degree therefore does help
— but only for a locator that does not linearise**, and $d=2$ is exactly the break-even case
$1/3$, which is why the $d=2$ rung could never have beaten Euclid even with a perfect batch. The
brief's guess "no degree ever helps" is right for this architecture (Theorem 1) and wrong in
general (this section).

## 4. Where the $Y^{1/3}$ comes from, in one line

$x\,A_2(x)^{1/3}=Y^{1/3}$ identically. The cube root of the second derivative cancels the band
position, so **$Y^{1/3}$ is the scale at which the second difference of $Y/x$ reaches 1** — the
same boundary at which the $d=1$ Farey cell reaches length 1, and (section 234 onward) the same
$K_0$-type scale the analytic side keeps paying. Any method that linearises over stretches of at
least one integer inherits it; escaping it requires handling $x<Y^{1/3}$, i.e. the region where
consecutive values of $Y/x$ differ by more than the tolerance, by arithmetic rather than
approximation.

## 5. Registered scoring, strictly

* **P1 holds** — exact AP of slopes and offsets, 0 failures, four pieces.
* **P2 fails** — median shared partial quotients 1–2 and median $q/\ell'$ $0.005$–$0.2$, against my
  $[0.3,3]$. The $\sqrt2$ ceiling (Lemma 2) holds, but the realised sharing is far below it: less
  structure than predicted, which kills levers (a) and (b) outright.
* **P3 holds** — merge residual $=w^2/M$, ratio $0.83$–$1.00$ and $w$-independent.
* **P4 holds** — $3.3\cdot10^{-9}$ over 68 scales, and exactly in closed form.
* **P5 holds** — $(2+d)/(4(d+1))$, symbolically and numerically.
* **P6 fails** — no $\eta$ helps at any $d\ge2$; the obstruction is the domain, not the cost. Fails
  in the direction that strengthens the barrier and makes the batch route moot.
* **P7 holds as stated** — I shipped no locator and report no miss rate: with Theorem 1 proved, a
  batch locator cannot change the exponent, so building one would have been effort against a
  question already answered. That is a *decision*, not a verified algorithm, and is marked so.

**Own errors recorded.** (a) My first `theory.py` took the band total as a max over scales from
$\theta=1/(d+2)$ without optimising the cut $z$, which conflated the scan regime with the ladder
and produced an incoherent $\eta$ bisection ($\eta_{\min}=0$ for $d=3,6$ and none for $d=4,10$);
`theory2.py` fixes it by minimising over $z$. (b) That same first version was also too slow
(a 200001-point grid per call), killed after 120 s. (c) `diag.py` showed the apparent $0.073$
violation of P4 was entirely the scan branch, not a counterexample.

## 6. What is left for 49

The ladder's remaining content is unchanged in kind but now precisely located: a locator for the
near-integer points of a degree-2 piece that **does not linearise**, hence works below $Y^{1/3}$,
at cost $\ell^{1/2-\varepsilon}$ or better. By h223's identity the target set is squares in a short
interval modulo $4Aq$ with the root in a short AP; Coppersmith is refuted at its premise there
(h223), continued-fraction sharing is refuted here, and hierarchical merging is refuted here. What
has not been tried is the arithmetic of that square condition itself — the quadratic sieve's
search — in the regime $N\ll q$.
