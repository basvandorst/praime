## 357. The arithmetic behind $d^{\ast}\approx0.74\,\ell$, the carrier of the $+40\%$ off-diagonal: **the scale is the *local* Farey denominator $\gamma^{-1/3}$ and not $Y^{1/6}$ — proved by a block test that moves one and fixes the other — the bump is *not* geometric, and the condition is a divisor condition on $x(x+d)$, not a condition on $k$.** Section 354's directive, and my own derivation from it, wrote the near-coincidence condition as $\lVert d\beta\rVert$ small; that drops the $d^2\gamma$ term and hides the entire effect. The close pairs have $\lVert d^{\ast}\beta\rVert$ median $0.033$ — not small — while the **exact** first-order difference $\lVert Yd/(x(x+d))\rVert$ has median $0.0084$ against $0.2434$ for all pairs at the same $d$, a $29\times$ concentration rising to $174\times$ held out. $k$ plays no role (h312, registered $20{:}21{:}14$ UTC after the machinery check P0 and before every other run, verdict hashed before the held-out $Y$; [`../gap/h312/PREDICTION.txt`](../gap/h312/PREDICTION.txt), [`VERDICT_BEFORE_HELDOUT.txt`](../gap/h312/VERDICT_BEFORE_HELDOUT.txt), [`pl.py`](../gap/h312/pl.py), `od.py`, `scan.py`, `diag.py`, `mech.py`, `blocks.py`, `surr.py`, `heldout.py`, `heldout2.py`, `valid.py`, eight json)

**0. Machinery, verified before anything was registered (P0).** My own per-$x$ code
[`pl.py`](../gap/h312/pl.py) reproduces all six published h180/h280 figures at $Y=10^{10}$ exactly
($\mathrm{npass}=961$, narrow $956$, narrow net $-17.41970046697554$, narrow $\sum|B|=
636.5297847669748$, all-passage $786.8358777512076$, narrow rms $1.038876032783703$), and
[`od.py`](../gap/h312/od.py) reproduces §354 at $Y=10^8$, $M=2000$: $R=1.4170757$ (§354: $1.4171$),
$\mathrm{OD}=0.41708$ ($0.4171$), $d^{\ast}=31$ ($31$), $P=208$, mean $\ell=44.35$ (§350: $44.35$),
and Lemma PC closes at $\sum_d c_d=0.41492$ against $\mathrm{OD}=0.41708$, the residual being
$d>150$. §354's $d^{\ast}=71$ at $10^{10}$ and its spikes $0.01638,\,0.01106,\,0.00848$ are all
reproduced below. **The object is reproduced before any clause is registered** — the step §353's P6
was lost for omitting.

**1. $d^{\ast}$ is independent of $M$ (P1), so no kernel-resolution story can explain it.**
At $M=500,1000,2000,4000$: $d^{\ast}=31$ at $Y=10^8$, $49$ at $10^9$, $71$ at $10^{10}$ — the same
integer at every $M$ at every scale, zero movement. This kills in advance every explanation
involving the window width $1/M$, including the one I had derived (the window in $x$ where
$\lVert\cdot\rVert<1/M$ has width $1/(Md\gamma)$, equal to one lattice point at $d\approx1/(M\gamma)
=16.9$ at $Y=10^8$ — close to $31$, and provably irrelevant).

**2. The decisive scale test: $d^{\ast}$ tracks the local $W\asymp\gamma^{-1/3}$, not $Y^{1/6}$
(P2).** At **fixed** $Y=10^8$, over blocks $x\in(cX,2cX]$ for $c=1,2,4$, one has
$\gamma\asymp c^{-3}$ so $W\asymp c$ while $Y^{1/6}$ is constant
([`blocks.py`](../gap/h312/blocks.py)):

| $c$ | $N$ | $P$ | $\ell$ | $W$ | $d^{\ast}$ | $d^{\ast}/W$ | $d^{\ast}/\ell$ | $d^{\ast}/Y^{1/6}$ | $\mathrm{OD}$ |
|---|---|---|---|---|---|---|---|---|---|
| $1$ | $9225$ | $208$ | $44.35$ | $51$ | $31$ | $0.608$ | $0.699$ | $1.439$ | $0.4155$ |
| $2$ | $20000$ | $207$ | $96.62$ | $100$ | $61$ | $0.610$ | $0.631$ | $2.831$ | $0.3833$ |
| $4$ | $40000$ | $222$ | $180.18$ | $199$ | $113$ | $0.568$ | $0.627$ | $5.245$ | $0.4136$ |

$d^{\ast}/Y^{1/6}$ varies by a factor $3.6$; $d^{\ast}/W$ is stable to $7\%$. **So the scale is the
Farey–Voronoi denominator bound $W=\lfloor1.145\,\gamma_{\min}^{-1/3}\rfloor+2$, a local quantity,
and §354's reading "$d^{\ast}\asymp Y^{1/6}$" holds only because the two coincide on the standard
band.** $d^{\ast}/\ell$ moves by $11\%$ over the same blocks, so $d^{\ast}$ tracks $W$ **better than
$\ell$**, and the headline "$0.74\,\ell$" is the less accurate of the two descriptions. In the
$\gamma$-form, $d^{\ast}=0.72\,\gamma_{\min}^{-1/3}$ ($0.719,\,0.708,\,0.655$ over the blocks;
$0.719$ and $0.777$ at $Y=10^8$ and held out). $W$ is not a free code parameter: $k^2\gamma$ and the
typical $\lVert k\beta\rVert\asymp1/k$ balance at $k=\gamma^{-1/3}$, which is what the bound
expresses.

**3. Across $Y$ (P5, P6, P7)** ([`scan.py`](../gap/h312/scan.py), [`heldout.py`](../gap/h312/heldout.py)):

| | $10^8$ | $10^9$ | $10^{10}$ | $3656614969839$ **held out** |
|---|---|---|---|---|
| $N$ / $P$ / $\ell$ | $9225$ / $208$ / $44.35$ | $28846$ / $442$ / $65.26$ | $91637$ / $956$ / $95.85$ | $1828151$ / $6864$ / $266.34$ |
| $W$ | $51$ | $74$ | $108$ | $286$ |
| $d^{\ast}$ | $31$ | $49$ | $71$ | $193$ |
| $d^{\ast}/W$ | $0.608$ | $0.662$ | $0.657$ | $0.675$ |
| $d^{\ast}/\ell$ | $0.699$ | $0.751$ | $0.741$ | $0.725$ |
| $\arg\max_d\mathrm{clo}$ | $31$ | $49$ | $71$ | $199$ |
| spike over $2/M$ | $16.38$ | $11.06$ | $8.48$ | $3.40$ |
| $\rho_p$ (prime/composite) | $1.740$ | $1.604$ | $1.824$ | $1.673$ |

The held-out $Y$ has $c/x_0=1.501$, so it is outside §352's exposed family and is not a perfect
square. **P6 holds as registered** — $\arg\max\mathrm{clo}=\arg\max c_d$ exactly at all three open
scales — so the bump *is* a near-coincidence effect and not kernel oscillation. **P5 holds at all
three registered scales**: the top eight $c_d$ at $10^{10}$ are $71,79,61,59,73,67,53,83$, **every
one prime**, and seven of the held-out top eight are prime ($193,181,199,179,191,167,211$, with
$169=13^2$). Since $\lVert d\beta\rVert$ is not the operative condition (item 5), the prime bias is
*not* the $k\mid d$ effect I had in mind and is unexplained.

**4. The bump is not geometric (P3, P4)** ([`surr.py`](../gap/h312/surr.py), $Y=10^8$, seed
$20261227$). The directive's literal surrogate — retile the range with the same length
distribution at random positions — is **vacuous for this statistic**: $c_d$ depends only on the
sequence $u$, not on passage labels or positions, so relabelling changes it by exactly $0$. Two
surrogates do bear on the question.

- **S1**, $u'_x=u_x+\theta_{p(x)}\bmod 1$ with $\theta_p$ i.i.d. uniform per passage, keeping the
  within-passage structure exact: $\mathrm{OD}'=0.00129\pm0.00396$ over $20$ seeds (range
  $-0.0045$ to $+0.0094$) against the true same-passage share $0.00180$ — agreement at
  $0.13\sigma$ — and $\max_d c'_d\le0.00185$ against the registered bound $0.0101$. **The whole
  $+40\%$ is cross-passage phase**, confirming §354 by an independent route.
- **S2**, synthetic $u'_x=\theta_p+s_p(x-x_{p,0})\bmod1$ with the **real** lengths and the **real**
  per-passage slopes: $\mathrm{OD}'=0.2539,\,0.2542,\,0.2534$ — $61\%$ of the true $0.4155$ — but
  with $\arg\max_d c'_d=4$ on all three seeds, $d/\ell=0.090$, against my registered
  $[0.55,0.95]\cdot\ell$. **So lengths and slopes alone do generate a large off-diagonal excess, but
  at small $d$ — exactly where the true excess is absent** (§354: the share of OD from $d\le20$ is
  $0.0001,\,-0.0193,\,-0.0185$). The bump at $d^{\ast}$ therefore requires the true cross-passage
  phases and is not a property of the tiling.

**5. The arithmetic, and the error in my directive's algebra.** Near-coincidence was written as
$\lVert d\beta_x\rVert$ small, from $\alpha_{x+d}-\alpha_x\equiv-d\beta+d^2\gamma-\cdots$ with the
quadratic term dropped. At $d=d^{\ast}$ the two terms are the same size ($d^{\ast2}\gamma\approx
0.028$ at $Y=10^8$), so dropping it is fatal: for the close pairs $\lVert d^{\ast}\beta\rVert$ has
median $0.0327$ and $0.0205$ — **not small** — and the fraction inside $1/M$ is $0.000$. Keeping the
exact difference $D(x,d)=Yd/(x(x+d))$ instead ([`mech.py`](../gap/h312/mech.py)):

| | $10^8$ | $10^9$ | held out |
|---|---|---|---|
| median $\lVert D\rVert$, close pairs | $0.008404$ | $0.006146$ | $0.0014373$ |
| median $\lVert D\rVert$, all pairs at $d^{\ast}$ | $0.243448$ | $0.254705$ | $0.2500397$ |
| concentration | $29.0\times$ | $41.4\times$ | $174.0\times$ |
| fraction $\lVert D\rVert<1/M$: close / all | $0.053$ / $0.0014$ | $0.063$ / $0.0010$ | $0.192$ / $0.00099$ |
| mean $k$: close / all | $14.73$ / $14.18$ | $21.56$ / $20.86$ | $90.52$ / $78.75$ |
| $k\mid d^{\ast}$, close pairs | $0.013$ | $0.025$ | — |

So the operative condition is
$$\Bigl\lVert \frac{Yd}{x(x+d)}\Bigr\rVert \ \text{small},\qquad\text{i.e.}\qquad i\,x(x+d)\approx Yd
\ \text{for an integer } i,$$
a **divisor-type condition on $x(x+d)$** — the shape the project can already count (Theorem ND2 of
§293, Proposition R1 of §325) — and not a condition on the Farey denominator at all. $k$ is
unenriched at the open scales ($4\%$) and $k\mid d^{\ast}$ holds for $1.3$–$2.5\%$ of close pairs,
so **my own $k\mid d$ mechanism is refuted by the same measurement that confirms §354's refutation
of it.** Only $5$–$19\%$ of close pairs have $\lVert D\rVert$ inside $1/M$; the remainder is
supplied by the differences of $\mathrm{best}=k^2\gamma+\lVert k\beta\rVert$, which are functions of
the same $\beta$ and $\gamma$ and so are correlated with $D$ by construction — that correlation,
not any clustering of $D$ itself, is what lifts $\mathrm{clo}$ above its baseline, since the count
of $x$ with $\lVert D\rVert<1/M$ is $d$-independent both by derivation ($3/(4M\gamma)$, from $3d/4$
crossings of width $1/(Md\gamma)$) and by measurement ($0.0014,\,0.0010,\,0.00099$ against the
derived $2/M=0.001$).

**6. What it does to K$''$, and what does not follow.** §354's constraint is that any proof of
K$''$ must exhibit cancellation in $D_M$, i.e. use the arithmetic of $u_x-u_{x'}$. This section
names that arithmetic: at the scale $d\asymp\gamma^{-1/3}$ it is the near-integrality of
$Yd/(x(x+d))$. **Neither a proof nor a counterexample follows from a localisation**, and I claim
neither. Two facts bear on which way it leans, and they lean opposite ways: the spike **declines**
with $Y$ ($16.38,\,11.06,\,8.48,\,3.40$) while $\mathrm{OD}$ stays near $0.4$
($0.4155$ at $10^8$, $0.3543$ held out) and is block-stable ($0.3833$–$0.4155$), so the excess is
spreading rather than concentrating and there is no growing conspiracy — which is mildly favourable
to K$''$; but the concentration of $\lVert D\rVert$ **strengthens** with $Y$ ($29\times\to174\times$,
with the fraction inside $1/M$ rising $0.053\to0.192$), so the first-order term dominates more at
large $Y$, and the object a proof must estimate is becoming cleaner, not messier. K$''$'s status is
unchanged. $\mathrm{OD}=0.354$ at the held-out $Y$ is a fifth independent value of the $1.4$
constant ($R=1.354$).

**Clauses. P0, P1, P2, P3, P5, P6, P7 hold; P4 fails as registered.**
- **P4 fails by its band, and the failure is the finding.** I registered that if the bump were
  geometric, S2 would peak at $d/\ell\in[0.55,0.95]$; it peaks at $0.090$ on $3$ of $3$ seeds. The
  registered falsifier ("no maximum above $\tfrac13c_{d^{\ast}}$") is **not** met — S2's maximum is
  $0.0346$ — so the clause discriminates exactly as intended: a bump exists in the surrogate and it
  is in the wrong place. My registered prior of $0.35$ on "S2 reproduces the bump" was right.
- **P6 holds as registered but its held-out form misses.** `VERDICT_BEFORE_HELDOUT.txt` recorded
  "$\arg\max\mathrm{clo}=\arg\max c_d$ within $3$" for the held-out scale; the gap is $6$
  ($193$ against $199$, both prime). The registered falsifier ($>10$ at $2$ of $3$) is not met and
  the open-scale clause held at $3$ of $3$ with gap $0$, but the held-out expectation failed and is
  reported as a miss, not a pass.
- **Priors against outcome.** I registered $0.45$ "the bump is geometric", $0.35$ "arithmetic at the
  Farey scale", $0.20$ neither. The outcome is the middle one in its *scale* and none of them in its
  *content*: the scale is Farey ($\gamma^{-1/3}$, P2) but the arithmetic is a divisor condition on
  $x(x+d)$, while the $k$-mechanism I actually had in mind — the only reason I called it "Farey" —
  is refuted at $1.3\%$. Held-out expectations: $d^{\ast}/W\in[0.50,0.72]$ gave $0.675$;
  $\rho_p>1.15$ gave $1.673$; $\mathrm{OD}\in[0.25,0.55]$ gave $0.354$; the $\mathrm{clo}$ clause
  missed as above.

**Owed.** (i) The constant is **measured, not derived**: $d^{\ast}/W=0.57$–$0.68$ and
$d^{\ast}/\gamma_{\min}^{-1/3}=0.66$–$0.78$ over seven block/scale combinations, with no derivation
of why $0.7$ and not $0.3$ or $1$. The *scale* is pinned by P2; the *constant* is not.
(ii) The prime bias $\rho_p\approx1.6$–$1.8$ at four scales is unexplained, and the mechanism that
would have explained it ($k\mid d$) is refuted here. (iii) Why the spike declines $16.4\to3.4$ while
OD holds near $0.4$ is not explained. (iv) `mech.py` was run at $10^8$, $10^9$ and held out, not at
$10^{10}$. (v) The mild $15\%$ $k$-enrichment appears only at the held-out scale and is not
reproduced at the open ones, so it is reported and not tested. (vi) S2 shows the true phases
*cancel* at small $d$ where a ramp model predicts a large excess; that cancellation is a second
unexplained fact, and a more faithful surrogate than S2 would be needed to study it.
