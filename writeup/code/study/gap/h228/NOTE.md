# h228. Do the signed fragment sums cancel between the $\beta'$-classes?

Registered 23:22:47 UTC 26 Dec 2026 ([`PREDICTION.txt`](PREDICTION.txt), [`REGISTERED.sha256`](REGISTERED.sha256)),
before any run. Held-out scale $10^{13}$ registered in P6 and run last.
Scripts: [`cls.py`](cls.py) (class sums per $Y$), [`analyse.py`](analyse.py) (metrics),
[`law.py`](law.py) (per-fragment law, permutation null, identity).
Data: `c1e10.json`, `c1e12.json`, `c1e13.json`, `l1e10.json`, `l1e12.json`, `l1e12_k5.json`,
`l1e10_mine.json`, `l1e13.json`, `ana.json`.

## 1. The question and the objects

Section 269 left 48's elementary side as: $\Theta(Y^{1/4})$ fragments of length $\Theta(Y^{1/6})$,
absolute total $\Theta(\mu)$, no logarithm, each fragment a coherent-or-anticoherent sawtooth block
whose constant is fixed by the class $j_0/k_0$ its $\beta'$ sits beside. Its closing line names the
cheapest next test: **do the signed class sums cancel against each other at a fixed $Y$** — the
coherent $0/1$ class against the anticoherent $1/2$, $1/3$?

Objects as in section 269, reused without change: block $x \in (X, 2X]$, $X = \lfloor\sqrt{Y}\rfloor/2$,
random $Y$ on a $20$ % window, narrow set $k > 0.44\gamma^{-1/6}$, maximal contiguous runs,
fragment $=$ run with $n_{\rm pass} = 1$. For a fragment of length $\ell$,
$B = \sum_{h<\ell}\psi(c + h\theta)$ with $\theta \equiv -\beta' \pmod 1$.
Class $=$ nearest $j_0/k_0$ with $k_0 \le 3$ (h226's `split_beta.py` convention), robustness at $k_0 \le 5$.
$S_c(Y) = \sum_{\text{class }c} B$, $S_{\rm tot}(Y) = \sum_c S_c(Y)$.

## 2. Derivation, registered before any run (item 3)

Over $c$ uniform, $E_c[B] = 0$ termwise, so **every class has a mean-zero signed sum**: between-class
cancellation cannot be a mean effect, only a covariance effect. (Measured: $|t| \le 1.96$ for every
class at $10^{10}$ and $10^{12}$; at $10^{13}$, $|t| \le 1.83$ per class with the total at $t = +2.58$
on $40$ samples — flagged, not significant across nine class-scale cells.)

For the second moment, with $E_c[\psi(c)\psi(c+t)] = \tfrac1{12}\,6B_2(\{t\})$,

$$E_c[B^2] \;=\; \frac{\ell}{12}\Big[\,1 + 2\sum_{d=1}^{\ell-1}\Big(1 - \frac{d}{\ell}\Big)\,6B_2(\{d\theta\})\Big].$$

**The identity.** For fixed integer $d \ge 1$ and $\theta$ uniform, $\{d\theta\}$ is uniform and
$\int_0^1 B_2 = 0$, so

$$\int_0^1 E_c[B^2]\,d\theta \;=\; \frac{\ell}{12}\qquad\text{exactly, for every }\ell .$$

The independent-signs value is the **exact $\theta$-average**, not an approximation: the coherent
$(+1)$ and anticoherent $(-\tfrac12, -\tfrac13, \dots)$ classes compensate identically in second
moment. Verified by fine integration ($2\cdot10^5$ nodes, `law.py`): the bracket averages to
$1 - 1.7\cdot10^{-10}$, $1 - 1.0\cdot10^{-9}$, $1 - 6.6\cdot10^{-9}$, $1 - 1.7\cdot10^{-8}$,
$1 - 6.7\cdot10^{-8}$ at $\ell = 5, 10, 22, 33, 60$ (the residue is the node count, not the identity).
It fixes the **variance** — it does not force the signed sums to cancel at a fixed $Y$. That was the
registered prediction and it is what the data show.

## 3. The per-fragment law is confirmed to $\pm1$ % — the item section 269 listed as owed

Section 269 derived the coherence for the **lag-1** correlation only and recorded as owed: "the full
$c_f(\beta')$ per class needs $E[B^2] = \frac{\ell}{12}(1 + 2\sum_{d\ge1}(1-d/\ell)6B_2(\{d\beta'\}))$
evaluated against the measured class constants, which this note does not do." Done here, per fragment,
summing the realised $B^2$ against the law's prediction from $(\ell, \theta)$ alone:

| run | $Y$ | $n_Y$ | fragments | realised / predicted |
|---|---|---|---|---|
| `l1e10.json` | $10^{10}$ | $300$ | $13\,978$ | $1.0031$ |
| `l1e12.json` | $10^{12}$ | $150$ | $25\,800$ | $1.0075$ |
| `l1e12_k5.json` ($k_0\le5$) | $10^{12}$ | $60$ | $10\,293$ | $0.9936$ |
| `l1e10_mine.json` (2nd impl., seed $555$) | $10^{10}$ | $120$ | $5\,645$ | $1.0103$ |
| `l1e13.json` (**held out**) | $10^{13}$ | $40$ | $12\,067$ | $0.9960$ |

Five configurations, two implementations, two class conventions, two seeds: **$\pm1$ %, no free
parameter**. The law is not a fit — $(\ell, \theta)$ are read off each fragment and $B^2$ is predicted.

Per class it reproduces the ordering and the growth (`ana.json`, labels from $\beta'$ at the fragment
start; the mean-$\beta'$ labelling gives **bitwise identical** metrics, disagreement $0.000$ % of
$51\,845$ fragments):

| $Y$ | $0/1$ | $1/2$ | $1/3$ | shares |
|---|---|---|---|---|
| $10^{10}$ | $2.717$ | $0.907$ | — (empty) | $0.653 / 0.347 / 0$ |
| $10^{12}$ | $5.000$ | $1.479$ | $0.701$ | $0.409 / 0.236 / 0.355$ |
| $10^{13}$ | $6.961$ | $2.033$ | $0.823$ | $0.348 / 0.204 / 0.448$ |

($B^2/(\ell/12)$ per class.) The coherent class's ratio grows with $\ell$ while its share falls — h226's
mixture tilt, here with the second moment attached. Pooled, $\sum B^2/\sum(\ell/12) = 1.626, 2.099,
2.582, 3.102$ at $10^8, 10^{10}, 10^{12}, 10^{13}$, i.e. $\propto \ell^{0.295} \approx Y^{0.054}$ with
$\ell \propto Y^{0.1835}$ (independent reproduction of 269's $0.1853 \pm 0.0025$). **The fragments are
individually coherent and increasingly so; it is the $\theta$-average, not the realised population,
that sits at the independent-signs value.**

## 4. The answer: no between-class cancellation, and the permutation null goes the other way

Per $Y$: $Z^2 = S_{\rm tot}^2/\sum_c S_c^2$ ($=1$ if the classes add independently, $<1$ if they
cancel), the 263-style ratio $\sum_c|S_c|/|S_{\rm tot}|$, the off-diagonal share
$(\mathrm{Var}\,S_{\rm tot} - \sum_c\mathrm{Var}\,S_c)/\sum_c\mathrm{Var}\,S_c$, and
$\max|\mathrm{corr}(S_c, S_{c'})|$ over class pairs at one scale.

| $Y$ | $Z^2$ true | $Z^2$ perm | ratio med true | perm | ratio p99 true | perm | off-diag | $\max|\mathrm{corr}|$ |
|---|---|---|---|---|---|---|---|---|
| $10^{10}$ | $0.9562 \pm 0.0410$ | $0.6639$ | $1.221$ | $1.992$ | $61.4$ | $81.5$ | $-0.108$ | $0.108$ |
| $10^{12}$ | $1.1923 \pm 0.0730$ | $0.4175$ | $1.370$ | $3.713$ | $57.5$ | $138.2$ | $+0.272$ | $0.207$ |
| $10^{12}$, $k_0\le5$ | $1.0665$ | $0.3070$ | $1.769$ | $4.905$ | $65.8$ | $145.6$ | $-0.031$ | $0.120$ |
| $10^{10}$, 2nd impl. | $0.9987$ | $0.7008$ | $1.000$ | $1.839$ | $46.4$ | $148.6$ | $+0.091$ | $0.091$ |
| $10^{13}$ **held out** | $0.9792 \pm 0.1327$ | $0.2730$ | $1.845$ | $5.439$ | $154.5$ | $783.9$ | $-0.054$ | $0.152$ |

Reading:

1. **No cancellation.** $Z^2$ is $1$ within the bars at every scale, $\max|\mathrm{corr}| \le 0.21$,
   and the off-diagonal share is small and of **both signs** ($-0.108$, $+0.272$, $-0.031$, $+0.091$,
   $-0.054$) — at $10^{12}$ the classes mildly *add*. This is section 263's outcome again, now for the
   decomposition that has an exact law behind it.
2. **The permutation null is the discriminator, and it rules out the labelling artefact that killed
   262 and 263.** Shuffling the class labels among the same $Y$'s fragments, keeping the $B$ values and
   the class sizes, gives $Z^2 = 0.66, 0.42, 0.31, 0.70, 0.27$ — **far more cancellation than the true
   labels**, and a ratio median $1.5$–$3$ times larger. A labelling artefact would make true $\approx$
   permuted; instead the true classes are *less* cancelling than a random partition of the same sizes.
   Mechanism: the class fixes a fragment's internal coherence, hence the typical $|B|$, so true classes
   group fragments of **like magnitude** and the class sums are correspondingly large; random labels
   mix magnitudes and the class sums cancel more.
3. **The crux is statistical, as in 263.** The ratio's tail is heavy — p99 $= 46$–$155$, max $97$–$229$
   — driven by $|S_{\rm tot}| \approx 0$, so no $Y$-independent bound exists and section 259's
   objection applies unchanged.
4. Partition exactness: $\max_Y|\sum_c S_c - S_{\rm tot}| \le 2.0\cdot10^{-14}$ at every scale.

## 5. Registered scoring

- **P1 holds** in full: reconstruction $\le 2.0\cdot10^{-14}$; label disagreement $0.000$ % (not $<5$ %),
  and the two labellings give identical metrics to every digit.
- **P2 holds on its correlation clause** ($\max|\mathrm{corr}| \le 0.207 \le 0.25$) and **fails on its
  off-diagonal clause at $10^{12}$** ($+0.272$ against the registered $[-0.15, +0.15]$) — a failure
  *against* cancellation, the classes adding rather than cancelling.
- **P3**: the ratio clauses hold (median $1.22$–$1.85 \in [1.2, 2.5]$, p99 $\ge 10$, max $\ge 30$);
  $Z^2 \in [0.85, 1.15]$ holds at $10^{10}$ and at the held-out $10^{13}$, **fails at $10^{12}$**
  ($1.192$, just above).
- **P4 fails, informatively.** I predicted permuting labels would move the median by $<15$ %; it moves
  it by $63$–$195$ %. My "counting effect" reading was wrong: there *is* class structure in the signed
  sums — it is anti-cancellation, not cancellation.
- **P5**: the raw ratio lies in $[1.6, 3.2]$ at all four scales and the class ordering holds
  ($0/1 > 1/2 > 1/3$, with $0/1 \ge 2$ and $1/3 \le 1$) — but the raw ratio is **not constant**, it
  grows as $\ell^{0.295}$ and will leave the registered range above $\approx 10^{14}$. The
  **reweighting clause fails** ($1.85$–$2.08$, not $1 \pm 0.2$): $20$ equal-width $\theta$ bins cannot
  resolve the coherent peak, whose width is $\asymp 1/\ell \approx 0.03$–$0.11$, so the test was
  under-resolved by construction. Replaced by §3's direct per-fragment test, which is strictly
  stronger and passes.
- **P6 (held out) holds**: $Z^2 = 0.979 \in [0.85, 1.15]$, $\max|\mathrm{corr}| = 0.152 \le 0.25$,
  class ordering holds, raw ratio $3.102 \in [1.6, 3.2]$ (at the top edge, consistent with §3's drift).

## 6. Verdict and what 48's elementary side needs next

**NULL for between-class cancellation**, by the verdict rule registered: the off-diagonal share is not
$\le -0.25$ (it is $\pm$ small, both signs), $Z^2$ is not bounded away from $1$ below, and the ratio's
p99 is unbounded. The new content is in the other two results: the per-fragment second-moment law is
**confirmed to $\pm1$ % across five configurations**, and the null that sections 248, 259 and 264 all
measured is **forced by $\int_0^1 B_2 = 0$** rather than coincidental — the $\theta$-average of the
coherence is exactly the independent-signs value, for every $\ell$, with no error term.

So the class decomposition is exhausted: it fixes each fragment's internal coherence exactly, and
contributes nothing to the sign of its sum. The remaining degree of freedom in the elementary
decomposition is the fragment's **starting offset** $c$ — the sawtooth argument at its first column.
The class determines $|B|$'s scale; $c$ determines $B$'s sign. The cheapest next test is therefore the
joint distribution of $(\text{class}, c)$ at a fixed $Y$: whether the $c$ of the $\Theta(Y^{1/4})$
fragments are equidistributed, or carry a bias that the class labels cannot see. Note the permutation
null above already shows the magnitudes are structured, so the test must be on the signs alone (e.g.
$\sum_{\rm frag}\mathrm{sgn}(B)$ and $\sum_{\rm frag} e(c)$ against their sign-flip nulls).

## 7. What is owed

The mean-zero check at $10^{13}$ rests on $40$ random $Y$ and shows the total at $t = +2.58$; it should
be repeated with $\ge 200$ before anything is built on the fragment total's sign. The growth
$\sum B^2/\sum(\ell/12) \propto \ell^{0.295}$ is fitted on four scales, not derived — the law of §2
predicts it from the fragment population's $\theta$-distribution, which this note does not integrate.
The $1/3$ class is empty at $10^{10}$ (as in 269's table), so that scale's "between-class" test is a
two-class test.
