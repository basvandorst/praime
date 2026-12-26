# h220: the run decomposition removes the logarithm; the between-band cancellation does not exist

Registered 26 Dec 2026, 22:19 UTC (`PREDICTION.txt`, `REGISTERED.sha256`), runs 22:20–22:35 UTC.
Directive: section 262's between-band finding (items 2–4) and h219's first named next step, the
trivial bound over contiguous runs (item 1).

Scripts: [`bands.py`](bands.py) (per-$Y$ band sums over passages and runs, via h213 `core.minim`),
[`analyse.py`](analyse.py) (variance decomposition, correlations, pointwise ratios),
[`verify.py`](verify.py) (**independent** brute-force minimiser, no `core.py`, written from scratch
for the run-bound claim). Data: `b1e8.npz`, `b1e10.npz`, `b1e11.npz`, `summary.json`,
`v1e7.json`, `v1e8.json`, `v1e9.json`.

Protocol as required: reference minimiser (h210/h213 criterion $k \le \sqrt{b/\gamma}$), random $Y$
on a 20 % window, every scale-free quantity divided by $Y^{1/3}$ before pooling, sample spacing
$155$–$15\,554$ times the correlation length $L = c^{\prime}Y^{1/3}$ (so draws are independent —
checked, not assumed), standard errors from the sample, sign-flip null for the estimator.

## 1. Item 1: the trivial bound over runs — the logarithm is an artefact of the $(k,n,j)$ partition

A **run** is a maximal $x$-contiguous stretch of narrow columns; a **passage** additionally requires
$(k,n,j)$ constant. Runs partition the narrow set, so $C_{\rm nar} = \sum_{\rm runs}B_{\rm run}$ and
$|C_{\rm nar}| \le \sum|B_{\rm run}|$ is a valid trivial bound, exactly as $\sum|B_{\rm pass}|$ is.

Verified at every sampled $Y$ (`verify.py`, brute-force minimiser, 200 random $Y$ per scale):

| check | $10^7$ | $10^8$ | $10^9$ |
|---|---|---|---|
| $\max\bigl\lvert\sum B_{\rm run} - C_{\rm nar}\bigr\rvert$ (and the same for passages) | $6.2\cdot10^{-15}$ | $1.1\cdot10^{-14}$ | $2.8\cdot10^{-14}$ |
| $\min_Y\bigl(\sum\lvert B_{\rm run}\rvert - \lvert C_{\rm nar}\rvert\bigr)$ | $+1.054$ | $+2.403$ | $+10.032$ |
| $\max_Y \sum\lvert B_{\rm run}\rvert / \sum\lvert B_{\rm pass}\rvert$ | $0.4301$ | $0.3798$ | $0.2823$ |

So the run bound is a bound, and it is pointwise never worse than the passage bound.

**The decisive measurement.** Two independent implementations, different seeds and different
minimiser code:

| $Y$ | $\ln K_0$ | $\sum\lvert B_{\rm pass}\rvert/\mu$ | $\div \ln K_0$ | $\sum\lvert B_{\rm run}\rvert/\mu$ | $\div \ln K_0$ | runs | passages |
|---|---|---|---|---|---|---|---|
| $10^7$ | $2.1289$ | $0.42076 \pm 0.00278$ | $0.19764$ | $\mathbf{0.10295 \pm 0.00213}$ | $0.04836$ | $11.41$ | $106.2$ |
| $10^8$ | $2.5123$ | $0.49101 \pm 0.00253$ | $0.19544$ | $\mathbf{0.09663 \pm 0.00201}$ | $0.03846$ | $15.53$ | $231.0$ |
| $10^8$ ★ | $2.5123$ | $0.48746 \pm 0.00136$ | $0.19403$ | $\mathbf{0.09548 \pm 0.00143}$ | $0.03801$ | $15.5$ | $231.5$ |
| $10^9$ | $2.8959$ | $0.53940 \pm 0.00196$ | $0.18626$ | $\mathbf{0.09254 \pm 0.00150}$ | $0.03195$ | $28.42$ | $497.7$ |
| $10^{10}$ ★ | $3.2797$ | $0.60146 \pm 0.00106$ | $0.18339$ | $\mathbf{0.09244 \pm 0.00077}$ | $0.02819$ | $53.8$ | $1106.2$ |
| $10^{11}$ ★ | $3.6634$ | $0.67488 \pm 0.00088$ | $0.18422$ | $\mathbf{0.09321 \pm 0.00060}$ | $0.02544$ | $95.5$ | $2428.8$ |

(★ = `bands.py`/`core.minim`, seed 2026, 400 $Y$; the rest `verify.py`/brute force, seed 777,
200 $Y$. The two agree at $10^8$ within bars: $0.09663 \pm 0.00201$ against $0.09548 \pm 0.00143$,
satisfying CLAUDE.md's two-independent-scripts rule.)

**Over five decades the passage bound grows by $60$ % and the run bound does not move.**
$\sum|B_{\rm pass}|/\mu$ runs $0.421 \to 0.675$ and $\div\ln K_0$ is flat at $0.19$ — an independent
reproduction of section 256's law, drift included. $\sum|B_{\rm run}|/\mu$ runs
$0.1030, 0.0966, 0.0955, 0.0925, 0.0924, 0.0932$: flat, weighted mean over $Y \ge 10^8$
$\mathbf{0.0933 \pm 0.0004}$ (statistical), spread across scales and seeds $\pm0.002$; a $\ln K_0$
law would have demanded $+36$ % over that range. Dividing by $\ln K_0$ instead *falls* by a factor
$1.90$ ($0.0484 \to 0.0254$), i.e. $16$ % a decade, exactly what a constant numerator gives.

Composition of the constant: the number of runs falls like $1/\ln K_0$
($N_{\rm run}\ln K_0/Y^{1/3} = 0.1128, 0.0840, 0.0823$ at $10^7$–$10^9$, $0.0819$, $0.0754$ at
$10^{10}, 10^{11}$) while the mass per run grows like $\ln K_0$ ($0.968, 1.421, 1.609$, i.e.
$0.455, 0.566, 0.556$ times $\ln K_0$). Their product is the constant.

**Consequence for 48.** The trivial bound available at the level of runs is
$0.0933\,\mu = 0.0448\,Y^{1/3}$, a factor $10.7$ below $\mu$ and carrying **no logarithm**:
section 256's $\omega(\log K_0)$ target is an artefact of the $(k,n,j)$ partition, and the honest
target returns to $\omega(1)$ — an unbounded saving, not a power and not a logarithm. Distance to
the truth: $\sum|B_{\rm run}|/\mathrm{rms}(C_{\rm nar}) = 1.816, 3.336, 4.120$ at $10^8, 10^{10},
10^{11}$ (below $\sqrt{N_{\rm run}} = 3.9, 7.3, 9.8$, so $|B_{\rm run}|$ is heavy-tailed: a few long
runs carry the mass).

What a proof still owes: a run is defined by the narrow set itself and generally spans many
$(k,n,j)$, so bounding $|B_{\rm run}|$ is not the one-passage estimate of section 258 — that is the
open part, and it is now the whole of the elementary side of 48.

$\mu/Y^{1/3}$ measured here: $0.480106, 0.48051, 0.480014$ — a third independent confirmation of
$c^{\prime}\ln 2 = 0.4800343$ (sections 257, 260).

## 2. Items 2–4: there is no between-band cancellation

Bands are h219's $k$-edges ($k<10$, $10$–$19$, $20$–$29$, $30$–$49$, $50+$). Variance
decomposition over 400 random $Y$ (`analyse.py`), all quantities detrended:

| $Y$ | $E[S_{\rm global}^2]$ | $\sum_b E[S_b^2]$ | $E[Q]$ | off-diagonal share | $\max_{b\ne b'}\lvert\mathrm{corr}\rvert$ | $R_{\rm global}$ |
|---|---|---|---|---|---|---|
| $10^8$ | $6.4\cdot10^{-4}$ | $6.2\cdot10^{-4}$ | $5.4\cdot10^{-4}$ | $+2.2$ % | $0.035$ | $1.0823 \pm 0.0351$ |
| $10^{10}$ | $1.8\cdot10^{-4}$ | $1.9\cdot10^{-4}$ | $1.9\cdot10^{-4}$ | $-8.8$ % | $0.2015$ | $0.9652 \pm 0.0350$ |
| $10^{11}$ | $1.2\cdot10^{-4}$ | $1.2\cdot10^{-4}$ | $1.2\cdot10^{-4}$ | $-4.2$ % | $0.2388$ | $0.9981 \pm 0.0332$ |

$R_{\rm global}$ reproduces h219's $0.9598$ and $1.0037$. **The band sums are nearly uncorrelated:**
no pair exceeds $|{\rm corr}| = 0.24$, none is near $-1$, and the summed off-diagonal is $2$–$9$ % of
the variance, of both signs across scales. So the premise that "the global null is an arithmetic
cancellation *between* $k$-bands" is **not supported**: there is almost no covariance to do the
cancelling.

What is true is weaker and is bookkeeping. Individual bands do deviate from the null —
$R_{\rm pass} = 1.116 \pm 0.037$ and $0.911 \pm 0.030$ at $10^8$; $1.111, 1.000, 0.741, 0.797$ at
$10^{10}$; $1.148, 1.102, 0.849, 0.723, 0.896$ at $10^{11}$ (bars $0.024$–$0.042$, so up to $11\sigma$)
— while the $Q$-weighted aggregate $\sum_b E[S_b^2]/E[Q] = 1.146, 1.014, 1.038$ sits at the null.
The compensation is between the bands' *own variances* under $Q$-weighting, not a correlation
between them.

**The sub-null is a labelling artefact, which settles h219's flagged exception.** Labelling runs by
the $k$ of their first passage gives $R \approx 1$ in every band ($1.001, 1.107$ at $10^8$;
$1.000, 1.014, 0.978, 0.950$ at $10^{10}$; $1.000, 1.000, 1.020, 1.058$ at $10^{11}$, with the
$k50+$ row at $0.524$); labelling the same runs by their length-weighted mean $k$ manufactures
sub-null values $0.457$–$0.524$. And $k$-bands do not partition runs at all: at $10^{10}$ and
$10^{11}$ **no** run has weighted mean $k < 10$ (hence the `nan` rows). The $k$-band partition cuts
runs exactly as the $(k,n,j)$ partition does — the same mechanism h219 proved by its merge test, one
level up.

**The crux (item 3): statistical, not structural.** Over random $Y$,
$\sum_b|S_b| / |S_{\rm global}|$ has median $1.193, 1.892, 2.116$ and a heavy upper tail —
p90 $4.84, 8.85, 12.68$, p99 $45.4, 34.6, 128.4$, max $3052, 81, 1920$ (max/median up to $2560$).
The numerator is tame: $\sum_b|S_b|/\mathrm{rms}(S_{\rm global})$ has median $1.003, 1.426, 1.569$
and p99 $2.53, 3.04, 3.03$. So the tail comes from $|S_{\rm global}| \approx 0$, and **no
$Y$-independent bound $\sum_b|S_b| \le C|S_{\rm global}|$ exists**. By section 259's argument a
mean-square statement of this kind is not usable for 48.

Estimator check: the sign-flip null returns $R_{\rm global} = 1.03$–$1.10$ ($10^8$),
$0.96$–$1.04$ ($10^{10}$), $0.96$–$1.02$ ($10^{11}$).

## 3. Registered scoring, honestly

- **P1 fails, in the favourable direction, and my verdict rule was mis-calibrated.** I predicted a
  factor $1.3$–$1.7$ and a surviving logarithm; the factor is $5.11, 6.51, 7.24$ and the logarithm
  is gone. My rule demanded a fall of $>25$ % a decade in $(\sum|B_{\rm run}|/\mu)/\ln K_0$ to call
  it "removed"; a constant numerator can only give $\approx 16$ %, which is what it gives. The
  direct test — is $\sum|B_{\rm run}|/\mu$ flat? — is unambiguous: $0.0933 \pm 0.0004$ over five
  decades against $+36$ % demanded by a $\ln K_0$ law.
- **P2 fails.** The off-diagonal is $\pm2$–$9$ %, not $+10$–$60$ %. Neither my positive-covariance
  reading nor the directive's literal "cancellation between bands" survives.
- **P3 holds** ($|{\rm corr}| \le 0.2388$, none near $-1$). Its "largest pair $\le 50$ % of the
  off-diagonal" clause is ill-posed where the total off-diagonal is itself a near-cancelling small
  number ($1.19, 0.38, 1.12$); I withdraw the clause rather than read it.
- **P4 holds in substance** (statistical, tail from the denominator). Two numeric clauses fail at
  $10^8$: median $1.193$ against my $[1.5,3.5]$, and p99/median $2.53$ against my $\le 2$.
- **P5 holds**: per-band $R_{\rm pass}$ reproduces 262's range (high-$k$ sub-null $0.72$–$0.80$,
  $k<10$ super-null $1.11$–$1.15$).
- **P6 holds for first-$k$ labelling** (within $0.06$ of 1 in every band carrying $\ge 10$ % of the
  mass at $10^{11}$) and **fails for weighted-$k$ labelling** — the contrast is the finding of §2.

## 4. What to do next

1. Bound $|B_{\rm run}|$ for a multi-$(k,n,j)$ run. Section 258's $|B|j_{\min}/k = 4/\pi^3$ is a
   one-passage law; the run law is what the constant $0.0933$ encodes, and deriving it is the
   elementary half of 48.
2. The heavy tail of $|B_{\rm run}|$ (bound/truth $1.8$–$4.1$ against $\sqrt{N_{\rm run}} = 3.9$–$9.8$)
   says a few long runs carry the mass — so the $\omega(1)$ needed for 48 may only be needed for
   those. Measure the mass profile against run length.
3. Drop the $k$-band frame entirely for anything but diagnostics: it cuts runs, it has no covariance
   structure, and both of today's band anomalies were its labelling.
