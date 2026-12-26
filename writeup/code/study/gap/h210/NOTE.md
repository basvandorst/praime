# h210: the variance identity $v = c'\ln 2/(2K_0^2)$ — disproved

Registered 14:00 UTC 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`), ran 14:05–15:10 UTC.
Task: prove, disprove or sharpen the candidate identity of section 251,
$$v = \frac{\sigma^2}{\mu} \stackrel{?}{=} \frac{c'\ln 2}{2K_0^2} = 0.1831719, \qquad c' = 0.692543,\ K_0 = 1.1447\,Y^{\eta}.$$

**Verdict: disproved.** The true constant on the top octave is $v = 0.1604 \pm 0.0011$ at $Y = 10^8$
($20.5\sigma$ from the candidate), $0.1661 \pm 0.0043$ at $10^9$, $0.1622 \pm 0.0059$ at $10^{10}$.
Section 251's $0.1817$ came from three estimator defects, each of which I reproduce and price below.
The "match with $K_0$'s coefficient" is not independent evidence: it is the identity restated.

## 0. The object

$V'(Y) = \sum_{x \in (X,2X]} \mathbf 1[\alpha_x \ge a_x]$, $\alpha_x = \{Y/x\}$, $a_x = 1 - b_x$,
$b_x = \min_{k \ge 1}(k^2\gamma_x + \|k\beta'_x\|)$, $\gamma_x = Y/x^3$, $\beta'_x = \{Y/x^2\}$
(h205's `window.py`, column `Vp`). $\mu = \mathbb E V'$, $v = \mathrm{Var}(V')/\mu$.
Band position: $X = Y^{1/3+\eta}$, so the top octave $x \in (\sqrt Y/2, \sqrt Y]$ has
$\eta = 1/6 - \ln 2/\ln Y \to 1/6$ ($0.1290$ at $10^8$, $0.1332$ at $10^9$, $0.1366$ at $10^{10}$), and
$K_0(x) = 1.1447\,x/Y^{1/3}$ runs over $(0.57, 1.14)\,Y^{1/6}$ across that octave.

## 1. Three defects in the measurement (all reproduced)

**(a) Detuned frozen thresholds inflate the variance sixfold.** Section 251 froze $a_x$ at one $Y$ and
evaluated $V_{\rm mod}$ over a range (`net.py`). Freezing is safe only *near* the freezing point.
With $Y_0 = 10^8$, $X = 5000$, thresholds taken from $Y_0 + \delta$ (`iso.py`):

| $\delta$ | $\mu$ | $\mathrm{Var}$ (first $3000$) | $\mathrm{Var}$ ($20\,000$) |
|---|---|---|---|
| $1500$ | $222.5$ | $33.4$ | $38.4$ |
| $20\,000$ | $222.6$ | $43.1$ | $38.3$ |
| $500\,000$ | $223.0$ | $208.7$ | $235.5$ |
| $5\,000\,000$ | $227.9$ | $212.5$ | $284.1$ |

The mean moves by $2$ %, the variance by a factor $7$: a frozen model evaluated $5$ % of $Y$ away from its
freezing point is a different process. My own first attempt at a long-range variance (`vn.py`, $v$ rising
$1.01 \to 1.30$ over $n = 10^3 \to 10^7$) was exactly this artefact, and registered prediction **P2 is wrong
for that reason** — see §4.

**(b) A fixed sampling grid aliases with the periods.** Sampling $Y$ on an arithmetic grid interferes with the
periods $x \in (X,2X]$. Same block, exact thresholds: grid spacing $1000$ gives $v = 0.1928 \pm 0.0027$
(`ex_1e8_5000_span1e7.json`), spacing $3L = 964$ gives $0.1625 \pm 0.0026$ (`g_eta_1e8.json`), random $Y$
gives $0.1604 \pm 0.0011$. Only random $Y$ is free of this (`rnd.py`).

**(c) Consecutive-$Y$ estimates carry a $15$ % error bar that was never quoted.** The correlation length is
$L = c'Y^{1/3} = 321$ at $10^8$ (section 251, Lemma P), so $n = 4\cdot10^4$ consecutive $Y$ hold
$n/L = 125$ effective samples and $\mathrm{SE}(v)/v = \sqrt{2L/n} = 13$ %. Section 251's $0.1817$ is therefore
$0.182 \pm 0.023$, and h205's exact run over $3\cdot10^4$ consecutive $Y$ gives $0.1510$: the two differ by
$1.4$ of their own error bars, and both are consistent with the true $0.160$. **The $1$ % agreement with
$0.1831719$ was never significant.**

## 2. The true constant (random $Y$, exact minimiser)

Six independent seeds at $Y = 10^8$, top octave, $6000$–$8000$ random $Y$ each, span $0.1Y$
(`r_s1.json`, `r_s2.json`, `r_top_small.json`, `r_pool_{21,22,23}.json`, pooled in `summary.py`):
$$v = 0.1568,\ 0.1619,\ 0.1604,\ 0.1617,\ 0.1626,\ 0.1603 \;\Rightarrow\; v = 0.1604 \pm 0.0011 .$$
Top octave at other scales: $0.1473 \pm 0.0023$ ($10^6$), $0.1481 \pm 0.0023$ ($10^7$),
$0.1661 \pm 0.0043$ ($10^9$), $0.1622 \pm 0.0059$ ($10^{10}$) — a rise that saturates by $10^8$, so
$v_{\rm top} = 0.162 \pm 0.004$ for $Y \ge 10^8$, excluding $0.1831719$ by $5\sigma$.

At **fixed** $\eta = 0.1165$ (`r_fixeta_{a,b}.json`) the rise is still there —
$0.1440, 0.1457, 0.1520, 0.1605$ at $10^6, 10^7, 10^8, 10^9$ — so it is not $\eta$-drift alone; neither
$v_\infty + a/\ln Y$ nor $v_\infty + b\,K_0^{-1}$ fits the four points inside $2\sigma$, so no asymptotic
constant can be read off this range. $v$ is **not universal**: it also depends on the block length
(`blocklen.json`, $Y = 10^8$, blocks from $X = 5000$):

| block | $\ln$ ratio | $\mu$ | $v$ | off-diagonal$/\mu$ |
|---|---|---|---|---|
| $(X, 1.25X]$ | $0.2231$ | $72.6$ | $0.1325 \pm 0.0027$ | $-0.820$ |
| $(X, 1.5X]$ | $0.4055$ | $131.6$ | $0.1370 \pm 0.0027$ | $-0.816$ |
| $(X, 2X]$ | $0.6931$ | $227.3$ | $0.1737 \pm 0.0035$ | $-0.779$ |

## 3. What the structure actually is (derived, and why no such formula can hold)

**The coordination (proved, verified to $3.9\cdot10^{-12}$, `cov.py`).** $Y/x = x\cdot(Y/x^2)$, hence
$$\alpha_x = \{Y/x\} = \{x\beta'_x\} \quad\text{exactly}.$$
The two jet coordinates are one: the vertex event is a condition on $\beta'_x$ alone. Consecutive columns
step by $\beta'_{x+1} - \beta'_x = -2\gamma_x + O(\gamma/x)$, so the block traces a near-continuous path
through the circle, and $V'$ counts its hits on a union of $\asymp x$ intervals of width $b_x/x$. A path
count is far more rigid than a Poisson count — that is where the suppression lives.

**Diagonal (provable).** $\mathrm{Var}_{\rm diag} = \sum_x b_x(1-b_x) = \mu\,(1 - \langle b\rangle_b)$,
so $v_{\rm diag} = 0.9525$ at $10^8$ (measured $0.9525$, `cov.py`), i.e. $1$ minus the $b$-weighted mean
$0.0475$ of the on-probabilities.

**Off-diagonal (measured).** $-177.32 = -0.781\,\mu$ at the $10^8$ octave, concentrated in near neighbours:
$\sum_x \mathrm{Cov}(\mathbf 1_x, \mathbf 1_{x+d}) = -10.71, -10.70, -10.64, -10.51, -10.04, -9.98, -7.98,
-7.67, -4.67, -4.66$ for $d = 1,\dots,10$, and $2\sum_{d \le 10} = -175.1$ already accounts for the whole of it.

**Hence the obstruction to any closed form.** $v = (1 - \langle b\rangle) - |C|/\mu = 0.9525 - 0.7921$ is the
small residue of two $O(1)$ numbers that nearly cancel: a $2$ % error in the off-diagonal moves $v$ by $10$ %,
and the measured $|C|/\mu$ already varies from $0.779$ to $0.820$ across block lengths at one $Y$. A formula
for $v$ is a formula for the Farey pair correlation along the jet path to two significant figures — section
185's object — and no assembly of $c'$, $\ln 2$ and $K_0$'s coefficient can be it. In particular $\ln 2$
enters $\mu$ and the diagonal identically and *almost* cancels in the ratio (the table's $-0.82, -0.82, -0.78$),
so its survival in the candidate is the clearest sign the expression was assembled rather than derived.

## 4. Does proving it unify sections 234, 248 and 251? No — the second reading is circular

$\mu/(\sqrt2\,\sigma) = \sqrt{\mu/(2v)}$ identically, so section 251's "$\mu/(\sqrt2\sigma) = 1.150\,Y^{1/6}$
against $K_0$'s $1.1447$" is the same statement as "$v = 0.1817$ against $0.1832$", not independent evidence
(`summary.py`): $v = 0.1831719$ is *precisely* the value that makes $\mu/(\sqrt2\sigma) = 1.1447\,Y^{1/6}$.
With the true $v = 0.1604$ the ratio is $1.2231\,Y^{1/6}$, $6.8$ % above $K_0$'s coefficient. And as written
the formula is dimensionally inconsistent: with $K_0 = 1.1447\,Y^{\eta}$, $c'\ln2/(2K_0^2) = 1.58\cdot10^{-3}$
at $Y = 10^8$, vanishing like $Y^{-2\eta}$, while $v$ is $O(1)$ and rising; the numerical agreement uses the
bare coefficient $1.1447$. The deficits of 234 ($K_0$ in the $R$-direction) and 248 ($Y^{1/2}$ at the sixth
moment) are untouched by this: they are statements about $S$, the narrow phase sum, and rest on the frequency
spacing and the focusing proposition (section 250), neither of which uses $v$.

## 5. Side defect found, affecting sections 247–251 (worth fixing before the next run)

`window.py` and `real_window.py` cap the minimiser at $W = 1.145\,\gamma^{-1/3} + 3$ ($\approx K_0$). That is
too small: $k^2\gamma \ge b_x$ is needed to stop, i.e. $k \le \sqrt{(0.5+\gamma)/\gamma}$ in the worst case.
`safe.py` implements the guaranteed range (loop to $w_0 = 16$, then extend only the columns with
$b_x > w_0^2\gamma$); it agrees exactly with $3K_0$ ($a$-error $0$ at three scales) and shows the repo cap
**overcounts $V'$ by $+4$ at $10^8$, $+6$ at $10^9$, $+21$ at $10^{10}$** ($1.8$ %, $1.2$ %, $2.0$ %) with
$a_x$ errors up to $0.033$. All of h205/h206/h208's counts carry that bias; the means move by $\sim2$ %,
and §1(b) shows the variance is more sensitive still.

## 6. Registered scoring (honest)

- **P1** (reproduction, $v \in [0.17,0.20]$ over $3\cdot10^4$ consecutive $Y$): holds for the frozen model
  ($0.1817$), fails for the exact one ($0.1510$) — the two estimators differ, which is itself §1(a).
- **P2** (the decisive prediction: $v$ grows with sample length): **wrong**. The exact process is stable in
  the span ($0.1905$–$0.1911$ across spans $10^5$–$10^7$ on a fixed grid; $0.1604 \pm 0.0011$ with random $Y$).
  The growth I predicted and then measured ($1.01 \to 1.30$) belongs to the *detuned* frozen model only.
  My mechanism (slow components of period up to $X$ from divisor clustering) was not the operative one.
- **P3** (exact vanishing of coprime-pair covariance in the frozen model): not tested; the frozen model
  stopped being the right object once §1(a) was established.
- **P4** ($v_{\rm stat} \ge 1.5$): void for the same reason; the number $1.30$ it predicted is the artefact.
- **P5** (matched $\eta$, $15$ % standard error on consecutive-$Y$ estimates): **holds**, and is the quantitative
  core of §1(c).
- **P6** ($v$ depends on $\eta$ and the sample length; the agreement is a coincidence): **holds** — $v$ depends
  on $\eta$, on the block length, and still on $Y$ at fixed $\eta$.

So the verdict I registered (coincidence) is confirmed, but by a different mechanism than the one I predicted:
estimator detuning and grid aliasing, not sample length. The exact process does have a well-defined constant;
it is $0.160$, not $0.183$.

## 7. Next attack

1. **Rerun the affected numbers with `safe.py` and random $Y$.** Sections 247–251's $\rho(H)$, $\sigma$ and
   $\mathrm{acf}$ are all consecutive-$Y$, frozen-threshold quantities; the correlation length $L = c'Y^{1/3}$
   (Lemma P) is proved and unaffected, but every variance in that chain needs the $\pm 13$ % bar or a rerun.
2. **The off-diagonal is the real target.** $|C|/\mu = 0.78$–$0.82$ is the Farey pair correlation along the jet
   path $\beta'_{x+1} = \beta'_x - 2\gamma$; with $\alpha_x = \{x\beta'_x\}$ the pair correlation is a
   two-dimensional lattice count, i.e. section 185's object in the coordinates where it is cleanest. Deriving
   $|C|/\mu$ to $2$ % is a well-posed question, and it is what a variance law would have to be.
3. **Do not reuse $v$ as evidence.** Any future reading of $\mu/(\sqrt2\sigma)$ against $K_0$ is algebraically
   the same number; the deficits of 234 and 248 must be priced from $S$ directly.
