# Idea 41: mutual information between truncated zero sums and the gap (fork h264)

Section 308 of [`../../notes/GAP_25DEC.md`](../../notes/GAP_25DEC.md).
Registered 15:42:55 UTC 27 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`); the held-out
verdict `VERDICT_BEFORE_HELDOUT.txt` was written and hashed before the top zero block and the
second cell were touched.

## The clause tested, verbatim

> **41. Mutual information between truncated zero sums and the gap.** Rung A measured the
> information budget of the arithmetic features (residues mod 31#). Repeat it with an
> analytic feature: the explicit-formula sum truncated at height $T$ at the point $p$, as a
> predictor of the next gap, for $T$ from $10$ to $10^5$ on primes near $10^{12}$. Theory
> (ideas 34, 35) predicts the information stays at the level of the residue features until
> $T \asymp p/\log p$. A registered curve closes rung D quantitatively and is cheap
> (Platt's zeros are in the repo's reach).

## Verdict in one line

**True as stated, but the curve can only bound and never measure: the predicted information
is four orders of magnitude below what any sample of this kind can see.** The idea's content
survives as a *derived* law instead — $I(T) = n(T)/(x\ln 2)$ bits per gap, a flat
$1/(x\ln 2)$ bits per zero — which reproduces section 2's zero-phase row and the idea's own
$p/\log p$ threshold; and the measurement's real yield is two structural facts (the window
form of the truncated formula carries exactly the information of the point form, and an
experiment of this kind is void below $T \approx \pi x/W$).

## 1. What zeros are actually in the repo (checked, not assumed)

The brief's "Platt's zeros are in the repo's reach" is **false as stated — Platt's verified
zeros are not here.** What is here:

| file | content | precision |
|---|---|---|
| `writeup/data/riemann/odlyzko_zeros1.txt` | the **first 100 000** zeros, $\gamma_1 = 14.134725142$ to $\gamma_{100000} = 74920.827498994$ | 3e-9 (Odlyzko) |
| `writeup/data/riemann/zeros_40000_flint.txt` | the first 40 000, independent FLINT computation | 16 digits |
| `writeup/data/riemann/odlyzko_zeros3/4/5.txt` | zeros **numbered** $10^{12}+1$, $10^{21}+1$, $10^{22}+1$ onwards | high |

The `zeros3/4/5` tables are at heights $2.7\cdot10^{11}$ and above and are *not* an initial
segment, so they are useless for a truncated explicit formula, which needs **every** zero
below $T$. Cross-check of the two usable tables on their overlap (first 40 000):
max $|\Delta\gamma| = 2.972\cdot10^{-9}$ at index 21719, consistent with the stated 3e-9. At
$\ln p \approx 27.6$ that is a phase error of $8\cdot10^{-8}$ rad, irrelevant here.

**The ambiguity in "$T$ to $10^5$", resolved.** Height $T = 10^5$ needs $N(10^5) = 138\,069$
zeros and is **not reachable**; the other reading, the *first* $10^5$ zeros, is reachable
exactly and stops at height $74\,920.83$. The curve below is indexed by **height** (the
explicit formula truncates by height), and its ceiling is therefore
$T_{\max} = 74920.83$, which is the first $10^5$ zeros. Both readings are thus the same data
set at the ceiling, labelled differently.

## 2. The features, with the smoothing written out

With $\rho = 1/2 + i\gamma$ and a Gaussian kernel $k_\Delta$ of width $\Delta$ in the log
variable, the Weil form of the explicit formula at $L = \ln x$ reads

$$\sum_{n}\frac{\Lambda(n)}{\sqrt n}\,k_\Delta(\ln n - L) \;=\; 2\cosh(L/2)e^{\Delta^2/8}\;-\;\sum_{\gamma}e^{-i\gamma L}e^{-\gamma^2\Delta^2/2}\;+\;A(\Delta, L),$$

$A$ the archimedean term. The zero sum is real and equal to
$-2\sum_{\gamma>0}\cos(\gamma L)e^{-\gamma^2\Delta^2/2}$, so the registered **point feature**
is its truncation

$$Z_T(p) \;=\; -2\!\!\sum_{0<\gamma\le T}\!\!\cos(\gamma\ln p)\,e^{-\gamma^2\Delta^2/2},$$

i.e. $\sqrt p$ times the deviation from 1 of the smoothed von Mangoldt density at $p$. The
**window feature**, which is the actual rung-D object, is

$$W_T(p,h) \;=\; -2\!\!\sum_{0<\gamma\le T}\!\!\frac{1}{|\rho|}\Big[\sqrt{p+h}\,\cos(\gamma\ln(p+h) - \varphi_\gamma) - \sqrt p\,\cos(\gamma\ln p - \varphi_\gamma)\Big],\quad \varphi_\gamma = \arg\rho = \arctan 2\gamma,$$

the truncated estimate of $\psi(p+h) - \psi(p) - h$, with $h = 28 \approx \ln p$.

**Smoothing is not a free parameter at these heights** (exact, and it is why the registered
feature is the sharp cutoff). To matter for a gap one needs $\Delta p \lesssim \ln p$, i.e.
$\Delta \le 2.8\cdot10^{-11}$ at $p = 10^{12}$; then $\gamma\Delta \le 2.1\cdot10^{-6}$ for
every $\gamma \le 7.5\cdot10^4$ and the damping factor is $1 - 2\cdot10^{-12}$. Any smoothing
wide enough to damp the accessible zeros is already far wider than the gap. So in the whole
accessible range the smoothed and sharp features are the same function to twelve digits, and
idea 37's "the smoothing may be chosen asymmetric" has no purchase below $T \sim p/\ln p$.

## 3. The derived law: one flat rate per zero (`theory.py`, `theory.json`)

The zeros below $T$ perturb the local prime density at $x$ by, in relative terms,

$$\delta_T(x) \;=\; \frac{\|Z_T\|_{\rm rms}}{\sqrt x} \;=\; \sqrt{\frac{2\,n(T)}{x}},\qquad n(T) = \#\{0<\gamma\le T\},$$

since $2\sum_{j\le n}\cos\theta_j$ has mean square $2n$ at equidistributed phases. The next
gap is geometric with success $s$ (after the residues, $s = s_z$), whose Fisher information is
$I(s) = 1/(s^2(1-s))$, so a relative perturbation $\delta$ of $s$ costs
$\tfrac12(s\delta)^2I(s) = \delta^2/2(1-s)$ nats, and

$$\boxed{\;I(T) \;\approx\; \frac{n(T)}{x\ln 2}\ \text{bits per gap}\;}$$

**— a flat $1/(x\ln 2)$ bits per zero, independent of $T$.** Consequences, all computed:

* At $x = 2\cdot10^9$, $n = 50$ this gives $3.61\cdot10^{-8}$ bits, which **reproduces the
  "50 zero phases, $z=31$: predicted $4\cdot10^{-8}$" row of section 2**. That row's law was
  never written down in the log; this is it.
* At $x = 10^{12}$: $1.4\cdot10^{-11}$ ($T=50$), $9.4\cdot10^{-10}$ ($T=10^3$),
  $1.5\cdot10^{-8}$ ($T=10^4$), $1.44\cdot10^{-7}$ at the ceiling $T = 74921$,
  $2.0\cdot10^{-7}$ at height $10^5$.
* One bit arrives at $n(T) = x\ln 2$, i.e. $T = 1.88\cdot10^{11} = 0.188\,x$; the idea's
  threshold $n(T) = x/\ln x$ sits at $T = 0.0112\,x$. **So idea 41's "until
  $T \asymp p/\log p$" is reproduced up to a constant** — and both are $\asymp x$, which is
  the same place as section 5's measured $T \approx 1.5x$ for certainty and as Theorem S
  (section 302). Three independent routes now put the zero height at $\Theta(x)$: the
  measured resolution law, the sign-counting theorem, and this information rate.

The law also says what rung D can never be: the information is linear in the **number** of
zeros, so no reweighting, smoothing or choice of kernel changes the rate — only more zeros do.

## 4. The measurement (`prep.py`, `zsum.py`, `mi.py`)

Design, registered before any run: span $[10^{12}, 10^{12}+2.4\cdot10^9)$ sieved exactly
(86 855 480 primes), every 870th prime kept, $N = 99\,956$; targets $K_2$ and $K_{31}$ (the
rank of the next prime among the $z$-rough integers above $p$) by section 2's own convention;
estimator `gap/a2/lib.py::gain` **unchanged** (cross-fitted half split, table shrunk to the
marginal with $m = 20$, $K$ capped at the 0.99 quantile, 40 shuffled nulls); binning
section 2's `qbin`, 4 and 8 quantile bins. Held out: the top zero block (zeros 40 000–100 000,
giving $T = 50\,000$ and $74\,921$) and a second cell $[10^{13}, 10^{13}+2.4\cdot10^9)$
(80 178 443 primes, $N = 30\,048$).

Excess $=$ gain $-$ shuffled-null mean, in bits per gap. Cell $10^{12}$, 4-bin coding:

| $T$ | $n(T)$ | $Z_T$ on $K_2$ | $Z_T$ on $K_{31}$ | fake zeros on $K_{31}$ | predicted $I$ |
|---|---|---|---|---|---|
| 20 | 1 | $+0.00017$ (0.4) | $-0.00035$ (−1.6) | $-0.00035$ | 2e-12 |
| 100 | 29 | $+0.00017$ (0.4) | $-0.00035$ (−1.6) | $-0.00035$ | 4e-11 |
| 1 000 | 649 | $+0.00017$ (0.4) | $-0.00035$ (−1.6) | $-0.00035$ | 9e-10 |
| 3 000 | 2 469 | $+0.00025$ (0.6) | $-0.00034$ (−1.7) | $-0.00035$ | 3.6e-9 |
| 10 000 | 10 142 | $+0.00045$ (1.3) | $+0.00032$ (1.3) | $+0.00019$ | 1.5e-8 |
| 33 190 | 39 999 | $+0.00041$ (0.9) | $-0.00001$ (−0.0) | $+0.00023$ | 5.8e-8 |
| 50 000 *(held out)* | 63 519 | $+0.00072$ (1.6) | $+0.00003$ (0.1) | $+0.00021$ | 9.2e-8 |
| 74 921 *(held out)* | 100 000 | $-0.00013$ (−0.4) | $-0.00019$ (−0.8) | $-0.00031$ | 1.44e-7 |

(sd in brackets; null sd 0.0002–0.0005.) The held-out cell at $10^{13}$ repeats it: every
excess within 2.4 sd of zero at $T = 10^3, 10^4, 33190, 74921$, both targets, both codings.
Controls: position $+0.00017$ / $-0.00035$; fake zeros never differ from real by more than
1.1 sd; **positive control $p \bmod 30$ gives $+0.868$ bits at $K_2$ (1003 sd) and
$+0.0003$ at $K_{31}$** — the estimator sees arithmetic information where there is any and
nothing where there is none.

**Detection floor, calibrated** (`calib.py`, post-hoc). A synthetic feature that leaks the
target's quartile with probability $\varepsilon$ was injected: $\varepsilon = 3\cdot10^{-2}$
is seen (excess $+0.0022$ bits, 4.9 sd at $K_2$, 12.5 sd at $K_{31}$),
$\varepsilon = 10^{-2}$ is not (0.0 sd). So the floor is $\approx 2\cdot10^{-3}$ bits of true
information, matching the registered falsifier threshold.

**The bound, which is all the measurement can give:** at every height $T \le 74\,921$ and
both cells, the truncated zero sum carries

$$|I(Z_T\,;\,\text{gap} \mid p \bmod 31\#)| \;<\; 2\cdot10^{-3}\ \text{bits per gap},$$

against a predicted $1.4\cdot10^{-7}$. **Four orders of magnitude of slack: the curve is a
bound, not a measurement, and no sample size within reach changes that** — closing the gap
needs $N \sim 10^{14}$ primes, since the floor falls only as $N^{-1/2}$.

## 5. Two structural findings the measurement did give

**(a) Window $=$ point, exactly: the truncation cannot resolve the window at all.** Since
$((p+h)^\rho - p^\rho)/\rho = h\,p^{\rho-1}(1 + O(h\gamma/p))$ and
$h\gamma_{\max}/p = 28\cdot7.5\cdot10^4/10^{12} = 2.1\cdot10^{-6}$,

$$W_T(p,h) \;=\; \frac{h}{\sqrt p}\,Z_T(p)\,(1+\epsilon),$$

and measured (`wcheck.py`, corrected metric): $\max|W - \text{pred}|/\mathrm{rms}(W)$ is
$4.2\cdot10^{-4}$ at $T = 50\,000$, $4.6\cdot10^{-4}$ at the ceiling, with correlation
$0.999\,999\,994\,9$ and rms ratio $1 - 1.0\cdot10^{-6}$; the 4-bin codes of the two features
differ for 4 points in 25 000 at $T = 33\,190$ and 0 at $T = 50\,000$, and their measured
information agrees within the null. **So the rung-D window object carries exactly the
information of the point value and not one bit more**, at every accessible height. This is
the information-theoretic form of section 5's resolution law: a formula truncated at $T$ does
not see a window of length $h$, it sees $h$ times a derivative.

**(b) An experiment of this kind is void below $T \approx \pi x/W$** — a design law, derived
and then confirmed at two scales. Over a cell of width $W$ the fastest accessible component
turns by $\gamma_{\max}W/x$ radians, so for $T \lesssim \pi x/W$ the feature is **monotone in
$p$ across the whole cell** and its quantile bins are literally contiguous blocks of $p$:
the measurement is then of the position artefact, not of the zeros. Measured: at
$x = 10^{12}$, $W = 2.4\cdot10^9$ the predicted break is $T^{\ast} = 1309$, and the bins are
exactly contiguous (0 points off the main run) at $T \le 1000$ and break at $T = 3000$
(15.7 % off); at $x = 10^{13}$ the predicted break is $T^{\ast} = 13\,090$, and the bins are
exactly contiguous at $T \le 10^4$ and break at $T = 33\,190$ (21.7 %). In those rows the
analytic feature's gain is **identical to the position feature's to five decimals**
($-0.00236/-0.00253/0.00039$ at $10^{12}$), as is the fake-zero feature's. Half of idea 41's
nominal range, $T$ from 10 to about $10^3$, is therefore not a measurement of the zeros at
any cell width the machine can sieve, and a future run must fix $W \gg \pi x/T_{\min}$ first.

## 6. Clauses that failed

**3 (second half), failed as registered.** The previous gap at $z = 2$ gave $+0.146$ bits,
not the registered $>0.25$. Cause: **my threshold quoted section 2's 0.323 figure, which is
the feature `gprev_mod30`, while the feature I registered was `gprev_min20`** (section 2
measured 0.173 for it at $2\cdot10^9$). Repaired (`gprev.py`, post-hoc): `gprev_mod30` gives
$+0.3024$ bits at $10^{12}$ and $+0.3019$ at $10^{13}$ against section 2's $0.315$ at
$2\cdot10^9$ — reproduced; `gprev_min20` declines $0.180 \to 0.146 \to 0.135$ over
$2\cdot10^9 \to 10^{12} \to 10^{13}$. The substance of the clause holds under the right
feature; the registered number was mine and wrong.

**4, failed as registered, in its metric.** The registered falsifier was
$\max|W/\text{pred} - 1| > 10^{-4}$, and the measured maximum reached $1.38$ ($T = 10^4$) and
$4.76$ ($T = 33190$). Cause: the metric divides by a quantity that crosses zero — the median
relative error is $6\cdot10^{-5}$ to $4\cdot10^{-4}$ at every height. I chose a metric that
cannot be bounded. The corrected metric is in §5(a) and the claim survives in it; the
correction is labelled post-hoc in `wcheck.py`.

**4, code-agreement half, failed at two heights.** 4/25 000 (0.016 %) at $T = 33\,190$ and
8/25 000 at $T = 10^4$, inside the registered 0.1 %, but 413/25 000 (1.65 %) at $T = 20$ and
782/25 000 (3.13 %) at $T = 50$, outside it. Cause: at those heights *both* forms are nearly
constant across the cell (sd of $Z_{20}$ across the sample is 0.017 against a term size of 2),
so the bins are decided by the $1.2\cdot10^{-3}$ drift of $h/\sqrt p$ rather than by the zero
sum — finding 5(b) again, seen from the other side.

**6, conservative rather than wrong.** Contiguity was registered for $T \le 300$ and holds
through $T = 1000$ at $10^{12}$ and $T = 10^4$ at $10^{13}$; the registered bound was simply
loose, and the sharp form is 5(b)'s $T^{\ast} = \pi x/W$.

Passed: 1 (null at every $T$), 2 (flat: top-minus-$T{=}100$ is 0.00024 bits at $K_2$, 0.00034
at $K_{31}$), 3 (first half, by a factor four), 5 (fake zeros within 1.1 sd of real
everywhere, at every height and both cells), 7 (position control below 0.0004 bits), 8 (both
held-out runs at the null), 9 (the 3-sd bound is 7e-4 to 1.5e-3 bits).

## 7. What this closes for rung D, and what it does not

**Closes, quantitatively:** the rate. Each zero below height $T$ is worth $1/(x\ln 2)$ bits
of the next gap, flat in $T$, so the zeros are an $\Theta(x)$-sized object for this purpose
however they are weighted; and the window form of a truncated formula is informationally the
point form times $h$. Together with section 5 (measured $T \approx 1.5x$) and section 302
(Theorem S, $T\Delta \gg X$), rung D now has the same answer from a measurement, a theorem and
an information rate.

**Does not close:** everything above the ceiling. The accessible range stops at
$T = 7.5\cdot10^4$ and the interesting threshold is at $T \approx 10^{10}$–$10^{11}$: the
extrapolation spans six orders of magnitude and the measurement contributes nothing to it.
The law itself rests on two heuristics, named: (i) square-root cancellation in
$\sum_{\gamma\le T}\cos(\gamma\ln x)$, i.e. no conspiracy among low zeros at the point $p$
(true on average by Montgomery–Odlyzko pair correlation, not pointwise), and (ii) the Fisher
approximation to the Kullback–Leibler divergence, valid because $\delta_T \ll 1$ — which is
exactly what fails near the threshold $n(T) \approx x$, where the perturbation stops being
small and the expansion that produced the law breaks down. **The law is therefore reliable
where it says "nothing" and unreliable exactly where it says "one bit".** A sharper statement
at the threshold needs the pointwise second moment of the truncated sum, not its rms.

**No point.** The score stays 47: idea 41 was a measurement of a quantity the theory already
predicted to be unmeasurable, and it confirmed that, which is a closed loop rather than a step.

## Files

`PREDICTION.txt`, `REGISTERED.sha256`, `VERDICT_BEFORE_HELDOUT.txt`; `theory.py` +
`theory.json` (the law, no data); `prep.py` (exact segmented sieve and the targets),
`zsum.py` (the features), `mi.py` (the estimator, importing `gap/a2/lib.py` unchanged),
`wcheck.py` (corrected window metric), `gprev.py` (clause 3 repair), `calib.py` (detection
floor); outputs `mi_c12.json`, `mi_c12_top.json`, `mi_c13.json`, `c12_wcheck.json`,
`gprev.json`, `calib.json`, logs `mi_c12.log`, `heldout.log`.
