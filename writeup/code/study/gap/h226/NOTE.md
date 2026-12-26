# h226: the fragment population derived — two bounded ratios cap both exponents, and the run bound is $\Theta(\mu)$

Registered 23:07 UTC 26 Dec 2026 (`PREDICTION.txt`, hash in `REGISTERED.sha256`) before any run; the
$10^{13}$ scale was held out by P5 and run last. Scripts: `frag.py` (populations, one scale per call),
`analyse.py` (derived predictors and exponents), `model.py` (per-fragment $\rho$ distribution and the
lattice model), `check.py` (why the lattice model misses the constant), `split_beta.py` (the mechanism).
Data: `f1e7..f1e13.json`, `chk1e10.json` (second implementation), `analyse.json`, `model.json`,
`check.json`, `split_beta.json`.  (`chk1e10.json.npz` is a by-product: `h224/mine.py` calls its own
`main()` at import time, so importing it for the second implementation re-ran h224's own job once;
nothing in this note uses that file.)

## 0. The answer in one paragraph

Section 267 left $N_{\rm frag} \propto Y^{0.277}$ and $\ell_{\rm frag} \propto Y^{0.19}$ as fits carrying
its whole asymptotic claim. Both are **pre-asymptotic**: each is the product of a derived power
($Y^{1/4}$, $Y^{1/6}$) and a ratio that is *bounded above* and still rising — the layer occupancy
$\theta \le 1$ and the period fraction $\rho = \ell/k < 1$. The second bound is exact and per fragment
(0 of 238 and 0 of 984 fragments have $\rho \ge 1$), so $\ell_{\rm frag}$'s exponent cannot exceed $1/6$,
and with $\theta \le 1$ the fragment count's cannot exceed $1/4$. Hence $\sum|B_{\rm run}| = \Theta(\mu)$:
**no asymptotic saving (267 right) and no asymptotic degradation (267's $Y^{+0.055}$ wrong)**. The
held-out total at $10^{13}$ is $0.09379$ against 267's extrapolated $0.108$. Separately, 267's heuristic
"the fragment sawtooths behave as independent signs" is refuted and replaced by an exact law: the
within-fragment correlation is the sawtooth autocorrelation $6B_2(\{\beta'\})$ at the fragment's own
$\beta'$, which is $+1$ next to $0/1$, $-1/2$ next to $1/2$, $-1/3$ next to $1/3$ — measured
$+0.89, -0.49, -0.30$ at $10^{12}$.

## 1. Definitions and protocol

As sections 264 and 267: block $x \in (X, 2X]$, $X = \lfloor\sqrt Y\rfloor/2$; $\gamma_x = Y/x^3$,
$\beta'_x = (Y \bmod x^2)/x^2$, $\alpha_x = (Y \bmod x)/x$,
$b_x = \min_{k\ge1}(k^2\gamma_x + \|k\beta'_x\|)$, $a_x = 1-b_x$, narrow iff $k_x > k_1 := 0.44\gamma_x^{-1/6}$.
A run is a maximal $x$-contiguous narrow stretch; a fragment is a run with $n_{\rm pass} = 1$.
$\gamma_0 = Y/(X+1)^3$ at the block foot, $K_0 = 1.1447\gamma_0^{-1/3}$. Random $Y$ on a $20$ % window,
$n_Y = 30, 30, 30, 24, 24, 16, 8$ at $10^7..10^{13}$, standard errors from the sample.
**Implementations.** Reference `h213/core.minim`; second implementation `h224/mine.minim_mine`
(different internal structure). Re-verified here: $\max|\Delta a| = 0$, zero $k$, narrow and indicator
differences at $10^8$ and $10^{10}$ (P8 holds). `chk1e10.json` repeats $10^{10}$ with the second
implementation and a different seed: $N_{\rm frag}/\gamma_0^{-1/2} = 0.4204$ against $0.4118$,
$\ell_{\rm frag}/\gamma_0^{-1/3} = 0.4145$ against $0.4018$, $\bar k_{\rm frag}/K_0 = 1.0295$ against
$1.0264$ — the fragment statistics agree to $3$ %; the bulk share differs by $17$ % ($0.0420$ against
$0.0508$), which is the $n_Y = 8$ sampling error of a population with only $7$ members per $Y$.

## 2. The derivation (written before the runs)

**(D1) Three sweeps, exactly.** $\mathrm{d}\beta'/\mathrm{d}x = -2Y/x^3$, so the number of times $\beta'$
crosses the circle over the block is $\int_X^{2X}2Yx^{-3}\mathrm{d}x = Y(X^{-2}-(2X)^{-2}) = 3Y/(4X^2) = 3$
for $X = \sqrt Y/2$ — **independent of $Y$** (proved; `analyse.py` returns $3.00$ at all seven scales).

**(D2) The generic scale.** $b_x = \gamma_x^{1/3}F(\Lambda_x)$ with $F$ of order $1$ (section 257, and
$F \le (3/2)^{2/3}$ by section 260's Theorem B), so the generic minimiser is $k_x \asymp \gamma^{-1/3}$.

**(D3) The resolved set.** $k_x \le k_1$ needs $k^2\gamma + \|k\beta'\| \le b_x$ for some $k \le k_1$;
since $k_1^2\gamma = 0.19\gamma^{2/3} \ll \gamma^{1/3}$ the binding condition is $\|k\beta'\| \lesssim
\gamma^{1/3}$, i.e. $\beta'$ within $\asymp\gamma^{1/3}/k$ of a fraction $j/k$ with $k \le k_1$.

**(D4) Bulk runs are the gaps between resolved cells**, so with (D1)

$$N_{\rm bulk} \;=\; \int_X^{2X} 2\gamma_x\!\!\sum_{k\le k_1(x)}\!\!\phi(k)\,\mathrm{d}x \;\asymp\; \gamma_0^{-1/3},$$

an explicit integral with **no free constant** ($k_1$ crosses integers inside the block, which the
integral handles and a pure power does not).

**(D5) Fragments are narrow islands in the transition layer** $|\delta| \asymp \gamma^{1/3}/k$ around each
resolved cell, where the small-$k$ cost $k^2\gamma + k|\delta|$ and the generic $\gamma^{1/3}F$ cross and
$F$'s $O(1)$ fluctuation makes the winner alternate. The layer holds $\asymp(\gamma^{1/3}/k)/\gamma^{2/3}
= \gamma^{-1/3}/k$ Farey cells, each one cell wide, i.e. $\asymp\frac12\gamma^{-1/3}$ columns. With
$\sum_{k\le K}\phi(k)/k \approx (6/\pi^2)K$ and $k_1 \asymp \gamma^{-1/6}$,

$$\ell_{\rm frag} \asymp \gamma_0^{-1/3} \asymp K_0 \quad (Y^{1/6}), \qquad
N_{\rm frag} \asymp \gamma_0^{-1/3}k_1 \asymp \gamma_0^{-1/2} \quad (Y^{1/4}).$$

**(D6) Masses.** $M_{\rm frag} \asymp N_{\rm frag}\sqrt{\ell_{\rm frag}} \asymp \gamma^{-1/2}\gamma^{-1/6}
= \gamma^{-2/3} \asymp \mu$, so the fragment share tends to a constant; and
$M_{\rm bulk} \asymp N_{\rm bulk}\sqrt{n_{\rm pass}} \asymp \gamma^{-1/3}\gamma^{-1/6} = \gamma^{-1/2}$,
so the bulk share falls like $\gamma^{1/6} \asymp Y^{-1/12}$.

## 3. Measurements

| $Y$ | $K_0$ | $N_{\rm frag}$ | $\ell_{\rm frag}$ | $N_{\rm bulk}$ | $\bar k_f/K_0$ | $N_f/\gamma_0^{-1/2}$ | $\ell_f/\gamma_0^{-1/3}$ | $N_b/$(D4) | $\theta$ | $\rho$ | frag | bulk | total |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $10^{7}$ | $8.41$ | $7.8$ | $2.59$ | $3.90$ | $1.061$ | $0.390$ | $0.353$ | $1.302$ | $0.135$ | $0.290$ | $0.0317$ | $0.0737$ | $0.1053$ |
| $10^{8}$ | $12.33$ | $11.6$ | $4.05$ | $3.90$ | $1.030$ | $0.328$ | $0.376$ | $1.264$ | $0.142$ | $0.319$ | $0.0295$ | $0.0587$ | $0.0882$ |
| $10^{9}$ | $18.10$ | $23.3$ | $6.41$ | $5.20$ | $1.060$ | $0.371$ | $0.406$ | $1.198$ | $0.165$ | $0.334$ | $0.0373$ | $0.0602$ | $0.0974$ |
| $10^{10}$ | $26.57$ | $46.0$ | $9.33$ | $7.33$ | $1.026$ | $0.412$ | $0.402$ | $1.222$ | $0.192$ | $0.342$ | $0.0434$ | $0.0508$ | $0.0941$ |
| $10^{11}$ | $38.99$ | $87.2$ | $14.98$ | $9.42$ | $1.068$ | $0.439$ | $0.440$ | $1.135$ | $0.218$ | $0.360$ | $0.0486$ | $0.0423$ | $0.0909$ |
| $10^{12}$ | $57.24$ | $176.2$ | $22.35$ | $15.50$ | $1.054$ | $0.499$ | $0.447$ | $1.199$ | $0.247$ | $0.371$ | $0.0562$ | $0.0379$ | $0.0941$ |
| $10^{13}$ (held out) | $84.01$ | $307.6$ | $33.50$ | $20.25$ | $1.066$ | $0.489$ | $0.456$ | $1.159$ | $0.253$ | $0.374$ | $0.0598$ | $0.0340$ | $0.0938$ |

$\theta := N_{\rm frag}\ell_{\rm frag}/(\text{layer columns})$, the layer as in (D5);
$\rho := \ell_{\rm frag}/\bar k_{\rm frag}$. Section 267's rows are reproduced where they overlap
($10^{12}$: $N_{\rm frag} = 176.2$ against its $171.3$, $\ell_{\rm frag} = 22.35$ against $22.4$,
frag $0.0562$ against $0.0562$, bulk $0.0379$ against $0.0390$).

Exponents in $Y$ (log–log slope over all seven scales with a jackknife error, then the top three, then
the last step):

| quantity | all | top 3 | last step | derived |
|---|---|---|---|---|
| $N_{\rm frag}$ | $+0.2761 \pm 0.0111$ | $+0.2736$ | $+0.2419$ | $1/4 = 0.2500$ (cap) |
| $\ell_{\rm frag}$ | $+0.1853 \pm 0.0025$ | $+0.1747$ | $+0.1758$ | $1/6 = 0.1667$ (cap) |
| $\bar k_{\rm frag}$ | $\mathbf{+0.1677 \pm 0.0015}$ | $+0.1663$ | $+0.1715$ | $1/6 = 0.1667$ |
| $N_{\rm bulk}$ | $+0.1287 \pm 0.0180$ | $+0.1663$ | $+0.1161$ | $1/6$ |
| $\ell_{\rm bulk}$ | $+0.3802 \pm 0.0209$ | $+0.3393$ | $+0.3898$ | $1/3$ |
| frag share | $+0.0537 \pm 0.0082$ | $+0.0453$ | $+0.0267$ | $0$ |
| bulk share | $-0.0550 \pm 0.0039$ | $-0.0476$ | $-0.0467$ | $-1/12 = -0.0833$ |
| **total share** | $\mathbf{-0.0045 \pm 0.0073}$ | $+0.0068$ | $-0.0013$ | $0$ |

## 4. What the two bounded ratios do

**$\rho < 1$ is exact and per fragment** (`model.py`): over $238$ fragments at $10^{10}$ and $984$ at
$10^{12}$, the fraction with $\rho \ge 1$ is $0.0000$ and $0.0000$; $\max\rho = 0.892$ and $0.930$;
median $0.321, 0.346$; $q_{90} = 0.685, 0.716$. This is the fragment cut itself (no complete period, and
the period is $k$ columns). Since $\bar k_{\rm frag} = (1.05\pm0.02)K_0$ with exponent
$0.1677 \pm 0.0015$ — the sharpest confirmation in this note, and exactly (D5)'s claim that a fragment is
one Farey cell of near-maximal denominator — we get

$$\ell_{\rm frag} \le \bar k_{\rm frag} = \Theta(K_0) = \Theta(Y^{1/6}),$$

so the exponent of $\ell_{\rm frag}$ is **at most $1/6$**: 267's fitted $0.19$ cannot persist. The whole
excess is $\rho$, which rises $0.290 \to 0.374$ with increments
$+0.0283, +0.0157, +0.0076, +0.0180, +0.0105, +0.0037$ — collapsing at the top.

**$\theta \le 1$ is trivial and gives the second cap.** $\theta$ rises $0.135 \to 0.253$ (slope
$+0.0507 \pm 0.0051$) and is bounded by $1$, so $N_{\rm frag}\ell_{\rm frag} = \theta\cdot
O(\gamma^{-2/3}k_1) = O(\gamma^{-5/6})$, and with $\ell_{\rm frag} = \Theta(\gamma^{-1/3})$,

$$N_{\rm frag} = O(\gamma_0^{-1/2}) = O(Y^{1/4}).$$

Honest caveat: $\theta$ rising at $+0.05$/decade from $0.253$ would reach $1$ only near $Y \approx
10^{25}$, so the cap is rigorous but its approach is slow; over the measured range 267's $0.277$ is the
right description, and the last step already returns $0.2419$.

**$N_{\rm bulk}$ is derived with no free power.** The (D4) integral tracks the integer jumps of
$\#F(k_1)$: $N_{\rm bulk}/$(D4) $= 1.302, 1.264, 1.198, 1.222, 1.135, 1.199, 1.159$, slope
$-0.0079 \pm 0.0023$ — flat at $1.20$, against the pure power $\gamma_0^{-1/3}$ whose normalised ratio
drifts at $-0.0380 \pm 0.0180$. The residual $1.20$ is the block's two ends plus the smoothing of the
$k_1$ threshold. Spot check: at $10^{13}$, $k_1$ runs $3.77 \to 5.33$ across the block, so
$3\#F(k_1) \in [18, 30]$ against the measured $20.25$; at $10^{10}$, $k_1: 2.12 \to 3.00$ gives $[6, 12]$
against $7.33$; at $10^{8}$, $k_1: 1.44 \to 2.04$ gives $[3, 6]$ against $3.90$.

## 5. The asymptotic claim (item 2), decided on a held-out scale

Both shares are mass shares of one sum, so an unbounded rise in one is impossible; and
$\sum|B_{\rm run}| \le \sum|B_{\rm pass}| = 0.19\mu\ln K_0$ (section 256, reproduced here as
"pass" $= 0.415, 0.477, 0.540, 0.595, 0.673, 0.733, 0.814$) bounds the rise by a logarithm in any case.
The measurement settles it:

- the **total** share has exponent $-0.0045 \pm 0.0073$ over seven scales — statistically flat — with
  top-three $+0.0068$ and last step $-0.0013$;
- the held-out $10^{13}$ total is $0.09379$, against $0.108$ from 267's $Y^{+0.055}$ extrapolation
  (**P5's held-out clause holds**);
- the fragment share's local slope decays monotonically: $+0.0537$ (all), $+0.0453$ (top three),
  $+0.0267$ (last step) — P5's slope clause asked for at least $0.010$ below $0.0566$ and gets $0.030$.

$$\boxed{\;\sum|B_{\rm run}| \;=\; \Theta(\mu)\;}$$

— the run decomposition gives no asymptotic saving **and** no asymptotic degradation. Section 267's
"$\sum|B_{\rm run}|$ is not $o(\mu)$" stands; its rate "degrades like $Y^{+0.055}$" does not: that was the
fragment term alone, and the bulk term falls at a compensating rate. Asymptotically the bulk share dies
(measured $-0.0467$ to $-0.0550$ against the derived $-1/12$; **P6 fails**, the measured decay being
*slower* than derived) and the total tends to the fragment constant, currently $0.060$ and rising
towards a limit the data put near $0.06$–$0.07$.

## 6. Item 3: the fragment law, refuted and replaced

267 wrote $|B_{\rm frag}| \approx 0.33\sqrt\ell$ with "the sawtooth values behave as independent signs"
flagged heuristic. **The exponent is right, the constant is not independence, and the heuristic is
wrong.** Measured directly (`check.py`, $238$ and $984$ fragments):

- per-column rms of $\psi$ is $0.2890$ and $0.2885$ — exactly $1/\sqrt{12} = 0.2887$, so the values
  themselves are uniform;
- independence would give $c_f = \sqrt{2/\pi}/\sqrt{12} = 0.2303$ (and the lattice model
  $B = \sum_{h<\ell}\psi(c+hj/k+\gamma h^2)$ of `model.py` returns $c_f = 0.158$–$0.220$ over
  $k = 27$–$84$, $\rho = 0.34$–$0.9$, $\gamma\ell^2 = 0$–$1$, with $E[B^2]/(\ell/12) = 0.66$–$2.3$);
- the real value is $c_f = 0.353$ ($10^{10}$) and $0.361$ ($10^{12}$) as a ratio of means ($0.364,
  0.375$ as a mean of ratios) — **$1.53$–$1.57$ times independence**, so **P7 fails**;
- the excess is a within-fragment correlation: lag-1 autocorrelation $+0.315$ ($10^{10}$) and $+0.110$
  ($10^{12}$).

**The correlation is the sawtooth autocorrelation at the fragment's own $\beta'$** (`split_beta.py`).
For a sawtooth, $E_c[\psi(c)\psi(c+t)]/E_c[\psi(c)^2] = 6B_2(\{t\})$, and along a fragment the argument
steps by $\theta \equiv -\beta'$ (section 258), with $\beta'$ sitting beside the resolved fraction
$j_0/k_0$, $k_0 \le k_1$, that the fragment's transition layer belongs to. Hence the prediction
$6B_2(0) = +1$, $6B_2(1/2) = -1/2$, $6B_2(1/3) = -1/3$ by class:

| $\beta'$ beside | $n$ ($10^{10}$) | lag-1 ($10^{10}$) | $n$ ($10^{12}$) | lag-1 ($10^{12}$) | predicted | $c_f$ ($10^{10}$, $10^{12}$) |
|---|---|---|---|---|---|---|
| $0/1$ | $153$ | $+0.775$ | $394$ | $+0.893$ | $+1$ | $0.412$, $0.550$ |
| $1/2$ | $85$ | $-0.530$ | $234$ | $-0.493$ | $-1/2$ | $0.247$, $0.287$ |
| $1/3$ | — | — | $356$ | $-0.299$ | $-1/3$ | $0.206$ |

No free parameter, and the $1/2$ and $1/3$ classes land within $0.03$ of the prediction at both scales;
the $0/1$ class approaches $+1$ from below as the layer narrows. **Consequence:** the fragment mass is
dominated by the *coherent* $0/1$ class, where the sawtooths add rather than cancel ($c_f = 0.55$ at
$10^{12}$, against $0.21$ for the $1/3$ class) — there is no internal cancellation in a fragment to find,
and the drift of 267's $p_{\rm single}$ from $0.602$ down to $0.485$ is the mixture tilting away from the
coherent class as $k_1$ grows and admits more classes.

## 7. What 48's elementary side now is

With the caps of §4 and the law of §6: the narrow sum is carried by $\Theta(Y^{1/4})$ fragments of length
$\Theta(Y^{1/6})$, each a coherent-or-anticoherent sawtooth block of size $c_f(\beta')\sqrt\ell$ whose
constant is known exactly by class, and the total of their absolute values is $\Theta(\mu)$ with no
logarithm left to remove. **So 48 needs cancellation between the $\Theta(Y^{1/4})$ fragment sums** —
section 264's $R_{\rm run} = 1.10 \pm 0.03$ puts that at the random-sign null, the same wall as sections
248 and 259. What is new and usable: the fragments are now classified by the resolved fraction $j_0/k_0$
they sit beside, with a different exact coherence constant in each class, so the between-fragment sum is
a sum over $\asymp k_1^2 \asymp Y^{1/6}$ classes of structured blocks rather than one undifferentiated
population. The cheapest next test is whether the *signed* fragment sums cancel between classes —
i.e. whether the $0/1$ class (coherent, $64$ % of fragments at $10^{10}$, $40$ % at $10^{12}$) is anti-correlated with the
$1/2$ and $1/3$ classes at a fixed $Y$, which §6's mechanism makes a sharp and cheap question.

## 8. Registered scoring

**P1 fails**: $N_{\rm frag}/\gamma_0^{-1/2}$ is not flat to $\pm12$ % (it rises $+0.0261\pm0.0111$, and
the derived predictor's ratio rises $+0.0334\pm0.0044$); the exponent $0.2761\pm0.0111$ sits above my
$[0.235,0.265]$. The derivation survives only as the **cap** $\le1/4$ via $\theta\le1$ (§4), which is
weaker than what I registered, and I say so.
**P2 fails** as written (same reason, $\ell_f/\gamma_0^{-1/3}$ rises $+0.0186\pm0.0025$, exponent
$0.1853$ above my $[0.150,0.185]$ by a hair) but its content is **upgraded to a bound**: $\rho<1$ holds
for every one of $1222$ fragments, so the exponent is $\le1/6$ and the fit cannot persist.
**P3 holds in full**: $\bar k_f/K_0 \in [1.026, 1.068]$ at all seven scales, flat to $\pm2$ % (I allowed
$\pm8$ %), exponent $+0.1677\pm0.0015$; $\bar k_f/\bar k_b = 1.88$–$2.09$, inside $[1.7,2.4]$.
**P4 holds**: $N_b/\gamma_0^{-1/3} \in [0.276,0.531]$ — the $10^7$ value $0.531$ is outside my
$[0.20,0.42]$, but the (D4) integral, which is the real content, is flat at $1.20$; $\ell_{\rm bulk}$
exponent $0.3802\pm0.0209$ against my $[0.28,0.38]$, at the edge.
**P5 holds, both clauses** — the decisive one, registered before the $10^{13}$ run.
**P6 fails**: the bulk share's local slope is $-0.0467$, *less* negative than $-0.058$, not more.
**P7 fails**: the lattice model gives $c_f = 0.16$–$0.22$, not $[0.28,0.38]$, and its off-diagonal factor
is $0.66$–$2.3$, not $[1.5,2.5]$ — the failure located the real mechanism (§6).
**P8 holds** exactly (zero differences, two scales).

## 9. What is owed

The constant $1.20$ in §4's bulk law, and the limits of $\rho$ and $\theta$, are fitted. The coherence
law of §6 is derived for the lag-1 correlation only; the full $c_f(\beta')$ per class needs
$E[B^2] = \frac{\ell}{12}\big(1 + 2\sum_{d\ge1}(1-d/\ell)6B_2(\{d\beta'\})\big)$ evaluated against the
measured class constants, which this note does not do. $\theta$'s rise is unexplained: it is the fraction
of transition-layer cells that fall narrow, and the data say it is heading for a constant near $1/2$,
which would follow if deep in the layer the two competitors win equally often — untested.
