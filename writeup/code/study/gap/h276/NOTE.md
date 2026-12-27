# h276 — two owed measurement items from section 276 (h233)

Registered `PREDICTION.txt` (sha256 in `REGISTERED.sha256`) at 16:42 UTC 27 Dec 2026 before any
run; `VERDICT_BEFORE_HELDOUT.txt` hashed before the 1e13 and random-Y runs. Seed 8803 and
offsets, chosen distinct from h226 (5101), h232 (2027), h233 (3301) and from sections 314/316's
shared convention.

## The two originating sentences (section 276, quoted)

1. "**The Raabe collapse is half-effective:** $\mathcal B_{\rm bulk} = (0.617 \pm 0.014)k_b^{-1/2}$,
   i.e. $|B_{\rm bulk}| \asymp \sqrt\ell\,k^{-1/4}$, for which there is no derivation here" — and,
   in the same paragraph, "against $k_b$ the exponent is $-0.518$", with **no standard error** and
   fitted on **three** scales.
2. "The *direction* needs two-sided orders for $N_f \asymp Y^{1/4}$ and $\ell_f \asymp Y^{1/6}$;
   269 **proves** only the caps ... which bound the rate from one side ... and say nothing about
   the direction. The matching lower bounds are 269's island geometry plus $\rho$ and $\theta$
   staying bounded below, monotone over seven scales ($0.290 \to 0.374$, $0.135 \to 0.253$) but
   not proved."

Neither item is settled elsewhere in the log: section 318 (h274) prices $\Delta$, section 317
(h273) settles a different exponent, and section 269 states the caps only.

## A defect in my own registration, found before the main run and reported as mine

I registered P4 (reproduction of h233's three $B_{\rm bulk}$ values to 8 %) and then ran a
**full-octave** $Y$ window $[Y_c, 2Y_c)$, while `h226/frag.py` and `h232/decomp.py` both sample
$Y \in [Y_c, 1.2\,Y_c)$ with $X = \lfloor\sqrt{Y_c}\rfloor/2$ held fixed. Over an octave $\gamma_0
= Y/X^3$ varies by a factor 2 instead of 1.2, so $k_b \asymp \gamma^{-1/6}$ comes out
$(1.5/1.1)^{1/6} \approx 1.053$ smaller — the 4.9 % gap I first saw against h226's $K_b$
($12.678 \pm 0.067$ against their $13.331 \pm 0.048$, about $8\sigma$). I read both scripts before
registering and still registered a band across a convention difference. Rerun in the project's
convention, $K_b = 13.419 \pm 0.029$ against h226's $13.331 \pm 0.048$ (1.6$\sigma$) and
$28.964$ against $28.755$. **Both windows are reported below**, which turns the slip into the
run's best robustness check: two different $Y$-sampling conventions give different $(k_b, B_b)$
pairs at the same $Y_c$, and the law has to carry both.

A second deviation of mine, deliberate: section 276 formed $B_{\rm bulk} = 12Q_b/(N_b\ell_b)$ from
**h232's $Q_b$ (seed 2027) divided by h226's $N_b, \ell_b$ (seed 5101)** — a cross-sample
quotient. `bulk.py` takes all three from one pass per $Y$.

## Item 1 — settled, and section 276's exponent confirmed with an error bar

Five scales $10^8$–$10^{12}$, bootstrap over $Y$ (2000 resamples, `fit.py`):

| convention | slope $d\log B_b/d\log k_b$ | 95 % CI | $\sigma$ from $-1/2$ | $\sigma$ from $-1$ |
|---|---|---|---|---|
| $[Y_c, 1.2Y_c)$ (project's) | $\mathbf{-0.5176 \pm 0.0596}$ | $[-0.634, -0.406]$ | $-0.29$ | $+8.10$ |
| $[Y_c, 2Y_c)$ (octave) | $-0.4537 \pm 0.0557$ | $[-0.564, -0.347]$ | $+0.83$ | $+9.82$ |
| pooled, both (10 points) | $-0.4856$ | rms resid 0.0163 dex (3.8 %) | — | — |
| all 8 runs incl. held out + 2 random $Y$ ($k_b = 6.5$–$43.1$) | $-0.5423$ | rms resid 0.0325 dex (7.8 %) | — | — |

Section 276's $-0.518$ is reproduced **to three decimals**, and the derived full-Raabe $-1$ is
excluded at $8.1\sigma$. The constant $B_b\sqrt{k_b}$ is flat at $0.6673$ (project convention,
spread 3.9 %) and $0.6580$ (octave, 4.0 %) — about **8 % above** section 276's $0.617 \pm 0.014$,
which is the cross-sample quotient's bias; per scale the two agree inside P4's band ($+5.9$ % at
$10^{10}$, $+1.3$ % at $10^{12}$, $+7.7$ % at the held-out $10^{13}$).

## Item 2 — the missing side is the LOWER one, and it is now partly proved

$\rho = \ell_f/k_f$ and $\theta$ reproduce section 269 (seven scales, `rhotheta.py`): $\rho$
monotone $0.2904 \to 0.3742$ (269: $0.290 \to 0.374$), $\theta$ monotone $0.1348 \to 0.2529$
(269: $0.135 \to 0.253$), the layer integral recomputed from 269's formula. Both rise *toward*
their caps, so the caps are the upper side and the lower side was empty.

**Product bound (proved).** $|B_r| \le \ell_r/2$ termwise gives $\sum_{\rm frag}|B_r| \le N_f
\ell_f/2$, hence
$$N_f\,\ell_f \;\ge\; 2\sum_{\rm frag}|B_r| \;=\; 2 s_f \mu .$$
Verified at every run (ratios 3.52, 4.22, 4.90, 5.80, 7.18 on the ladder; 8.03, 5.52, 6.50 held
out). Dividing by the **proved** caps $\ell_f = O(Y^{1/6})$ ($\rho<1$ per fragment) and $N_f =
O(Y^{1/4})$ ($\theta\le1$), and using 269's measured flat total share (exponent $-0.0045 \pm
0.0073$):
$$N_f = \Omega(Y^{1/6}), \qquad \ell_f = \Omega(Y^{1/12}).$$

**What resists.** The slack in the product bound grows at $+0.0758$ per decade against $\sqrt\ell$'s
$1/12 = 0.0833$: the bound is loose by exactly $\sqrt\ell/(2c_f)$, so the gap between
$\Omega(Y^{1/6})$ and the claimed $\Theta(Y^{1/4})$ **is** the square-root-cancellation law
$|B_{\rm frag}| \asymp c_f\sqrt\ell$ (269 measured $c_f = 0.353, 0.361$; not proved). No proof
today, and I do not claim one.

## Clauses

P1, P2, P3, P5, P6, P7, P8 hold. **P4 holds only after the convention repair above** (it failed by
10–11 % on my first, octave, run — my registration fault, not section 276's defect). **P9 and H2
fail on the point estimate**: the two random non-power-of-ten $Y$ give $B_b\sqrt{k_b} = 0.7442$
($Y = 38471920663$) and $0.5679$ ($Y = 471829366501$), i.e. $+11.5$ % and $-14.9$ % against
$0.667$, outside the registered $[0.55, 0.70]$ at one end each. Each single-$Y_c$ run carries its
own SE of $0.048$–$0.055$ on that constant ($7$–$8$ %), so these are $1.4\sigma$ and $2.1\sigma$ —
consistent with the band, but **the band was registered too tight for runs of $nY = 24$–$40$**,
which is the fifth clause in today's batch to fail for a band stated without its sampling error,
and this one is mine. H1 holds ($0.6480$ at $10^{13}$, inside).

Files: `bulk.py` (one-pass measurement), `fit.py` (bootstrap fit, product bound), `rhotheta.py`,
`final.py`, data `w20.json`, `oct.json`, `heldout.json`, `fit.json`, `rhotheta.json`,
`final.json`, logs `w20.log`, `oct.log`.
