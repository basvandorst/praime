## 320. The two measurement items owed since section 276: the bulk $k^{-1/2}$ exponent **confirmed with an error bar** ($-0.518 \pm 0.060$, full Raabe excluded at $8.1\sigma$), and the missing side of the $N_f$, $\ell_f$ orders identified as the **lower** one and partly proved (h276; [`../gap/h276/NOTE.md`](../gap/h276/NOTE.md), `bulk.py`, `fit.py`, `rhotheta.py`, `final.py`, six json)

Registered [`gap/h276/PREDICTION.txt`](../gap/h276/PREDICTION.txt) 16:42 UTC 27 Dec 2026 before any
run, verdict hashed before the held-out $10^{13}$ and the two random $Y$; seed 8803 and offsets,
distinct from h226's 5101, h232's 2027, h233's 3301 and sections 314/316's shared convention.
Bookkeeping-grade by design: three live statements cite these numbers and an exponent with no
error bar is not evidence.

**The two sentences, quoted from section 276.** (A) "**The Raabe collapse is half-effective:**
$\mathcal B_{\rm bulk} = (0.617 \pm 0.014)k_b^{-1/2}$ ... for which there is no derivation here",
with "against $k_b$ the exponent is $-0.518$" — no standard error, three scales. (B) "The
*direction* needs two-sided orders for $N_f \asymp Y^{1/4}$ and $\ell_f \asymp Y^{1/6}$; 269
**proves** only the caps ... and say nothing about the direction. The matching lower bounds are
269's island geometry plus $\rho$ and $\theta$ staying bounded below, monotone over seven scales
($0.290 \to 0.374$, $0.135 \to 0.253$) but not proved." Neither is settled elsewhere: 317 settles a
different exponent, 318 prices $\Delta$, 269 states the caps only.

**1. A registration fault of mine, found before the main run.** I registered a reproduction band
and then sampled $Y \in [Y_c, 2Y_c)$, while [`h226/frag.py`](../gap/h226/frag.py) and
[`h232/decomp.py`](../gap/h232/decomp.py) both sample $Y \in [Y_c, 1.2\,Y_c)$ at fixed
$X = \lfloor\sqrt{Y_c}\rfloor/2$. Over an octave $\gamma_0 = Y/X^3$ varies by $2$ rather than
$1.2$, so $k_b \asymp \gamma^{-1/6}$ lands $(1.5/1.1)^{1/6} = 1.053$ low — exactly the $4.9$ %
gap I first measured against h226 ($K_b = 12.678 \pm 0.067$ against their $13.331 \pm 0.048$,
$\approx 8\sigma$). I had read both scripts and still registered across the difference. Repaired:
$K_b = 13.419 \pm 0.029$ against $13.331 \pm 0.048$ ($1.6\sigma$), and $28.964$ against $28.755$.
**Both conventions are now reported, which turns the slip into this run's best control.** Second,
deliberate deviation: section 276 formed $B_{\rm bulk} = 12Q_b/(N_b\ell_b)$ from **h232's $Q_b$
(seed 2027) over h226's $N_b,\ell_b$ (seed 5101)** — a cross-sample quotient; `bulk.py` takes all
three from one pass per $Y$ (exact integer $(Y \bmod x^2)/x^2$, `h213/core.py` = h210's safe
stopping rule).

**2. The bulk exponent, with its error bar (item A, settled).** Five scales $10^8$–$10^{12}$,
bootstrap over $Y$, $2000$ resamples:

| convention | slope $d\log B_b/d\log k_b$ | 95 % CI | $\sigma$ from $-\tfrac12$ | $\sigma$ from $-1$ |
|---|---|---|---|---|
| $[Y_c,1.2Y_c)$ (the project's) | $\mathbf{-0.5176 \pm 0.0596}$ | $[-0.634,-0.406]$ | $-0.29$ | $+8.10$ |
| $[Y_c,2Y_c)$ (octave) | $-0.4537 \pm 0.0557$ | $[-0.564,-0.347]$ | $+0.83$ | $+9.82$ |
| pooled over both ($10$ points) | $-0.4856$ | rms resid $0.0163$ dex ($3.8$ %) | — | — |
| all $8$ runs, $k_b = 6.5$–$43.1$ | $-0.5423$ | rms resid $0.0325$ dex ($7.8$ %) | — | — |

Section 276's $-0.518$ is reproduced **to three decimals**, and the derived full-Raabe exponent
$-1$ is excluded at $\mathbf{8.1\sigma}$ — so "the Raabe collapse is half-effective" is now a
measured statement with a bar on it, not a three-point fit. The pooled row is the new content:
**two different $Y$-sampling conventions put their $(k_b, B_b)$ pairs on one line to $3.8$ %**, so
this is a law in $k_b$ and not an artefact of how $Y$ is drawn.

**3. The constant moves, and section 276's is biased low.** $B_b\sqrt{k_b} = 0.6921, 0.6459,
0.6565, 0.6982, 0.6436$ (mean $\mathbf{0.6673}$, spread $3.9$ %) in the project's convention and
$0.6580$ (spread $4.0$ %) over the octave, against section 276's $0.617 \pm 0.014$. The $\approx
8$ % excess is the cross-sample quotient: per scale the two agree inside the registered $8$ % band
($+5.9$ % at $10^{10}$, $+1.3$ % at $10^{12}$, $+7.7$ % at the held-out $10^{13}$), but the pooled
constant does not. **Amendment owed to section 276:** "$\mathcal B_{\rm bulk} = (0.617 \pm
0.014)k_b^{-1/2}$" $\to$ the constant measured consistently is $0.667 \pm 0.012$, and the exponent
should be quoted as $-0.518 \pm 0.060$. No conclusion of 276 changes: it needs only that
$\mathcal B_b$ decays and is not rising, and $|B_{\rm bulk}| \asymp \sqrt\ell\,k^{-1/4}$ stands.

**4. The missing side is the lower one (item B).** $\rho = \ell_f/k_f$ is monotone
$0.2904 \to 0.3187 \to 0.3344 \to 0.3420 \to 0.3600 \to 0.3705 \to 0.3742$ over $10^7$–$10^{13}$
(269's $0.290 \to 0.374$, reproduced to $\le 0.0005$; increments collapsing to $+0.0037$), and
$\theta$ is monotone $0.1348 \to 0.2529$ (269's $0.135 \to 0.253$, to $\le 0.0002$, layer integral
recomputed from 269's own formula). Both rise **toward** their caps, so the caps are the upper
side and the lower side was empty.

**Proposition (product bound; proved).** Since $|B_r| \le \ell_r/2$ termwise,
$\sum_{\rm frag}|B_r| \le N_f\ell_f/2$, hence

$$N_f\,\ell_f \;\ge\; 2\sum_{\rm frag}|B_r| \;=\; 2 s_f\mu , \qquad s_f = \text{fragment share of } \mu .$$

Verified at every run: ratios $3.52, 4.22, 4.90, 5.80, 7.18$ on the ladder and $8.03$ ($10^{13}$),
$5.52$, $6.50$ (two random $Y$) held out. Dividing by the **proved** caps $\ell_f = O(Y^{1/6})$
($\rho<1$ for every fragment, 269) and $N_f = O(Y^{1/4})$ ($\theta \le 1$), and using 269's
measured flat total share (exponent $-0.0045 \pm 0.0073$),

$$N_f = \Omega(Y^{1/6}), \qquad \ell_f = \Omega(Y^{1/12}).$$

So the orders are **sandwiched** where before there was no lower side at all:
$N_f \in [Y^{1/6}, Y^{1/4}]$, $\ell_f \in [Y^{1/12}, Y^{1/6}]$, with the measured exponents
($0.2895$, $0.1827$ here; $0.2761 \pm 0.0111$, $0.1853 \pm 0.0025$ in 269) sitting *above* both
caps over the measured range — 269's "pre-asymptotic" reading, independently reproduced at a new
seed and a second window.

**5. What resists, quantitatively.** The slack in the product bound grows at $+0.0758$ per decade
against $\sqrt\ell$'s $1/12 = 0.0833$: the bound is loose by exactly $\sqrt\ell/(2c_f)$, so **the
gap between $\Omega(Y^{1/6})$ and the claimed $\Theta(Y^{1/4})$ is precisely the
square-root-cancellation law** $|B_{\rm frag}| \asymp c_f\sqrt\ell$ (269 measured
$c_f = 0.353, 0.361$; not proved). That is the same square-root demand Theorem N makes one level
up, and no proof of it is available here. The two-sided orders therefore remain **conditional on
one measured law**, which is a smaller and sharper debt than "not proved".

**Clauses.** P1, P2, P3, P5, P6, P7, P8 hold. **P4 holds only after the convention repair** — it
failed by $10$–$11$ % on my first run, my fault and not a defect in 276. **P9 and H2 fail on the
point estimate**: the two random non-power-of-ten $Y$ give $B_b\sqrt{k_b} = 0.7442$
($Y = 38471920663$) and $0.5679$ ($Y = 471829366501$), $+11.5$ % and $-14.9$ % against $0.667$ and
outside the registered $[0.55,0.70]$ at one end each; each run's own SE on that constant is
$0.048$–$0.055$ ($7$–$8$ %), so they are $1.4\sigma$ and $2.1\sigma$ — consistent with the band,
but **the band was registered too tight for runs of $nY = 24$–$40$**. That is the fifth clause in
today's batch to fail for a band stated without its sampling error (h262's P2, h267's P3(b),
h270's P2, h273's P6), and this one is mine. H1 holds ($0.6480$ at $10^{13}$).

**Score 47**, unmoved: both items were bookkeeping, and both are now quoted with the bar or the
proof they were missing.
