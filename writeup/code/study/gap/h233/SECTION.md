## 276. The fragment weight does tend to 1, and that is a mean-square gain only (h233)

Section 275 left point 48's elementary side on one derivable question: the fragment sub-null is genuine but
the fragments carry only $w_{\rm frag} = 0.106, 0.155, 0.190$ of $\sum_r B_r^2$, so does
$w_{\rm frag} \to 1$? Registered [`gap/h233/PREDICTION.txt`](../gap/h233/PREDICTION.txt) 00:34:45 UTC
27 Dec 2026 before any run; the held-out $10^{11}$ computed last. Populations re-used from h226, second
moments from h232; derivation first, as 275 asked.

**The bracket in closed form (proved).** With $\mathcal B := E_c[B^2]/(\ell/12)$ — so $\mathcal B = 1$ is the
independent-signs value — section 271's identity resums into

$$E_c[B^2] \;=\; \frac{1}{2\pi^2}\sum_{m\ge1}\frac{1}{m^2}\Big|\frac{\sin \pi\ell m\theta}{\sin \pi m\theta}\Big|^2 ,$$

because $\sum_{h,h'<\ell}\cos(2\pi m(h-h')\theta) = |\sum_{h<\ell}e(mh\theta)|^2$; the $\theta$-average of
$|D_\ell|^2$ is $\ell$, returning 271's $\ell/12$. A fragment has $\gamma\ell^2 < 1$ *by definition*, so its
step is linear to within one cycle and the identity applies with no extra hypothesis.

**The two population laws.** By 269 a fragment sits beside a fraction $j_0/k_0$, $k_0 \le k_1$, at distance
$|\delta| \asymp \gamma^{1/3}/k_0$, with $\ell \asymp \gamma^{-1/3}$; hence the drift
$\tau := k_0\delta\ell \asymp 1$, the $m = rk_0$ terms dominate, and

$$\mathcal B_{\rm frag} \approx 1 + \frac{6\ell}{\pi^2k_0^2}S(\tau),\qquad
S(\tau) = \sum_{r\ge1}\frac{\mathrm{sinc}^2(\pi r\tau)}{r^2}$$

— coherence *linear* in $\ell$, class weight $k_0^{-2}$, reproducing 271's class ordering
$0/1 \gg 1/2 \gg 1/3$ with weights $1, \frac14, \frac19$, and $S(1) = 0$. For the bulk, Raabe's
$\sum_{h<k}\psi(c+h/k) = \psi(kc)$ (collapse proved to $1.5\cdot10^{-9}$ in 255) should collapse each of the
$q = \ell/k$ complete periods to one $O(1)$ term, giving $\mathcal B_{\rm bulk} \asymp 12/k_b$.

**Measured.** $\mathcal B_f = 12Q_f/(N_f\ell_f)$ reproduces 271's pooled $\kappa$ to $1.2$ %, $0.9$ % and
$0.08$ % ($2.1234/2.0990$, $2.5595/2.5820$, $3.0996/3.1020$) across two data sets — the normalisation is
fixed. $\mathcal B_b$ **decays**, but at $-0.0873$ per decade of $Y$, not the registered $-0.167$: against
$k_b$ the exponent is $-0.518$, and $\mathcal B_b k_b^{1/2} = 0.6179, 0.6332, 0.5993$ is flat to $2.2$ %
while $\mathcal B_b k_b$ rises $1.74\times$. **The Raabe collapse is half-effective:**
$\mathcal B_{\rm bulk} = (0.617 \pm 0.014)k_b^{-1/2}$, i.e. $|B_{\rm bulk}| \asymp \sqrt\ell\,k^{-1/4}$, for
which there is no derivation here — a bulk run spans many $(k,n,j)$ passages and only the within-passage
periods collapse. This exponent is the derivation's one measured input.

**The answer.** With $N_b\ell_b \approx n_{\rm nar}$ ($99.8$ % at $10^{13}$),

$$\frac{1-w}{w} = \frac{Q_b}{Q_f} = \frac{N_b\ell_b\mathcal B_b}{N_f\ell_f\mathcal B_f}
\asymp \frac{Y^{1/2}\cdot Y^{-1/12}}{Y^{1/4}\cdot Y^{1/6}\cdot Y^{1/6}} = Y^{-1/6}
\qquad (Y^{-1/4}\ \text{with the full Raabe law}),$$

so $\mathbf{w_{\rm frag} \to 1}$: the exponent is strictly negative under either bulk law, and only the rate
depends on which. The *direction* needs two-sided orders for $N_f \asymp Y^{1/4}$ and $\ell_f \asymp Y^{1/6}$;
269 **proves** only the caps ($\rho < 1$ on $0$ of $238$ and $0$ of $984$ fragments, $\theta \le 1$), which
bound the rate from one side ($Q_b/Q_f = \Omega(Y^{-1/4})$) and say nothing about the direction. The matching
lower bounds are 269's island geometry plus $\rho$ and $\theta$ staying bounded below, monotone over seven
scales ($0.290 \to 0.374$, $0.135 \to 0.253$) but not proved. **That is the whole gap between derived and
proved.**

**Scoring.** Q1 fails on both numeric clauses but $\mathcal B_b$ is not rising, so the registered verdict rule
answers YES; Q2 holds to $\le 1.2$ %; Q3 holds — (D4) with measured populations and derived brackets gives
$w = 0.0655, 0.2286, 0.3450$ against $0.1062, 0.1553, 0.1897$, ratios $0.617, 1.472, 1.819$, inside the
registered factor $3$, though my predicted direction was wrong; Q4 holds — the measured $Q_b/Q_f$ decays at
$-0.0977$, inside $-0.099 \pm 0.03$ and slower than every derived rate, so the range is pre-asymptotic, and
$w = \frac12$ sits at $10^{19.5}$ (measured trend), $10^{16.8}$ (calibrated $Y^{-1/6}$) or $10^{15.5}$
(Raabe $Y^{-1/4}$). **Q5, held out** ([`gap/h233/heldout.py`](../gap/h233/heldout.py), 150 random $Y$, seed
3301): $w_{\rm frag}(10^{11}) = 0.1329 \pm 0.0055$ against the registered $0.13 \pm 0.035$ and
$\mathrm{rms}(S_f/\sqrt{Q_f}) = 0.4272$ against $[0.35, 0.52]$ — both clauses hold, the populations reproduce
h226 at a new seed, and the two minimisers agree with $\max|\Delta B| = 0$ and zero fragment-flag
differences. Over four scales $w = 0.1062, 0.1329, 0.1553, 0.1897$, slope $+0.0823$.

**What 48's elementary side then needs.** By Theorem C, $T^2 = wT_f^2 + (1-w)T_b^2 + 2P$ with $T_f^2$ decaying
at $-0.159$ and $T_b^2$ flat at $1.44$–$1.63$; so $T^2 \to 0$ **iff $T_f^2 \to 0$ too**, which is measured and
not derived, and nothing above supplies it. $T^2$ shows no decay yet ($1.3170, 1.3789, 1.1361$) because
$(1-w)T_b^2 = 1.17$ swamps $wT_f^2 = 0.016$ at $10^{13}$; the decay begins past the crossover. Granting both,
the yield is $|C_{\rm nar}| = o(\sqrt{\sum_r B_r^2})$ **in mean square over $Y$** — and in size the sum is
already there: $\mathrm{rms}(S)/\mu = 0.02969, 0.01799, 0.01221$ at $10^{10}, 10^{12}, 10^{13}$, section
274's $\approx Y^{-0.14}$ on a third data set. **48 holds with room; the size was never the obstruction.** A
mean-square bound gives all but $o(1)$ of $Y$, which Theorem N already has. The pointwise upgrade still needs
a moment of order $2s \ge 6$ (248 caps the counting route at $s \le 3/2$, 250 proved that cap sharp for any
coefficient-blind method), or a short-window increment (247 proved, but 256 measures the admissible window as
keeping $\rho = 0.81$ of the variance), or a pointwise structural bound the elementary picture does not
contain. So: the elementary side's limit object is now identified and its weight derived, the mean-square
side is sharpened, and 259's objection — with the heavy tail behind it (p99 $= 46$–$155$) — is where the next
break has to come. The two candidates it leaves are the window parity of point 49 and the rank-two input,
neither of which is coefficient-blind.

Notes [`gap/h233/NOTE.md`](../gap/h233/NOTE.md), code [`gap/h233/analyse.py`](../gap/h233/analyse.py),
[`gap/h233/laws.py`](../gap/h233/laws.py), [`gap/h233/heldout.py`](../gap/h233/heldout.py), data
[`gap/h233/meas.json`](../gap/h233/meas.json), [`gap/h233/h1e11.json`](../gap/h233/h1e11.json).
