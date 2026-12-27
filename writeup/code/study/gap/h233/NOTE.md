# h233 — does the fragment weight tend to 1?

Registered `PREDICTION.txt` 00:34:45 UTC 27 Dec 2026 (`REGISTERED.sha256`), before any run; the held-out
$10^{11}$ (Q5) was computed last, after Q1–Q4 were written up. Objects exactly as section 275 / h232 §1:
top octave $X < x \le 2X$, $X = \lfloor\sqrt Y\rfloor/2$; $\psi_x = \{\alpha_x - a_x\} - \frac12$; narrow
$= \{k_x > 0.44\gamma_x^{-1/6}\}$; runs the maximal blocks of consecutive narrow $x$; a run with exactly
one $(k,n,j)$ passage a *fragment*; $B_r = \sum_{x\in r}\psi_x$, $Q_A = \sum_{r\in A}B_r^2$,
$w_{\rm frag} = \sum_Y Q_{\rm frag}/\sum_Y Q$. Reference minimiser `h213/core.minim`, cross-checked
against h224's `minim_mine`. Measured inputs are **re-used** from h226 (`f1e*.json`, populations) and
h232 (`d1*.json`, second moments); only the held-out $10^{11}$ is a new run.

## 1. The bracket, exactly (proved)

Write $\mathcal B := E_c[B^2]\big/(\ell/12)$, so $\mathcal B = 1$ is the independent-signs value. Section
271's identity $E_c[B^2] = \frac{\ell}{12}\big[1+2\sum_{d<\ell}(1-d/\ell)6B_2(\{d\theta\})\big]$ is, after
inserting $B_2(\{x\}) = \pi^{-2}\sum_{m\ge1}m^{-2}\cos 2\pi mx$ and resumming the Fejér kernel,

$$E_c[B^2] \;=\; \frac{1}{2\pi^2}\sum_{m\ge1}\frac{1}{m^2}\,\big|D_\ell(m\theta)\big|^2,
\qquad D_\ell(\varphi) = \frac{\sin \pi\ell\varphi}{\sin \pi\varphi},$$

since $\sum_{h,h'<\ell}\cos\!\big(2\pi m(h-h')\theta\big) = |\sum_{h<\ell}e(mh\theta)|^2$. **Proved**, and it
is 271's identity in closed form: the $\theta$-average of $|D_\ell|^2$ is $\ell$, returning
$\frac{\ell}{2\pi^2}\zeta(2) = \ell/12$ and hence 271's $\int_0^1 E_c[B^2]\,\mathrm{d}\theta = \ell/12$.
A fragment has $\gamma\ell^2 < 1$ **by definition**, so its quadratic term is below one cycle and the
step is effectively linear — the identity applies to fragments without further hypothesis.

## 2. The two populations, derived

**Fragments (D2).** By 269 a fragment sits in the transition layer beside a fraction $j_0/k_0$ with
$k_0 \le k_1$, at distance $|\delta| \asymp \gamma^{1/3}/k_0$, and has $\ell \asymp \gamma^{-1/3}$. Hence
the drift over the fragment is $\tau := k_0\delta\ell \asymp 1$ — the critical regime. Writing $m = rk_0$,
$\{m\theta\} = \{rk_0\delta\}$ is small and $|D_\ell| \approx \ell\,|\mathrm{sinc}(\pi r\tau)|$, so

$$\mathcal B_{\rm frag} \;\approx\; 1 + \frac{6\ell}{\pi^2k_0^2}\,S(\tau),
\qquad S(\tau) = \sum_{r\ge1}\frac{\mathrm{sinc}^2(\pi r\tau)}{r^2},$$

i.e. **coherence linear in $\ell$ with class weight $k_0^{-2}$** (note $S(1) = 0$: an exactly one-cycle
drift kills the enhancement). This is 271's measured class pattern in closed form, and it predicts the
class ordering $0/1 \gg 1/2 \gg 1/3$ with weights $1, \frac14, \frac19$.

**Bulk (D3).** A bulk run holds $q = \ell/k$ complete periods, and Raabe's
$\sum_{h<k}\psi(c+h/k) = \psi(kc)$ collapses each to a single $O(1)$ term (the collapse proved to
$1.5\cdot10^{-9}$ in section 255), so with independent signs across periods $E[B^2] \asymp q/12$ and
$\mathcal B_{\rm bulk} \asymp 12/k_b$: **decaying**.

**The ratio (D4).** With $N_b\ell_b \approx n_{\rm nar}$ (measured $1.489\cdot10^6$ against
$n_{\rm nar} = 1.4927\cdot10^6$ at $10^{13}$, $99.8$ %),

$$\frac{1-w}{w} \;=\; \frac{Q_b}{Q_f} \;=\; \frac{N_b\ell_b\,\mathcal B_b}{N_f\ell_f\,\mathcal B_f}
\;\asymp\; \frac{n_{\rm nar}\,\mathcal B_b}{N_f\,\ell_f^2}.$$

## 3. What the measurements say (Q1, Q2 — existing data, no new run)

| $Y$ | $w_{\rm frag}$ | $T^2_{\rm frag}$ | $T^2_{\rm bulk}$ | $T^2$ | $2P$ | $\mathcal B_f$ | 271's $\kappa$ | $\mathcal B_b$ | $Q_b/Q_f$ |
|---|---|---|---|---|---|---|---|---|---|
| $10^{10}$ | $0.1062 \pm 0.0056$ | $0.2487$ | $1.4445$ | $1.3170$ | $-0.0005$ | $2.1234$ | $2.0990$ | $0.1692$ | $8.419$ |
| $10^{12}$ | $0.1553 \pm 0.0053$ | $0.1234$ | $1.6334$ | $1.3789$ | $-0.0200$ | $2.5595$ | $2.5820$ | $0.1181$ | $5.440$ |
| $10^{13}$ | $0.1897 \pm 0.0073$ | $0.0825$ | $1.4441$ | $1.1361$ | $-0.0498$ | $3.0996$ | $3.1020$ | $0.0917$ | $4.273$ |

**Q2 holds far inside its band.** $\mathcal B_f$ reproduces 271's pooled $\kappa = \sum B^2/\sum(\ell/12)$
to $1.2$ %, $0.9$ % and $0.08$ % — two different data sets (h232 seed 2027; h228/h226) and two different
definitions agreeing, which fixes the bracket normalisation used throughout.

**Q1: the sign is right, the rate is wrong, and the bulk law is $k_b^{-1/2}$, not $k_b^{-1}$.**
$\mathcal B_b$ decays, at $-0.0873$ per decade of $Y$ against my registered $-0.167 \pm 0.06$ — **the rate
clause fails**, and so does the value clause (measured $\mathcal B_b$ is $5.3$, $3.5$, $3.1$ times below
$12/k_b$). Against $k_b$ itself the exponent is $\mathbf{-0.518}$: $\mathcal B_b\,k_b^{1/2} = 0.6179,
0.6332, 0.5993$ is **flat to $2.2$ %** over three scales while $\mathcal B_b\,k_b = 2.256, 3.395, 3.918$
rises by $1.74\times$. So the Raabe collapse is **half-effective**: the measured law is
$\mathcal B_{\rm bulk} = (0.617 \pm 0.014)\,k_b^{-1/2}$, i.e. $|B_{\rm bulk}| \asymp \sqrt\ell\,k^{-1/4}$.
(D3) over-collapses, presumably because a bulk run spans many $(k,n,j)$ passages and only the within-passage
periods collapse; **this is the one input of the derivation that is measured rather than derived, and it is
flagged as such.** Three points cannot exclude $k_b^{-1}$ with a prefactor still rising toward $6$, but the
$k_b^{-1/2}$ fit is ten times flatter.

**The fragment coefficient drifts as the class mixture widens.** $(\mathcal B_f-1)/\ell_f = 0.1205,
0.0698, 0.0627$, so the implied $S\langle k_0^{-2}\rangle = \frac{\pi^2}{6}\times$ that $= 0.198, 0.115,
0.103$ — falling, not constant ($30$ % spread). That is the direction (D2) predicts: as $k_1 \asymp
\gamma^{-1/6}$ admits more classes, $\langle k_0^{-2}\rangle$ falls, and 271's measured class shares give
$\sum_{k_0}\pi_{k_0}k_0^{-2} = 0.507 \to 0.449$ from $10^{12}$ to $10^{13}$, an $11$ % fall per decade
against the measured $10$ %. The series $\sum\pi_{k_0}k_0^{-2}$ converges, so asymptotically
$\mathcal B_f \asymp \ell_f$ with an $O(1)$ constant.

## 4. The limit (the answer), and the rate

Insert the two bracket laws and 269's population orders ($n_{\rm nar} = \Theta(Y^{1/2})$,
$k_b \asymp Y^{1/6}$, $N_f \asymp Y^{1/4}$, $\ell_f \asymp Y^{1/6}$, $\mathcal B_f \asymp \ell_f$):

$$\frac{Q_b}{Q_f} \;\asymp\; \frac{Y^{1/2}\cdot Y^{-1/12}}{Y^{1/4}\cdot Y^{1/6}\cdot Y^{1/6}}
\;=\; Y^{5/12-7/12} \;=\; Y^{-1/6}
\qquad\big(Y^{-1/4}\ \text{with (D3)'s } \mathcal B_b \asymp k_b^{-1}\big).$$

**So $w_{\rm frag} \to 1$, with $1-w_{\rm frag} \asymp Y^{-1/6}$ on the measured bulk law and $Y^{-1/4}$ on
the derived one.** Both exponents are strictly negative; the answer does not depend on which bulk law holds,
only the rate does.

**What the limit rests on, stated exactly.** The *direction* needs two-sided orders for $N_f$ and $\ell_f$,
not the caps. Section 269 **proves** only the caps — $\rho = \ell_f/\bar k_{\rm frag} < 1$ for every
fragment ($0$ of $238$, $0$ of $984$) and $\theta \le 1$ — which bound the *rate* from one side
($Q_b/Q_f = \Omega(Y^{-1/4})$: $w$ cannot approach $1$ faster than that) and say nothing about the
direction. The matching lower bounds come from 269's island geometry ($\ell_{\rm frag} \asymp \gamma^{-1/3}$,
$N_{\rm frag} \asymp \gamma^{-1/3}k_1 \asymp \gamma^{-1/2}$, each island one Farey cell wide, confirmed by
$\bar k_{\rm frag}/K_0 = 1.026$–$1.068$), which 269 marks derived-not-proved, together with $\rho$ and
$\theta$ staying bounded below — observed over seven scales ($\rho: 0.290 \to 0.374$, $\theta: 0.135 \to
0.253$, both monotone), not proved. **That is the whole gap between "derived" and "proved" here.**

**Q3 holds.** Evaluating (D4) with the *measured* populations and the two *derived* brackets, with
$S\langle k_0^{-2}\rangle$ set to $1$: $w_{\rm derived} = 0.0655, 0.2286, 0.3450$ against measured
$0.1062, 0.1553, 0.1897$ — ratios $0.617, 1.472, 1.819$, all inside the registered factor $3$, though my
predicted *direction* (low by $2$–$3\times$) is wrong above $10^{10}$.

**Q4 holds.** The measured $Q_b/Q_f$ decays at $-0.0977$ per decade, inside $-0.099 \pm 0.03$, and slower
than every derived rate — the measured range is pre-asymptotic, exactly as registered, and the three
estimates of the crossover $w = \frac12$ are

| from | $w = 1/2$ at |
|---|---|
| extrapolating the measured trend $Y^{-0.0977}$ | $Y \approx 10^{19.5}$ |
| calibrated asymptotic $Y^{-1/6}$ | $Y \approx 10^{16.8}$ |
| derived (Raabe) $Y^{-1/4}$ | $Y \approx 10^{15.5}$ |

against the $10^{21}$ the directive quoted from the raw $w$ trend. All finite; the spread is the measure of
how pre-asymptotic the brackets still are (the "$1$" in $\mathcal B_f = 1 + 0.10\,\ell_f$ is still a third
of it at $10^{13}$).

## 5. Q5, held out (`heldout.py`, `h1e11.json`, 150 random $Y$, seed 3301, new run)

$w_{\rm frag}(10^{11}) = \mathbf{0.1329 \pm 0.0055}$ against the registered $0.13 \pm 0.035$, and
$\mathrm{rms}(S_f/\sqrt{Q_f}) = 0.4272$ against the registered $[0.35, 0.52]$: **both clauses hold**. The
populations reproduce h226 at a different seed ($N_f = 86.90$ against $87.25$, $\ell_f = 15.05$ against
$14.98$), and on $12$ of the $Y$ the reference minimiser and h224's agree with $\max|\Delta B| = 0$ and
**zero** fragment-flag differences. Over four scales $w = 0.1062, 0.1329, 0.1553, 0.1897$ with slope
$+0.0823$.

## 6. What this gives point 48, both ways (directive item 3)

By Theorem C (275), $T^2 = w\,T_f^2 + (1-w)\,T_b^2 + 2P$. Measured: $T_f^2$ decays at $-0.159$ per decade,
$T_b^2$ is flat ($+0.004$, value $1.44$–$1.63$), and $w \to 1$ is now derived. Hence $T^2 \to 0$ **iff
$T_f^2 \to 0$ as well** — which is measured, not derived, and is not supplied by anything above. Granting
both, the consequence is a second-moment statement and nothing more:

- the narrow sum would be $o\big(\sqrt{\textstyle\sum_r B_r^2}\big)$ **in mean square over $Y$**;
- in size that is already small: $\sqrt{Q}/\mu = 0.02587, 0.01532, 0.01146$ and
  $\mathrm{rms}(S)/\mu = 0.02969, 0.01799, 0.01221$ at $10^{10}, 10^{12}, 10^{13}$ — i.e. $\approx Y^{-0.14}$,
  section 274's figure reproduced on a third data set. **In truth 48 holds with room; the size was never the
  obstruction.**
- $T^2$ itself shows no decay yet ($1.3170, 1.3789, 1.1361$) because the bulk term $(1-w)T_b^2 = 1.17$ at
  $10^{13}$ swamps $wT_f^2 = 0.016$: the decay of $T^2$ begins only past the crossover of §4.

**Still owed for 48, precisely.** A mean-square bound gives $|C_{\rm nar}| = o(\mu)$ for all but $o(1)$ of
$Y$ — almost every $Y$, which is what Theorem N already has. The pointwise upgrade needs one of: a moment
of order $2s \ge 6$ (section 248 caps the counting route at $s \le 3/2$, and 250 proved that cap sharp for
any coefficient-blind method); a short-window increment argument (247's lemma is proved, but 256 measures
the admissible window as retaining $\rho = 0.81$ of the variance); or a pointwise structural bound, of which
nothing in the elementary picture supplies one. **$w_{\rm frag} \to 1$ sharpens the mean-square side and
moves nothing on the pointwise side** — section 259's objection stands untouched, and the heavy tail
(p99 $= 46$–$155$ of $\sum|S_c|/|S_{\rm tot}|$, 271) is why.

## 7. Scoring and own errors

**Q1 fails** on both its numeric clauses (rate $-0.0873$ against $-0.167\pm0.06$; value $3.1$–$5.3\times$
below $12/k_b$ against "within $3$"), but $\mathcal B_b$ is *not* rising, so by my own registered verdict
rule the answer is still YES. **Q2 holds** ($\le 1.2$ %). **Q3 holds** (factor $0.62$–$1.82$), its direction
clause wrong. **Q4 holds** ($-0.0977$). **Q5 holds** on both clauses, held out.

Own errors: (i) my (D3) Raabe argument over-collapses the bulk by a square root — the measured law is
$k_b^{-1/2}$ and I have no derivation of the exponent $-\frac12$, which is now the derivation's one measured
input; (ii) I predicted the derived $w$ would come out *low* at every scale, whereas it overshoots from
$10^{12}$ on, so the agreement in Q3 is two-sided luck as much as calibration; (iii) importing h232's
`decomp` and h224's `mine` ran their `main()` on import (one wasted $10^{11}$ pass before I stripped the
top-level calls into `_decomp.py`, `_mine.py`); (iv) the first version of §4 quoted 269's caps as if they
gave the limit, which they do not — they bound the rate only, and §4 now says so.

Files: `PREDICTION.txt`, `REGISTERED.sha256`, `analyse.py`, `laws.py`, `heldout.py`, `_decomp.py`,
`_mine.py`, `meas.json`, `h1e11.json`.
