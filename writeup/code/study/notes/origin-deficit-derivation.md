# The origin deficit of the pinned sieve: the mirror term is a Hardy–Littlewood four-point quantity

21 December 2026. Question: EXPERIMENTS.md §12 Q1, §15; toy of [loop20dec/RESULTS_loop20dec.md](../prereg/loop20dec/RESULTS_loop20dec.md) §8. Code: [`origin/mirror.py`](origin/mirror.py), [`origin/mirror_w.py`](origin/mirror_w.py) (scratch `/tmp/claude-1000/s/547778661442/scratchpad/orig/`, to be moved into `prereg/loop20dec/`).

## Setup

$P = \prod_{p \le z} p$, $s(n) = 1_{(n,P)=1}$ (period $P$, $s(-n) = s(n)$), $g_h(n) = s(n)s(n+h)$, so $g_h(-n-h) = g_h(n)$. Window $[1, X]$, even lags $2 \le h \le X/2$, weights $W(n) = w(n)w(n+h)$ ($w \equiv 1$ raw, or $w = \rho/d(n)$ with $d$ the density in geometric blocks). Statistic and Poisson scale

$$E_y(h) = \sum_{n=1}^{X} W(n)\bigl(g_h(n+y) - C(h)\bigr),\quad C(h) = \prod_{p \le z}\Bigl(1 - \frac{\nu_p(h)}{p}\Bigr),\quad D = \sum_h\sum_n W(n)^2 g_h(n).$$

Generic reference $E_{\mathrm{gen}}(h) = \mathbb{E}_y E_y(h)^2$ over all translates $y \bmod P$ (= random classes, by CRT). Deficit $\Delta = \sum_h [E_0(h)^2 - E_{\mathrm{gen}}(h)]$.

## Derivation

**Step 1 (proved).** $\rho_h(m) = S_4(0,h,m,m+h) - C(h)^2$, $S_4 = \prod_p (1 - \nu_p(\{0,h,m,m+h\})/p)$: the HL density of two $h$-pairs at separation $m$, exact for the periodic pattern (checked against the FFT autocorrelation, $4\cdot10^{-17}$). Then $E_{\mathrm{gen}}(h) = \sum_{n,n'} W(n)W(n')\rho_h(n'-n)$. Checked: all 30030 translates at $z = 13$ agree to 5 digits; 3000 translates at $z = 17$ to 0.2 %.

**Step 2 (proved).** With $g_h - C = \sum_{\theta\ne0}\hat g(\theta)e(\theta n)$ ($\theta = a/d$, $d \mid P$) and $G(\theta) = \sum_n W(n)e(\theta n)$: $E_0 = \sum_\theta \hat g(\theta)G(\theta)$. In $E_0^2$ the pairs $\theta' = \theta$ give $E_{\mathrm{gen}}$; the pairs $\theta' = -\theta$ give, by the evenness of $g_h$ about $-h/2$,

$$M(h) = \sum_{\theta\ne0}\hat g(\theta)^2 G(\theta)^2 = \sum_{n,n'=1}^{X} W(n)W(n')\,\rho_h(n+n'+h),$$

so $E_0^2 = E_{\mathrm{gen}} + M + F$ ($F$: $\theta' \ne \pm\theta$). $M$ is the HL four-point cross-correlation of the window with its mirror image $[-X-h, -1-h]$ (second pair $(-n'-h, -n')$). Raw weights: with $\Phi_h(t) = \sum_m \rho_h(m)(X - |m-t|)_+$, $E_{\mathrm{gen}} = \Phi_h(0)$, $M = \Phi_h(X+1+h)$, and for the window $[y+1, y+X]$: $M_y = \Phi_h(X+1+h+2y)$.

**Step 3 (proved).** (i) $\Phi_h = \rho_h * \mathrm{Tri}$ is positive-definite with $\Phi_h(0) = E_{\mathrm{gen}}$: the window centred on the symmetry point has $M = E_{\mathrm{gen}}$, the doubling of §8b. (ii) A Poisson pattern ($\rho_h \propto \delta_0$) has $\Phi_h(t) = 0$ for $t \ge X$: no deficit. The mirror term is the equidistribution error of $\prod_{p\le z}(1 - \nu_p(m)/p)$ over $m \in [h, 2X+h]$ under a triangle of base $2X \ll P$. (iii) Fade: $M_y/E_{\mathrm{gen}}$ at $z = 17$, $X = 8192$, $y/X = 0, \tfrac18, \tfrac14, \tfrac12, 1, 2, 4, 8$: $-0.134, -0.070, -0.107, -0.117, +0.038, +0.036, +0.006, +0.006$ (computed): negative to $X/2$, gone from $X$ on, the toy's profile.

**Not derived.** The sign and size of $\Phi_h(X+1+h)$ (a finite sum, computed below), and $F$: the deviation of the pinned pattern's window–mirror-window four-point count from HL. Its degenerate configurations $n = n'$ (the symmetric quadruples $\{n, n+h, -n-h, -n\}$) contribute $\approx +D$ against an HL value near 0, compensated by $n \ne n'$; the net $F$ is as large as $M$, of either sign.

## Numerical test

Raw weights, exact periodic toys (`mirror.py small`):

| $z$ | $X$ | $u$ | $e_{\mathrm{gen}}$ | $\Delta/E_{\mathrm{gen}}$ | $M/E_{\mathrm{gen}}$ | $M/\Delta$ | §8n |
|---|---|---|---|---|---|---|---|
| 13 | 1024 | 2.70 | 0.0460 | $-0.295$ | $-0.318$ | 1.08 | 1.04 |
| 13 | 2048 | 2.97 | 0.0245 | $-0.238$ | $-0.103$ | 0.43 | 0.37 |
| 13 | 4096 | 3.24 | 0.0138 | $-0.057$ | $-0.012$ | 0.21 | 0.58 |
| 17 | 4096 | 2.94 | 0.0267 | $-0.249$ | $-0.082$ | 0.33 | 0.50 |
| 17 | 8192 | 3.18 | 0.0142 | $-0.170$ | $-0.133$ | 0.79 | — |

(§8n: pairs inside the window, density-normalised; the two statistically comparable cases agree.) Weighted statistic (`mirror_w.py`): at $z = 31$, $X = 2^{14}$ ($u = 2.83$) $\Delta/E_{\mathrm{gen}} = -0.107$, $M/E_{\mathrm{gen}} = -0.161$, $M/D = -0.76$ %. From $X = 2^{16}$ on the bare main term fails: the origin window's pair density exceeds $d(n)^2 S_z(h)$ by $+0.48$ % (mean of $E_0/\sum W\,C$ over lags at $z = 61$, $X = 2^{17}$; $-0.10$ % at $2^{14}$), the same in both classes of $h$; its square is the size of $E_{\mathrm{gen}}$, so $\Delta$ needs the $W$-conditioned pipeline of the earlier rounds. $M/D$ is exact without it:

| $z$ | $X$ | $u$ | $M/D$ (%) | $M/E_{\mathrm{gen}}$ | measured deficit, % of $D$ (§8, §8d, §8f) |
|---|---|---|---|---|---|
| 61 | $2^{17}$ | 2.87 | $-0.78$ | $-0.143$ | 0.8 ($2^{18}$, $z = 64$, $-22$ %) |
| 128 | $2^{18}$ | 2.57 | $-1.28$ | $-0.122$ | 1.06 ($2^{20}$, $z = 128$); 1.0 ($2^{20}$, $z = 256$) |
| 256 | $2^{16}$ | 2.00 | $-2.30$ | $-0.082$ | 0.4–0.8 ($2^{18}$–$2^{23}$) |
| 1024 | $2^{20}$ | 2.00 | $-2.19$ | $-0.066$ | 0.4–0.8; primes vs HL 1.0–1.4 |

## Class weight

Ratio $3 \nmid h : 3 \mid h$ of the deficit in % of each class's $D$ (X35: pinned 0.82, primes 1.6). Measured here (raw toys, $X \le 8192$): 1.75, 2.6, 0.9, 1.1, 1.6; predicted by $M$ alone: 1.56, 0.88, $-0.73$, 0.35, 1.16. At $u = 2$ ($M$ only): 0.90 ($2^{16}$), 0.91 ($2^{20}$); at $u = 2.6$–$2.9$: 1.00, 1.09. $M$ is nearly class-neutral, close to the pinned 0.82, far from the primes' 1.6.

## What transfers to the primes

At $u = 2$ the pattern in $[1, x]$ is $\{1\} \cup \{\text{primes in } (\sqrt{x}, x]\}$, so the identity holds verbatim: the primes' origin window has a mirror term equal to the HL four-point cross-correlation of the window with its mirror image, built from the primes $\le \sqrt{x}$ alone: $-2.2$ % of $D$, flat from $2^{16}$ to $2^{20}$, right sign, 2–4 times the measured deficit. Not transferred: $F \approx +1.4$ % of $D$ at $u = 2$ is not derived, and the primes' class weight 1.6 is not in $M$.

## Verdict

Identities proved and checked (step 1 to 5 digits; step 2 reproduces §8n's mirror shares). The mirror term is an explicit HL four-point sum with the right sign, the right fade and the right order of magnitude (0.8–2.3 % of $D$), but it does not determine the deficit: the remainder $F$ (HL's failure for the window–mirror-window cross count of a symmetric pattern, dominated by the degenerate symmetric quadruples) is of the same size. That is the open question in sharper form.
