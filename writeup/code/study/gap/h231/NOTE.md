# h231 — the signs of the fragment sums (point 48)

Registered 23:47:04 UTC 26 Dec (`PREDICTION.txt`), addendum 23:5x UTC (`PREDICTION2.txt`, before the
held-out $10^{13}$ run only). Reference minimiser `../h213/core.py`; second implementation
`../h224/mine.py`. Scripts: `signs.py` (first, registered form), `dbg.py`, `signs2.py` (model-free),
`ana.py`, `sum.py`, `zed.py`, `why.py`, `xcheck.py`. Data `s1e10/s1e12/s1e13.json`, `z10/z12.json`.

## 0. What was asked and what the answer is

Everything in sections 256–271 measured **magnitudes**. This note measures **signs**.

**Verdict: the signs are equidistributed to our resolution, there is no usable sign structure, and
the fragment population's apparent sub-null cancellation is an artefact of the fragment/bulk cut —
the total over all narrow runs sits exactly at the random-sign null.**

## 1. P1 fails, and the declared tautology is not even exact

`PREDICTION.txt` declared in advance that "sgn(B) predictable from $(\ell,\theta,c)$" is a tautology,
since section 258 gives $B = \sum_{h<\ell}\psi(c+h\theta+\gamma h^2)$. **It is not even that.** The
sawtooth argument in the measurement base is $u = \alpha - a$, and $a_x$ is *not* frozen inside a
fragment, so with $a$ frozen at the fragment's first column the reconstruction leaves

| $Y$ | median residual | relative to median $\mid B\mid$ |
|---|---|---|
| $10^{10}$ | $0.0321$ | $0.041$ |
| $10^{12}$ | $0.0437$ | $0.037$ |
| $10^{13}$ | $0.0461$ | $0.031$ |

so $B$ is a function of $(\ell,\theta,c,\gamma)$ only to about $3.5$ %. P1 as registered (99.5 % within
$10^{-9}$) **fails outright**: measured $0.0000$. Everything below therefore uses the *model-free*
first harmonic on the true arguments, $Z=\sum_h e(u_h)$, $B \approx -\mathrm{Im}(Z)/\pi$,
$\varphi=\arg(Z)/2\pi$.

## 2. The phases are equidistributed (P3, P4)

| $Y$ | $n_Y$ | $N_{\rm frag}/Y$ | $\ell$ | $D^{\ast}(c)$ | $D^{\ast}(\varphi)$ | $\mid\sum e(c)\mid/\sqrt N$ | $\mid\sum e(\varphi)\mid/\sqrt N$ |
|---|---|---|---|---|---|---|---|
| $10^{10}$ | 400 | $46.6$ | $9.43$ | $0.1060$ | $0.0978$ | $0.319$ | $0.546$ |
| $10^{12}$ | 150 | $172.5$ | $22.36$ | $0.0573$ | $0.0527$ | $0.436$ | $0.352$ |
| $10^{13}$ | 60 | $303.4$ | $33.72$ | $0.0455$ | $0.0383$ | $0.343$ | $0.303$ |

Both discrepancies fall like $\ell^{-1/2}$ (finite-sample), and the exponential sums sit well inside
the null band $[0,3]$. The offset $c$ is **not** pinned by the cell geometry. Phase-bin counts are
flat (at $10^{13}$: $1484$–$1555$ about a mean $1517$, within $2.5$ %) while the binned signed sums
run $-1167, -2376, -2871, \dots, +2912, +2431, +1045$ — the pure $m=1$ sinusoid, summing to $+79$
against $\sum|B| = 38698$. **The cancellation of $\sum B$ is the cancellation of $\sin$ over a
uniform phase.**

## 3. The one sign effect: a $1/\ell$ count bias (P5 fails at $10^{10}$)

$p(+) - \tfrac12 = +0.01374$ ($z=3.75$), $+0.00643$ ($z=2.07$), $+0.00404$ ($z=1.09$), so the pooled
P5 band $[0,3]$ fails at $10^{10}$. But the product with the fragment length is constant:

$$(p(+)-\tfrac12)\cdot\ell = 0.1296,\; 0.1439,\; 0.1362 \quad (\pm 5\ \%),$$

a boundary/parity effect of the short incomplete sawtooth, **not** a structural bias. Registered as
Q1 before the held-out run: $p(+) = 0.5042 \pm 0.004$ at $10^{13}$ from the $10^{12}$ value and
$\ell \sim Y^{0.1835}$ — **measured $0.50404 \pm 0.00371$, three decimals**, with $\ell$ predicted
$34.1$ against $33.72$. Mean $B$ per fragment stays at $\pm 0.004$: the count bias is compensated by
the magnitudes, so it does not move $\sum B$.

## 4. The sub-null, and why it is not a saving

The exact null statistic is $Z_Y=\sum_{\rm frag}B/\sqrt{\sum_{\rm frag}B^2}$, which has
$\mathrm{rms}=1$ under random signs. Measured (`zed.py`, `why.py`, independent seeds):

| $Y$ | rms$(Z)$ fragments | rms$(Z)$ sign-flip control | adjacency $\sum B_iB_{i+1}/\sum B^2$ | rms$(Z)$ bulk | rms$(Z)$ **all narrow runs** |
|---|---|---|---|---|---|
| $10^{10}$ | $0.5222 \pm 0.0302$ | $1.0230 \pm 0.0591$ | $-0.1556$ | $1.1438$ | $\mathbf{1.0428}$ |
| $10^{12}$ | $0.3902 \pm 0.0225$ | $1.0522 \pm 0.0607$ | $-0.1195$ | $1.1705$ | $\mathbf{1.0641}$ |

The sign-flip control returns $1$, so the estimator is sound and the fragment sub-null is real
($17\sigma$, $32\sigma$). Adjacent anti-correlation explains part of it ($1+2\cdot(-0.156) = 0.689$
against the realised $0.273$), the rest being longer-range. **But the bulk is super-null by the
matching amount and the total is at the null**, with $\mathrm{corr}(S_{\rm frag},S_{\rm bulk}) =
-0.19, -0.08$. The fragment/bulk cut manufactures two anti-correlated halves out of one null sum —
h219's cut mechanism and h220's between-band compensation, one level down. The quantity 48 needs is
the total, and it is at $1.04$–$1.06$.

## 5. Where that leaves 48

Scaling over $10^{10}$–$10^{13}$: $N_{\rm frag}\sim Y^{0.273}$, $\ell\sim Y^{0.185}$,
$|B|_{\rm typ}\sim Y^{0.110}$, $\mathrm{rms}(\sum_{\rm frag}B)\sim Y^{0.180}$, and
$\mathrm{rms}(\sum B)/\mu \sim Y^{-0.154}$ (fragments) and $Y^{-0.139}$ (all narrow runs:
$0.0295, 0.0156$). So **in truth the narrow sum is already $Y^{0.14}$ below $\mu$** — 48 would hold
with room to spare — and the obstruction is exactly that this is the random-sign null, which
section 271 proves only for the *second moment*.

Sharpest statement of the elementary side, as registered: *the magnitudes obey the exact
parameter-free law of 269/271; the signs are equidistributed to resolution $1/\sqrt{N_{\rm frag}}
\approx Y^{-1/8}$ per $Y$, so a relative bias $\varepsilon$ needs $\varepsilon^{-2}Y^{-1/4}$ sample
years to detect; and the only sign structure found, a $1/\ell$ count bias, is magnitude-compensated.*

## 6. Protocol and scoring

Two implementations agree exactly (`xcheck.py`): max$|\Delta a| = 0$, zero $k$, fragment-count and
$\sum B$ differences over $874$ fragments at $10^{10}$ and $10^{12}$. Random $Y$ on a $20$ % window,
sign-flip controls on every null, $10^{13}$ held out behind P6/Q1–Q5.

**Fails:** P1 (outright, §1); P2 (sign agreement $0.836, 0.731, 0.699$ against $\ge 0.85$, correlation
$0.886, 0.841, 0.828$ against $\ge 0.90$ — the $m=1$ reduction degrades as $\ell$ grows); P5's pooled
clause at $10^{10}$; Q4 (a ratio with no error bar: $0.00164, 0.00049, 0.00204$ is noise about zero,
as the per-$Y$ $t = +0.35, -0.17, +0.68$ confirm). **Holds:** P3, P4 in substance (their
$D^{\ast}\le0.06$ clauses fail at $10^{10}$ only), P6 via Q1 (three decimals), Q2, Q3, Q5.
**Unregistered and the main finding:** §4.

Owed: the constant $0.137 \pm 0.006$ in the $1/\ell$ bias is not identified ($4/\pi^3 = 0.129$ is
within $1.3\sigma$ but unverified); the longer-range part of the fragment anti-correlation is
measured, not derived.
