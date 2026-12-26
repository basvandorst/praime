# h208 — the break of section 249: net increment instead of total variation

Registered 13:48 UTC 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`), runs 13:50–14:05 UTC.
Definitions unchanged from `../h206/real_window.py` (imported, not copied): block $B=(X,2X]$,
$\gamma_x=Y/x^3$, $\beta_x=\{Y/x^2\}$, $\alpha_x=\{Y/x\}$, $a_x=1-\min_{k\le w}(k^2\gamma_x+\|k\beta_x\|)$,
$\mathrm{ind}_x=\mathbf 1[\alpha_x\ge a_x]$, $V_{\rm mod}=\sum_{x\in B}\mathrm{ind}_x$,
$S=V_{\rm mod}-\sum_x c'\gamma_x^{1/3}$, $c'=0.692543$, $K_0=1.1447\gamma^{-1/3}$,
$\mu=c'\ln2\,Y^{1/3}$.

## 1. The task

Section 249 proposed one break of its constant 2.5228: each $m$ with $x\mid m$ gives a down-crossing
at the wrap and an up-crossing within $x$ in $Y$, "and the pair cancels unless split by the window's
end", so the *net* change should be $o(H\ln 2)$ and admit $\delta>2.52$, where the window mean is
genuinely weaker than the pointwise value. Task: prove or refute the pairing, and decide whether a net
bound exists and what it buys.

## 2. Lemma P (proved)

**Lemma P.** Fix $x$ and a window on which $a_x$ is constant. Then
$\mathrm{ind}_x=\mathbf 1[\{Y/x\}\ge a_x]$ is the indicator of $\bigcup_{n}[(n+a_x)x,(n+1)x)$.
*Proof.* $\{Y/x\}\ge a_x$ iff $Y/x-\lfloor Y/x\rfloor\ge a_x$ iff $Y\ge(\lfloor Y/x\rfloor+a_x)x$; with
$n=\lfloor Y/x\rfloor$ this is $Y\in[(n+a_x)x,(n+1)x)$. $\square$

Consequences, all used below: (a) per period exactly one up-crossing (at $(n+a_x)x$) and one
down-crossing (at $(n+1)x$, the wrap, where $\alpha_x$ drops by 1); (b) the up-crossing precedes its
wrap by the **pair span** $L_x=(1-a_x)x$; (c) $\mathbb E[1-a_x]=c'\gamma_x^{1/3}$ is the vertex law and
$\gamma_x^{1/3}x=Y^{1/3}$ exactly, so $\mathbb E[L_x]=c'Y^{1/3}$ **independently of $x$** across the band;
(d) the down-crossing count over a window is $\sum_{Y_0<m\le Y_0+H}d_B(m)$ (Lemma 3R of 249) and the
up-crossing count is the same count with each wrap shifted back by $L_x$.

Verification (`pairing.py`, `pairing.json`), fine grid over a window $H=0.346Y^{1/3}$ at
$(Y,X)=(10^8,5000),(10^8,3600),(10^9,15811)$:

| check | $10^8$, 5000 | $10^8$, 3600 | $10^9$, 15811 |
|---|---|---|---|
| per-$x$ wraps $=$ per-$x$ band divisors | True | True | True |
| $\mathrm{ind}_x$ off at $L_x+0^-$, on at $L_x+0^+$ (of $n_x$) | 5000/5000 | 3600/3600 | 15811/15811 |
| columns with #up $=$ #down | 4818/5000 | 3420/3600 | 15403/15811 |
| $\overline{L_x}/Y^{1/3}$ (vs $c'=0.692543$) | 0.6924 | 0.6874 | 0.6924 |
| $\max_x\lvert\Delta a_x\rvert$ over the window | 6.8e−5 | 9.5e−5 | 2.3e−5 |
| … as a fraction of $\overline{1-a_x}$ | 1.5e−3 | 1.5e−3 | 7.5e−4 |

The columns with #up $\ne$ #down are the window-boundary cases (one crossing inside, its partner
outside), 3.6 %, 5.0 %, 2.6 % of columns — the unpaired crossings themselves.

**P5 fails in the favourable direction (factor 760).** I registered
$\max|\Delta a|/\overline{1-a}=H/(0.605Y^{1/3})=0.57$ from $|da/dY|\le K_0/x^2+K_0^2/x^3$; measured
1.5e−3. The bound is pessimistic because the *minimising* $k$ moves $\|k\beta_x\|$ at rate $k/x^2$, and
the minimiser is $k=O(1)$ for most columns, not $k\asymp K_0$. Freezing therefore survives to
$H\asymp c'xY^{1/3}/K_0\asymp Y^{2/3}$ — the whole range any version of this route needs. This removes
one of the three constants I expected to coincide; the other two do (section 5).

## 3. The proposed break is void at the admissible length (P2 holds)

A pair cancels *inside* the window only if the whole interval of length $L_x$ lies inside it, so at
$H<\min_xL_x$ nothing cancels at all, and the mean span $c'Y^{1/3}$ is exactly **twice** the admissible
window $H_1=(c'/2)Y^{1/3}$ — the two constants are the same $c'$, which is why 249's mechanism cannot
help at $\delta=1$ as a matter of arithmetic, not of size. Measured fraction of pairs contained in the
window ($Y=10^8$, $X=5000$):

| $H/Y^{1/3}$ | 0.346 | 0.5 | 0.6925 | 0.874 | 1.4 | 2.0 | 4.0 |
|---|---|---|---|---|---|---|---|
| pairs inside / band divisors | **0.023** | 0.078 | 0.161 | 0.238 | 0.489 | 0.665 | 0.831 |
| columns with $L_x\le H$ | 0.165 | 0.285 | 0.467 | 0.662 | 1.000 | 1.000 | 1.000 |

So the small net change observed in 249 is **not** pair cancellation. It is cancellation across columns:
the up-crossing count and the down-crossing count are each $\approx H\ln2$ and nearly equal.

## 4. What the net increment really does (P3 holds in substance; the square root is only half true)

`net.py` computes $V_{\rm mod}$ at 40 000 consecutive integer $Y$ ($10^8$; 20 000 at $10^9$) with $a_x$
frozen at the midpoint — licensed by section 2 and verified against the exact $k$-minimisation at 20
sample points per run (max $|{\rm err}|=6,4,6$ counts out of $\mu\approx223,223,480$, i.e. the $O(1)$
columns whose minimiser changes over 40 000 steps; it does not affect any statistic below).

The identity $V(Y+h)-V(Y)-\text{smooth}=S(Y+h)-S(Y)$ forces
$\mathrm{rms\,net}(h)=\sigma\sqrt{2(1-\mathrm{acf}(h))}$: a square root $\sigma\sqrt{2h/L}$ only while
$\mathrm{acf}$ is still falling, then the constant $\sqrt2\sigma$. Measured ($\sigma=6.36,6.42,9.61$,
$\sqrt2\sigma=8.99,9.07,13.59$):

| $H/Y^{1/3}$ | 0.346 | 0.5 | 0.6925 | 0.874 | 1.4 | 2.0 | 4.0 | 10 | 25 |
|---|---|---|---|---|---|---|---|---|---|
| net sd, $10^8$/5000 | 7.93 | 8.80 | 9.37 | 9.55 | 9.35 | 9.03 | 8.78 | 8.95 | 8.85 |
| $\max\lvert$net$\rvert/\sqrt{H\ln2}$ | 3.88 | 2.68 | 2.61 | 2.32 | 1.74 | 1.38 | 1.00 | 0.63 | 0.42 |
| $\rho(H)$ | 0.614 | 0.527 | 0.429 | 0.349 | 0.200 | 0.116 | 0.032 | 0.005 | 0.001 |
| $\rho$ predicted (triangular) | 0.833 | 0.759 | 0.667 | 0.583 | 0.413 | 0.306 | 0.163 | 0.068 | 0.027 |

At $H=0.346Y^{1/3}$: 7.93 against $\sigma\sqrt{2(1-\mathrm{acf}(161))}=7.91$ (0.3 %), and 7.77 against
7.75 for $X=3600$. From $H=4Y^{1/3}$ on the net sd is $8.78$–$8.95$ against $\sqrt2\sigma=8.99$: **the
net change saturates**. The $+12,+8,-6,+20$ of 249 are $2\sigma$ fluctuations at $H\approx L/2$; there is
no square-root law beyond the correlation length, because there is nothing beyond $S$ itself.

**Correlation length.** First zero of $\mathrm{acf}_S$: lag 321 at $10^8$ ($c'Y^{1/3}=321.4$;
$\mathrm{acf}=-0.100$ there, $+0.036$ at 232) and between 650 and 692 at $10^9$ ($692.5$). The
on-interval length of Lemma P *is* the correlation length of the count. Hence $\rho$ cannot be small
below it: 247's 0.75, 249's 0.72 and this run's 0.614 (40 000 windows, the largest sample) are one
phenomenon, and $\rho<0.2$ needs $H>1.4Y^{1/3}$, four times the admissible length.

## 5. Theorem I (the increment dichotomy) and the price

**Theorem I (derived).** Let $B(h)$ be any function with $|S(Y+h)-S(Y)|\le B(h)$ at every $Y$.
(i) $B\ge\sup_Y|S|-A$ for whatever reference level $A$ one can prove, so an input with $B=o(\mu)$ is
equivalent to the conclusion: the increment is not an independent object, it is the target differenced.
(ii) The only input that does not mention $S$ is the total variation $h\ln2$ (249, sharp), and over one
correlation length it equals $\mu$ **exactly** — $L\ln2=c'\ln2\,Y^{1/3}=\mu$, measured $222.8=222.8$
and $480.0=480.0$ — while the truth there is $\sqrt2\sigma$.
(iii) The deficit is $\mu/(\sqrt2\sigma)=\sqrt{c'\ln2/(2v)}\,Y^{1/6}$ with $v=\sigma^2/\mu$. Measured
$24.78, 24.55, 35.32$, i.e. $1.150, 1.140, 1.117$ times $Y^{1/6}$, against $K_0$'s constant $1.1447$
(0.5 %, 0.4 %, 2.4 %); equivalently $v=c'\ln2/(2K_0^2)=0.18317$ against measured
$0.1815, 0.1848, 0.1924$.
(iv) Accounting. Reference point from the $k$-th moment: the exceptional count $TC_k(\sigma/A)^k$ must
be below $H$ for a good point to sit in *every* window. With $A=\delta\mu/2$ and $B=H\ln2$ this is
$Y^{2/3-k/6}<c_k\delta^{k+1}$ — $k=4$ gives $\delta=O(1)$ (useless), $k=6$ gives $\delta\le2.1Y^{-1/21}$,
reproducing 247 from scratch. With the saturating input $B=\sqrt2\sigma$ the level is forced to
$\delta\asymp\sigma/\mu\asymp Y^{-1/6}$, where $(\sigma/A)^k=\Theta(1)$ for every $k$ and the condition
becomes $H>T$: the window must be the whole range. Nothing lies between: the increment route is blocked
at every moment order, and the gap between its two inputs is the single factor $Y^{1/6}$.

## 6. Verdict and the next break

**Blocked, with the obstruction proved; 249's proposed break disproved as stated** (2.3 % of pairs
cancel at the admissible length; the net increment has no square-root law past $L$). Gained: Lemma P
with the $x$-independent pair span $c'Y^{1/3}$; the identification of that span with the correlation
length of the count (first zero of the autocorrelation, two decades); the frozen-threshold range
$Y^{2/3}$; the identity $L\ln2=\mu$; Theorem I.

Three routes are now priced at $1.14$–$1.15\,Y^{1/6}$ with the same constant to a per cent: the
$R$-direction triangle inequality (234), the frequencies' near-energy (248), the increment (here).
Next, in order:
1. **Prove the variance constant** $v=c'\ln2/(2K_0^2)$ (observed to 1 % at $10^8$, 5 % at $10^9$ and
   drifting — a candidate identity, not a fact). It would identify $\sigma=\sqrt{v\mu}$ with the cell
   scale and make the three deficits one quantity. Cheap: the variance of the vertex count is a pair
   correlation of the cells, section 185's object.
2. **Idea 16** (bilinear, weight products kept, needed gain $Y^{1/3}$): unchanged as the live lever for
   48, and the dispersion over $Y$-blocks supplies exactly the $Y^{1/6}$ priced here, so the two halves
   of the needed gain now have names.
3. The $\rho$ model: the autocorrelation falls faster than the triangular law (0.61 against 0.83). Its
   true shape is the pair correlation of the on-intervals across columns; worth one short derivation,
   since $\rho$ is the only quantity in the chain still taken from data.

Score **47**.
