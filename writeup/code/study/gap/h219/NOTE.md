# h219 — the sub-null anomaly of section 259: carried by $k$, caused by the passage partition

Registered 2026-12-26 22:10:48 UTC (`PREDICTION.txt`, `REGISTERED.sha256`) before any run.
Reference minimiser `gap/h213/core.py` (h210's guaranteed stopping rule), top-octave block
$X = \lfloor\sqrt Y\rfloor/2$, narrow cut $k > 0.44\gamma^{-1/6}$, random $Y$ on the $20$ %
window $[Y, 1.2Y)$, no sampling grid commensurate with the periods.

Scripts: `cells.py` (stratified $R$ by three partitions plus the two-way split, with a
sign-permutation null), `merge.py` (the mechanism test). Data: `c1e10.json`, `c1e11.json`,
`m1e10.json`, `m1e11.json`, logs.

$R_{\rm cell} = \mathrm{rms}_Y(S_{\rm cell})/\sqrt{\mathrm{mean}_Y Q_{\rm cell}}$,
$S = \sum B_\theta$, $Q = \sum B_\theta^2$; $R = 1$ exactly under the random-sign null.

## 1. The structural identity the anomaly rests on

$j_{\min} = \min(j \bmod k, (-j) \bmod k) \ge 10$ **forces** $k \ge 20$, and for $k = 20, 21$ only
$j \in \{10, 11\}$ qualifies. So section 259's class $10+$ is a tail selection on $k$. A large
minimising $k$ needs $k^2\gamma$ small, i.e. $\gamma$ small, i.e. $x$ at the top of the block: it
is a spatial selection too. Measured (1e10): class $10+$ has $\bar k = 31.22$ against the overall
$20.76$ (factor $1.50$) and $x_0/X = 1.594$ against $1.451$.

The same reading explains why the anomaly moved class between scales in 259: the sub-null sits in
whichever $j_{\min}$ class happens to require $k$ in the upper tail. At $10^8$ ($\bar k = 10.1$)
that was class $6$–$9$ ($k \ge 12$), $R = 0.896$; at $10^{10}$ ($\bar k = 20.8$) class $6$–$9$ is
at $R = 1.037$ and the sub-null has moved to $10+$.

## 2. Estimator sanity (P0, holds)

With the signs of $B$ permuted inside each cell, $R_{\rm perm} = 0.90$–$1.12$ across all 17 cells
at both scales (median $1.01$), against its own bars of $0.03$–$0.06$. The estimator is sound; the
deviations below are not an artefact of it.

## 3. Reproduction (P1, holds)

| | $n$ | $R$ | se |
|---|---|---|---|
| $10^{10}$, $j_{\min}\,10+$, $n_Y = 350$ | $186.4$ | $0.7899$ | $0.0278$ |
| $10^{11}$, $j_{\min}\,10+$, $n_Y = 220$ | $818.4$ | $0.7279$ | $0.0323$ |

The $10^{11}$ value reproduces 259's $10^9$ figure $0.727$ to three digits on a sample $55$ times
larger. Two independent seeds agree: `cells.py` seed 7 gives $R(k\,30\text{–}49) = 0.6856 \pm
0.0361$ at $10^{11}$, `merge.py` seed 31 gives $0.6832 \pm 0.0359$.

## 4. The decisive stratification (P3): $k$ carries it, $j_{\min}$ does not

$10^{11}$, two-way split:

| cell | $n$ | $R$ | se |
|---|---|---|---|
| $k < 20$, $j_{\min} < 10$ | $672.4$ | $1.1844$ | $0.0571$ |
| $k \ge 20$, $j_{\min} < 10$ | $937.8$ | $\mathbf{0.6210}$ | $0.0303$ |
| $k \ge 20$, $j_{\min} \ge 10$ | $818.4$ | $0.7279$ | $0.0323$ |

At $10^{10}$: $1.1005 \pm 0.0418$, $\mathbf{0.6358} \pm 0.0237$, $0.7899 \pm 0.0278$. At fixed
$k \ge 20$ the **low**-$j_{\min}$ cell is the more sub-null of the two, by $4.2$ and $2.4$ combined
se. So $j_{\min}$ is not the carrier; if anything a step far from a small-denominator rational is
*closer* to the null. P3(b) fails, in the direction that refutes "genuine near-rationality effect".

By $k$ band, $10^{11}$ ($10^{10}$ in brackets): $k<10$: $1.1386$ [$1.1094$]; $k\,10$–$19$:
$1.0225$ [$1.0107$]; $k\,20$–$29$: $0.8353$ [$0.7296$]; $k\,30$–$49$: $0.6856$ [$0.8019$];
$k\,50{+}$: $0.8164$ [—]. P3(a) holds for the upper bands; the $k < 20$ band is *above* the
registered $[0.93, 1.07]$, i.e. super-null, which P3(a) did not anticipate.
P3(c) fails as written: the minimum is in the $k/K_0 \in [0.5, 0.75)$ bin ($0.7205$ at $10^{11}$,
$0.7410$ at $10^{10}$), not the top bin ($0.8534$, $0.8420$), at both scales alike.

**The monotone predictor is $\ell/k$, the passage length in periods**, not $k$ itself:
$R = 1.139, 1.023, 0.835, 0.686, 0.816$ at $\ell/k = 21.9, 7.2, 2.8, 0.94, 0.29$ ($10^{11}$).
The sub-null switches on at $\ell/k \lesssim 3$ and bottoms at $\ell/k \approx 1$.

## 5. The global null is a cancellation between bands, not randomness of the pieces

$R_{\rm global} = 0.9598$ ($10^{10}$, $n_Y = 350$) and $1.0037$ ($10^{11}$, $n_Y = 220$), while the
bands run from $1.18$ (low $k$, super-null) to $0.62$ (high $k$, sub-null). The random-sign null
holds for the whole narrow sum as an **arithmetic cancellation of opposite deviations between
$k$-bands**. Sections 248–259 read $R_{\rm global} \approx 1$ as "everything sits at the null";
that reading is wrong in its parts and right only in the aggregate.

## 6. Mechanism, proved by the merge test: the partition splits coherent runs (P5 and beyond)

The narrow passages are highly contiguous: $20.5$ ($10^{10}$) and $25.3$ ($10^{11}$) passages per
maximal run of consecutive narrow $x$ — $1106$ passages in $54$ runs, $2432$ in $96$. The
$(k,n,j)$-partition cuts those runs into pieces.

Half of the negative off-diagonal sits in $x$-**adjacent** pairs: adjacent share of
$(R^2-1)$ is $0.509$ ($k\!\ge\!20$, $j_{\min}\!<\!10$, $10^{10}$), $0.496$ ($k\,20$–$29$), $0.594$
($k\,30$–$49$), $0.724$ ($k/K_0\,0.25$–$0.5$), with adjacent pair correlations $93$–$100\times$ the
mean pair correlation in magnitude ($-3.7\cdot10^{-4}$ against $-4\cdot10^{-6}$).

`merge.py` glues $x$-contiguous passages back into blocks and recomputes $R$ on the same $Y$ sample:

| | $R$ passages | $R$ blocks | $\Delta$ | se$(\Delta)$ |
|---|---|---|---|---|
| $10^{11}$, $k\,30$–$49$ (36 % of mass) | $0.6832 \pm 0.0359$ | $1.0719 \pm 0.0452$ | $+0.3887$ | $0.0577$ ($6.7\sigma$) |
| $10^{10}$, $k\,20$–$29$ (30 % of mass) | $0.7666 \pm 0.0360$ | $1.0364 \pm 0.0536$ | $+0.2697$ | $0.0646$ ($4.2\sigma$) |
| $10^{11}$, $k\,20$–$29$ | $0.9054 \pm 0.0398$ | $1.0174 \pm 0.0496$ | $+0.1120$ | $0.0636$ |
| $10^{10}$, $k\,30$–$49$ | $0.8153 \pm 0.0355$ | $0.9633 \pm 0.0396$ | $+0.1480$ | $0.0532$ |

Merging restores the null in every mass-carrying cell. **The sub-null is the partition, not the
arithmetic**: a passage with $\ell < k$ holds no complete period (fraction with $q = 0$ is $0.63$ in
$k\,30$–$49$, $0.99$ in $k\,50+$, against $0.12$–$0.25$ in the null-obeying low-$k$ bands), so the
sawtooth run is cut mid-period and the two pieces carry opposite deviations — the passage-level
form of section 251's one-up-one-down pairing.

Two rows are **not** informative and are flagged: $k<10$ and $k\,10$–$19$ at $10^{11}$ have
$n_{\rm blk} \le 0.4$, because a block is labelled by the $k$ of its first passage and blocks are
long, so almost no block carries a low-$k$ label; their $R_{\rm blk} = 1.0000 \pm 0.12$ is
degenerate. One genuine exception: $k\,50+$ at $10^{11}$ goes the other way
($0.8212 \to 0.4761 \pm 0.0249$, $\Delta = -0.345$) — blocks *beginning* at a very-high-$k$ passage
are more sub-null when glued. Unexplained; $7.6$ % of the mass.

## 7. What it means for 48 (P6 fails)

I registered that the sub-null cells carry $\le 0.15$ of $\sum|B|$. **Wrong**: at $10^{11}$ the
$k \ge 20$ cells carry $0.622$ of $\sum|B|$ ($0.188 + 0.358 + 0.076$), at $10^{10}$ $0.452$. So the
effect covers the majority of the mass at the larger scale — but it is a **constant factor**
($1/R \approx 1.4$–$1.6$), not a power, so 48 is untouched and section 256's $\omega(\log K_0)$
stands. What changes is section 259's reading: the class-wise triangle bound is loose by a constant
on most of the mass for a reason now identified, and the "everything is at the random-sign null"
picture is false cell by cell.

## 8. Registered scoring, honestly

- **P0 holds** ($R_{\rm perm} = 0.90$–$1.12$, median $1.01$).
- **P1 holds** at both scales.
- **P2** first clause holds at $10^{10}$ (factor $1.50$), marginally fails at $10^{11}$ ($1.375 <
  1.5$); the $x_0/X$ clause fails ($+0.143$ and $+0.14$ against the registered $\ge 0.15$).
- **P3(a) holds** for the upper bands and is *exceeded* on the lower band (super-null $1.10$–$1.18$,
  outside the registered $[0.93,1.07]$). **P3(b) fails**, in the direction that kills the
  near-rationality reading. **P3(c) fails as written** (minimum in the second-from-top relative
  bin at both scales), conclusion intact.
- **P4** holds in substance (the sub-null cells are the $q = 0$ cells) but its numeric clause fails:
  the overall $q = 0$ fraction is $0.45$, not $\le 0.12$; the contrast is against the low-$k$ bands
  ($0.12$–$0.25$), not against the overall mean.
- **P5 holds**: adjacent pairs carry about half the off-diagonal, with pair correlations two orders
  above the average.
- **P6 fails** by a factor $4$ (see §7).

## 9. Verdict

**Selection effect, with a proved mechanism — not an artefact and not near-rationality.** The
anomaly is real as a statement about the passages it selects ($R = 0.62 \pm 0.03$ at
$k \ge 20$, $j_{\min} < 10$, $10^{11}$), it is carried by $\ell/k \lesssim 3$ rather than by the
step's near-rationality, and it vanishes when the $(k,n,j)$-partition's cuts are undone
($\Delta = +0.389 \pm 0.058$ on the cell holding $36$ % of the mass).

## 10. Next

1. The one unexplained row: $k\,50+$ at $10^{11}$ merging *downwards*. One run with blocks labelled
   by their mass-weighted mean $k$ instead of their first passage's $k$ decides whether it is a
   labelling artefact.
2. The super-null low-$k$ bands ($1.18 \pm 0.06$, $3\sigma$ above the null) are now as interesting
   as the sub-null ones and were never examined; §5 says the two are tied by the global null.
3. For 48: the merge test says the right object is the contiguous run, not the passage. Section
   256's trivial bound $\sum|B| \asymp 0.19\mu\ln K_0$ should be recomputed over runs — if the
   $\ell^1$ mass over runs is smaller by the same constant $1/R$, the $\omega(\log K_0)$ target is
   unchanged but the starting bound improves by $1.4$–$1.6$.
