# h205 — Idea 2 (large values, high moments): the moment ladder stops at the second moment

Registered 13:35 UTC, 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`); runs 13:35–13:37 UTC.
Scripts: `window.py` (copied unchanged from `../h204/`), `freqs.py`, `analyse.py`.
Data: `w5000.npz`, `w3600.npz`, `f5000.json`, `ana.json`.

Question put by the directive: **can a Halász–Montgomery / large-values argument supply a provable moment
of order $2s \ge 6$, or an exceptional-set bound of density below $Y^{-2/3}$, for the narrow-passage sum?**
Verdict: **no, and the deficit is exactly measurable.** Both the counting route and the algebraic floor
stop at $s = 3/2$; at the sixth moment the shortfall is $Y^{1/2}$, of which a dispersion argument can
recover at most $Y^{1/3}$, leaving $Y^{1/6} = K_0$ — the same wall as section 234.

## 1. The objects and the target

$S(Y)$ = the narrow part of the tilted sum on a block $x \in (X, 2X]$, computed exactly as in h204's
`window.py` (per $Y$: minimiser $k_x$, $a_x = 1 - \min_k(k^2\gamma_x + \lVert k\beta'_x\rVert)$,
$\psi(\alpha_x - a_x)$, restricted to $k_x > k_1 = 0.44\gamma_x^{-1/6}$).
Theorem N writes it (section 216) as a sum over narrow passages of
$e(2m\sqrt{Y(nk+j)/k}) = e(2m u\sqrt{n + j/k})$ with $u = \sqrt Y$: **the frequency set
$\{\nu = 2m\sqrt{n+j/k} : k_1 < k \le K_0, (j,k) = 1, n \asymp Y/x^2\}$ is fixed, only the weights depend
on $Y$** (they vanish off the narrow passages of that $Y$). Write

- $N$ = number of narrow passages per $Y$ ($\asymp 0.3$–$0.45\,Y^{1/3}$; measured $173.5$ and $174.3$ at $Y = 10^8$),
- $U = \sqrt Y$ (the integer $Y$ of a dyadic range give $u$-points of spacing $1/(2U)$ over a range $0.41U$),
- $\Lambda = \max\nu - \min\nu$ (measured $1.94$ at $X = 5000$, $3.58$ at $X = 3600$, $m = 1$),
- $\Delta$ = least gap of the frequency set, $\varepsilon = 1/U$ = the resolution of a moment over the dyadic range,
- $E_s(\varepsilon) = \#\{$ordered $2s$-tuples with $|\nu_1 + \dots + \nu_s - \nu_{s+1} - \dots - \nu_{2s}| \le \varepsilon\}$.

**Target (Lemma 3 of section 247).** A single exceptional $Y$ forces a whole interval of length
$H_\delta = 0.346\,\delta Y^{1/3}$ of near-exceptional $Y$, so *emptiness* of the exceptional set follows from
$$\#\{Y \in [Y, 2Y] : |V_B - \mu_B| \ge \delta\mu_B/2\} < H_\delta \asymp \delta Y^{1/3},$$
density $\delta Y^{-2/3}$. With $\sigma^2 = \mathrm{Var}\,S \asymp N$ (measured $\sigma^2/N = 0.69$ at $X = 5000$,
$0.45$ at $X = 3600$) a $2s$-th moment bound $\sum_Y |S|^{2s} \le C_sYN^s$ gives density
$C_s\delta^{-2s}N^{-s}$, so the target needs $N^{-s} \le \delta^{1+2s}Y^{-2/3}$, i.e. $Y^{-s/3} \le Y^{-2/3}$:
$$\boxed{s \ge 2 \text{ is not enough; } s \ge 3 \text{ (the sixth moment) is needed}}$$
— at $s = 3$ with room $Y^{1/3}$, which is where section 247's $\delta \le 2.1\,Y^{-1/21}$ comes from.

## 2. The second moment is free, and short by exactly $N$

The frequency gaps rationalise: for $L = A/k$, $L' = A'/k'$ with $Ak' \ne A'k$,
$$|\nu - \nu'| = \frac{2|L - L'|}{\sqrt L + \sqrt{L'}} \ge \frac{2}{kk'(\sqrt L + \sqrt{L'})} \ge \frac{1}{K_0^2\sqrt{L_{\max}}},$$
so $\Delta \gg Y^{-1/3}$ and $\Delta U \gg Y^{1/6}$: the large sieve over the dyadic range is diagonal
(**proved**, and this is h204's P4). Measured at $Y = 10^8$, $X = 5000$: candidate set $N = 537$,
$\Delta = 9.11\cdot10^{-4}$ against the bound $4.13\cdot10^{-4}$ (factor $2.2$), $\Delta U = 9.1$;
realised set at one $Y$: $N = 174$, $\Delta = 3.43\cdot10^{-3}$, mean gap $1.089\cdot10^{-2}$ against
$\Lambda/N = 1.083\cdot10^{-2}$. Hence $\sum_{Y}|S|^2 \ll YN$ and Chebyshev gives exceptional density
$\le 0.5\,\delta^{-2}N^{-1} \asymp \delta^{-2}Y^{-1/3}$: **short of the Lemma 3 target
$0.346\,\delta Y^{-2/3}$ by the factor $1.45\,\delta^{-3}Y^{1/3}$, i.e. by exactly $N$.**

Halász–Montgomery adds nothing here. Its gain over Chebyshev comes from the off-diagonal entries of the
Gram matrix $\sum_r e((\nu_i - \nu_{i'})u_r)$, which are $O(1/(\Delta U))$-small precisely because the
frequencies are $\Delta$-separated at scale $\gg 1/U$. With a diagonal Gram matrix, HM *is* Chebyshev;
its power in Huxley-type arguments is the iteration to higher moments, which is section 3.

## 3. Higher moments: the counting route and where it stops

The weights depend on $Y$, so no fixed-coefficient moment identity is available: the only route that
tolerates $w = w(Y)$ is to take absolute values and count near-solutions,
$$\sum_{Y \in [Y,2Y]}|S|^{2s} \ll U\!\!\int_{U}^{\sqrt2 U}\!\!|S(u)|^{2s}du \ll U\Big[U\,E_s(1/U) + \sum_{|{\textstyle\sum}\pm\nu| > 1/U}\frac{1}{|\sum\pm\nu|}\Big],$$
and the target $\sum_Y|S|^{2s} \ll YN^s = U^2N^s$ becomes
$$E_s(1/U) \ll N^s .$$
The diagonal (multiset-equal tuples) already contributes $s!\,N^s$ exactly, so **there is no room at all**:
the whole question is whether the off-diagonal near-solutions are $o(N^s)$. In the random model, $N^{2s}$
tuples whose $s$-fold sums spread over $s\Lambda$ give an excess $\asymp \varepsilon N^{2s}/(s\Lambda)$, so
$$\frac{\text{excess}}{\text{diagonal}} \asymp \frac{N^{s}}{s!\,s\,\Lambda U} = \frac{Y^{s/3 - 1/2}}{\Lambda}\cdot\text{const},$$
i.e. **the counting route survives only for $s \le 3/2$** ($\Lambda = O(1)$ at the top block, $U = Y^{1/2}$,
$N = Y^{1/3}$): the fourth moment already fails, the sixth fails by $Y^{1/2}$.
Enlarging $\Lambda$ does not rescue it: with $n \le Y^{1/9}$ on the top third and harmonics $m \le M \le K_0 = Y^{1/6}$,
$U\Lambda \le Y^{1/2 + 1/18 + 1/6} = Y^{13/18}$, and $s \le 13/18 \cdot 3 = 2.17 < 3$; splitting the set by $n$
shrinks $\Lambda$ and $N$ together and leaves the same residual $Y^{1/6}$ (section 5).

### Measured (registered P2, P3, P4), $Y = 10^8$, $X = 5000$, realised set $N = 174$, $\Lambda = 1.884$

| $\varepsilon$ | $E_2/2N^2$ | $E_3/6N^3$ | $E_3$ true $/$ $E_3$ random |
|---|---|---|---|
| $10^{-12}$ | $0.998$ | $0.994$ | $1.003$ |
| $10^{-7}$ | $1.000$ | $1.047$ | $1.005$ |
| $10^{-6}$ | $1.011$ | $1.511$ | $1.010$ |
| $10^{-5}$ | $1.112$ | $6.118$ | $1.025$ |
| $10^{-4} = 1/U$ | $2.055$ | $\mathbf{51.96}$ | $1.022$ |
| $10^{-3}$ | $11.41$ | $510.4$ | $1.022$ |

- **P2 holds.** The excess is exactly linear in $\varepsilon$: fitted slopes $0.996$ ($s = 3$) and $0.956$ ($s = 2$),
  random control $0.997$ and $0.961$. The measured excess at $1/U$ is $1.61\cdot10^9$ against the random
  prediction $9.8\cdot10^8$ (factor $1.64$, within the registered factor $2$).
- **P3 holds, decisively.** $E_3(1/U)/(6N^3) = 52.0$ at $Y = 10^8$ (registered: $\ge 5$), and it is the
  *same as a random set of the same count and spread to $2.2$ %*: the Farey square roots carry no rigidity
  that a counting argument could use. Asymptotically the ratio is $\asymp Y^{1/2}$.
- **P4 holds.** $E_3(0) = 0.994 \cdot 6N^3$ and $E_2(0) = 0.998\cdot 2N^2$: no excess *exact* energy either —
  no arithmetic conspiracy, and equally no hidden extra diagonal.

### The algebraic floor agrees, with the same threshold

If near-solutions could be shown to be exact, the count would collapse to the diagonal. For $s = 1$ this is a
theorem (section 2: rationalising a difference of two square roots gives the floor $K_0^{-2}/(2\sqrt{L_{\max}}) \asymp Y^{-1/3}$,
above the resolution $Y^{-1/2}$ — **this is why the second moment is provable and the fourth is not**).
From $s = 2$ on, rationalising a $2s$-fold sum raises the degree to $2^{2s}$ and the denominator to
$(k_1\cdots k_{2s})^{2^{2s-1}}$; even the most optimistic floor $K_0^{-2s} = Y^{-s/3}$ — the natural
generalisation of the pair case — is below $Y^{-1/2}$ as soon as $s \ge 2$, and the crude Liouville floor at
$s = 2$ is $K_0^{-16}(8\sqrt{L_{\max}})^{-7} \approx Y^{-8/3}$. The threshold $N^s \le U\Lambda$ of the counting
route and the condition "floor $\ge$ resolution" are the *same inequality* (floor $\approx N^{-s}$, resolution $1/U$).

Measured smallest **nonzero** signed sum of the realised frequencies (`ana.json`, `min_nonzero`):

| $s$ | tuples | distinct sums | least nonzero $\lvert\sum\pm\nu\rvert$ | vs $1/U = 10^{-4}$ |
|---|---|---|---|---|
| $1$ | $174$ | $174$ | $3.43\cdot10^{-3}$ | $34\times$ **above** |
| $2$ | $3.0\cdot10^4$ | $1.5\cdot10^4$ | $8.3\cdot10^{-9}$ | $1.2\cdot10^4\times$ below |
| $3$ | $5.3\cdot10^6$ | $9.1\cdot10^5$ | $\le 10^{-11}$ (rounding floor) | $\ge 10^{7}\times$ below |

So at $s \ge 2$ near-solutions at the required resolution exist in abundance and no algebraic separation
from the diagonal is possible. This is the sharpest form of the obstruction: **$s = 1$ is the last order at
which the frequencies' arithmetic separates near-coincidences from exact ones.**

## 4. The data on $S$ itself (registered P5, P6), $30\,000$ consecutive $Y$ at $Y = 10^8$

| | $\sigma$ | $m_4/\sigma^4$ | $m_6/\sigma^6$ | $m_8/\sigma^8$ | $\mathrm{acf}(1)$ | $\mathrm{acf}(N)$ | $\sigma^2/N$ | mean run of $\{|S| > \sigma\}$ |
|---|---|---|---|---|---|---|---|---|
| $X = 5000$ | $10.94$ | $2.655$ | $10.52$ | $53.2$ | $0.995$ | $0.352$ | $0.690$ | $19.2$ (max $276$) |
| $X = 3600$ | $8.83$ | $2.863$ | $13.22$ | $81.8$ | $0.993$ | $0.256$ | $0.447$ | $16.3$ (max $293$) |
| Gaussian | — | $3$ | $15$ | $105$ | — | — | — | — |

**P5 half fails, in the harmless direction**: $X = 3600$ is inside the registered windows, $X = 5000$ is
*below* them ($m_4 = 2.66$, $m_6 = 10.5$, $m_8 = 53$) — $S$ is sub-Gaussian with light tails, not heavy;
$\sigma^2/N = 0.69$ is above the registered $[0.05, 0.5]$. Caveat recorded: $30\,000$ consecutive $Y$ is only
$\approx 170$ correlation lengths ($\mathrm{acf}(N) \approx 0.3$), so the eighth moment has few effective samples.
**P6 holds**: $\mathrm{acf}(1) = 0.993$–$0.995$ and the mean run of $\{|S| > \sigma\}$ is $16$–$19$, matching
Lemma 3's $H_\delta = 0.346\,\delta Y^{1/3} = 160\,\delta$ at $\delta \approx 0.1$ — high values do occupy whole
intervals, as Lemma 3 demands. The empirical moments being Gaussian-or-lighter while the near-energy is
$52$ times the diagonal is the whole story: **the off-diagonal near-solutions are present but cancel; only the
triangle inequality cannot see it.**

## 5. Where to break it (builder's reading)

The deficit at the sixth moment is $Y^{1/2}/\Lambda$, and it is the price of one step: taking absolute values
inside the tuple expansion. One lever is visible and measurable, and it is not enough by itself:

*Dispersion in the weights (derived in the random model, heuristic).* A near-coincident off-diagonal tuple
contributes coherently in phase over the whole $u$-range, but its coefficient is a product of six weights
$w(Y)$ which decorrelate over $Y$-windows of length $\asymp N = Y^{1/3}$ (measured: $\mathrm{acf}(N) = 0.26$–$0.35$),
i.e. over $u$-windows of length $N/(2U) = Y^{-1/6}/2$. The range contains $Y^{1/2}/Y^{-1/6} = Y^{2/3}$ such
blocks, so a square-root gain over the blocks would divide the off-diagonal by $Y^{1/3}$ — leaving
$$Y^{1/2}/Y^{1/3} = Y^{1/6} = K_0 .$$
**The residual is exactly the $K_0$ wall of section 234**, and the same $Y^{1/6}$ appears if instead one splits
the frequency set by the integer part $n$ ($N' = Y^{2/9}$, $N'^3 = Y^{2/3}$ against $U\Lambda' = Y^{1/2}$).
Reading: the moment route and the frequency-by-frequency route are *one wall in two coordinates* — the
triangle inequality over near-solutions in $u$, and the triangle inequality over $R$ in section 234 — both
priced at $K_0 = Y^{1/6}$. Any new idea must produce a gain of size $K_0$ from an **exact** rearrangement of
the weights (the only such move the notes have is Lemma M of section 230: merging labels before taking
absolute values); a purely statistical gain will not reach it.

Assumptions to break next, in order:
1. *"The weights must be taken in absolute value."* Replace the tuple count by a bilinear/dispersion estimate
   in which the weight products are kept: idea 16's Cauchy–Schwarz on the smooth side, with the near-energy
   above as the diagonal term. Needed gain $Y^{1/3}$ of the $Y^{1/2}$ — this is the half of the deficit that
   the data say is really there.
2. *"The moment must be over a dyadic range of $Y$."* Lemma 3 only needs one near-exceptional $Y$ per interval
   of length $H_\delta$; a moment over a *sparse* set of $Y$ (one per $H_\delta$) has the same resolution but
   $Y^{2/3}$ points, so the diagonal drops to $Y^{2/3}N^s$ while the off-diagonal count is unchanged — the
   ratio is unchanged. Recorded as checked and closed: sparsifying does not help.
3. *"$\Lambda = O(1)$."* Work with the full band rather than one block: $\Lambda \asymp MY^{1/18}$ buys
   $Y^{2/9}$ of the $Y^{1/2}$ (and costs the same in $N$). Partial, and compatible with 1.

**Verdict: blocked, quantified.** Idea 2 does not close 48; it prices it. Score **47**.
