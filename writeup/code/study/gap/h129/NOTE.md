# gapH129: a local, direction-free representation of the hull vertex count (loops 845–850, fork, 25 Dec 2026)

Files: `lemma.py` (Lemma A check, edge lengths; `lemma.json`), `local.py` (local counts over consecutive $Y$ and their spectra; `local_<x>.json`, `out_<x>.txt`), `global.py` (global hull over 4000 consecutive $Y$ at $10^9$, vertex counts per $x$-octave; `global_counts.json`, `out_global.txt`), `PREDICTION.txt` + `REGISTERED.sha256` (23:44 UTC, before any run of `local.py` or `global.py`).

Setting. Lower hull of $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$, $z < x \le A = \sqrt Y$, $z = \lfloor Y^{1/3}\rfloor$; vertex = strict vertex (collinear points are not vertices; the monotone chain with $\le 0$ pops them).

## 1. Lemma A (locality of the vertex property) — proved

**Lemma A.** Let $\ell$ be the $x$-length of a hull edge with right endpoint $b$. Then $\ell \le 2\,b^{3/2}/\sqrt Y$. Consequently, with $R(x) = 2(x + R)^{3/2}/\sqrt Y$ (any $R(x) \ge 2.1\,x^{3/2}/\sqrt Y + 1$ works for $x \ge 8$), $b^+(x)$ is a vertex of the global lower hull if and only if it is a vertex of the lower hull of the points $\{b^+(x') : |x' - x| \le R(x)\}$.

*Proof.* Edge bound: let the edge join $b^+(a)$ and $b^+(b)$, $a < b$, $\ell = b - a$, midpoint $m$. Every point of the region lies on or above the edge, in particular $b^+(m) \le Y/m + 1$ must satisfy $b^+(m) \ge \mathrm{chord}(m)$. The chord of the convex function $f(x) = Y/x$ at the midpoint exceeds $f(m)$ by at least $\min_{[a,b]} f''\cdot\ell^2/8 = (2Y/b^3)\ell^2/8 = Y\ell^2/(4b^3)$, and the chord of the points $b^+(a), b^+(b)$ lies above the chord of $f$ (both endpoints are above the curve). Hence $Y/m + 1 \ge Y/m + Y\ell^2/(4b^3)$, i.e. $\ell \le 2b^{3/2}/\sqrt Y$.

Locality: (i) if $b^+(x)$ is not a global vertex, it lies on or above some global edge $[b^+(a), b^+(b)]$ with $a \le x \le b$ (or is interior to it when collinear); by the edge bound $a, b$ lie within $R(x)$ of $x$, so they are in the local set, and $b^+(x)$ is on or above a segment of two local points: not a strict vertex of the local hull. (ii) If $b^+(x)$ is a global strict vertex, it lies on the global lower hull $g$, and the local lower hull $g_{\rm loc} \ge g$ (fewer points) with $g_{\rm loc}(x) = g(x) = b^+(x)$. If $b^+(x)$ were not a strict local vertex, it would lie on a local edge $[c, d]$ with $c < x < d$, $c, d$ local points, so $c, d \ge g$ and $g$ convex give $g(x) \le$ interpolation of $g(c), g(d) \le$ interpolation of $c, d = b^+(x) = g(x)$: equality throughout, so $g$ is affine on $[c, d]$, contradicting a strict vertex at $x$. $\square$

Hence $V(Y) = \sum_{z < x \le A} L_x(Y)$ with $L_x(Y) \in \{0, 1\}$ a function of the floor values $\lfloor Y/x'\rfloor$, $|x' - x| \le R(x)$, i.e. of the fractional parts $\{Y/x'\}$ there. Since $Y/x' = (Y/x)/(1 + (x' - x)/x)$, the whole local pattern is a function of the single real $t = Y/x$ and the integer $x$: $L_x(Y) = \Psi_x(Y/x)$, and through $t = n + \alpha$ it depends on $\alpha_x = \{Y/x\}$ exactly and on $n = \lfloor Y/x\rfloor$ through $n k/x \bmod 1$, $|k| \le R$, i.e. on $(\lfloor Y/x\rfloor \bmod x)$ at resolution $x/R(x) = \sqrt{Y/x}$. In words: the vertex status at $x$ is a function of $Y \bmod x$ (exactly) and of $Y \bmod x^2$ (coarsely), plus the deterministic curvature of $Y/x$.

Numerics (`lemma.py`, registered P4, P5): mismatches between local (radius $3x^{3/2}/\sqrt Y + 2$) and global vertex status: $0$ of $2945$ ($Y = 10^7$, every $x$), $0$ of $2000$ random $x$ at $10^8$. Maximal edge length per $x$-octave divided by $x^{3/2}/\sqrt Y$: $1.79, 1.92, 1.94, 1.72, 1.00$ at $10^8$ and $1.95, 1.89, 1.84, 1.87, 1.14$ at $10^9$ (bound $2$; the last octave is cut by $A$); the mean edge length $/ (x^{3/2}/\sqrt Y)$ falls from $0.99$ at the bottom to $0.31$ at the top (mean edge length $\asymp x/V'(x) = x\,Y^{-1/3}/c'$, so mean$/\max \asymp Y^{1/6}/x^{1/2}$, from $1$ at $x = z$ to $Y^{-1/12}$ at $A$). Both P4 and P5 hold.

## 2. Task B: periods in $Y$ of the local counts (computed, registered)

Local count $N_x(Y)$ = number of strict vertices of the lower hull of $\{b^+(x') : |x' - x| \le W\}$ with $|x' - x| \le W - R(x)$ (exact by Lemma A), $Y_0 = 10^9$, consecutive $Y$.

| $x$ | $N_Y$ | $R$ | $W$ | mean $N_x$ | sd | top periods (share) | share at $[0.8x, 1.25x]$ | share at $[700, 3000]$ | share at $[1000, 4000]$ |
|---|---|---|---|---|---|---|---|---|---|
| $1500$ | 4000 | 7 | 60 | 58.4 | 2.43 | 1333 (39 %), 667 (12 %), 800 (12 %), 2000 (9 %) | 0.39 | 0.62 | 0.51 |
| $2000$ | 4000 | 10 | 80 | 52.1 | 5.47 | 2000 (84 %), 1000 (10 %), 400 (1 %), 667 (1 %) | 0.84 | 0.94 | 0.94 |
| $4000$ | 4000 | 26 | 208 | 63.8 | 3.63 | 4000 (62 %), 2000 (17 %), 1333 (8 %), 667 (4 %) | 0.62 | 0.28 | 0.90 |
| $8000$ | 16000 | 69 | 276 | 35.9 | 2.51 | 8000 (27 %), 2000 (26 %), 4000 (13 %), 889 (8 %) | 0.27 | 0.51 | 0.53 |
| $16000$ | 32000 | 194 | 776 | 50.0 | 2.56 | 2667 (13 %), 2000 (11 %), 3200 (10 %), 16000 (7 %) | 0.07 | 0.60 | 0.66 |
| $28460$ | 57000 | 457 | 914 | 21.5 | 1.78 | 3167 (13 %), 7125 (11 %), 2591 (8 %), 5700 (8 %) | 0.00 | 0.48 | 0.56 |

(Periods are $N_Y/k$; the FFT of $N_Y$ samples resolves only those. At $x = 1500$ the period $1500 = 4000/2.67$ splits into the bins $1333$ and $2000$. The power at $x = 28460$: $7125 = x/4$, $5700 = x/5$, $3167 = x/9$, $2591 = x/11$, $2192 = x/13$; at $x = 16000$: $2667 = x/6$, $2000 = x/8$, $3200 = x/5$, $1778 = x/9$; at $x = 8000$: $8000 = x$, $2000 = x/4$, $4000 = x/2$, $889 = x/9$.)

Global check (`global.py`, 4000 consecutive $Y$): $V$ mean $2515.3$, sd $36.8$; $91.7$ % of the power at periods $1000$–$4000$ (but with $4000$ samples only the periods $4000/k$ are resolved, so "$\ge 4000$" is one bin). Contributions of the octaves to the $1000$–$4000$ band power of $V$ (cross-spectral shares): $0.074, 0.289, 0.125, 0.198, 0.313$ for $[z, 2z), [2z, 4z), [4z, 8z), [8z, 16z), [16z, A]$; the top octave's own top periods are $2000, 4000, 444, 1333$, not $16\,000$–$31\,000$.

**Outcomes of the registered predictions.** P1 holds: the period $x$ carries $39, 84, 62, 27$ % of the power at $x = 1500, 2000, 4000, 8000$ (bins $1333 + 2000$ at $1500$), $\ge 10$ % as predicted; at $16\,000$ it is $7$ %, at $28\,460$ it is $0.04$ %. P2 holds: at $x = 16\,000$ the band $[700, 3000]$ holds $60$ % against $7$ % in $[12\,800, 20\,000]$. P3 holds: the three bottom octaves account for $0.074 + 0.289 + 0.125 = 49$ % of the $1000$–$4000$ band power of $V$, the two top octaves for $51$ %. P4, P5 hold (section 1).

**Reading (computed, then derived).** The local count at $x$ varies in $Y$ with the periods $x/d$, $d$ small: $d = 1$ dominates at the bottom of the band ($q \asymp xY^{-1/3} = 1$–$4$ there), $d = 4$–$13$ at the top. These are exactly the depth periods of the low-denominator directions: for the direction $(q, p')$ tangent at $x_v = \sqrt{Yq/p'}$, a shift $Y \to Y + x_v/q$ moves $G_v = 2\sqrt{qp'Y}$ by $\sqrt{qp'/Y}\,x_v/q = 1$, so the depth period in $Y$ is $\sqrt{Y/n} = x_v/q$; the mixed modes $e(k_2\lfloor G_v\rfloor\bar p'/q)$ have the periods $x_v/\gcd(k_2, q)$, among them the fundamental $x_v$. So the "local reading" (periods $\asymp x$) and the "depth reading" (periods $\sqrt{Y/n}$) are one and the same structure seen from two sides: the residue pattern $(Y \bmod x')_{x' \text{ near } x}$ recurs after $x_v/q$ up to a permutation of the $q$ classes of lattice lines, and exactly after $x_v$. Section 154's periods $1000$–$4000$ at $10^9$ ($n = 90$–$250$) are the top octave's $x/d$ with $d = 9$–$13$ ($n \approx 1.23\,d^2$) together with the bottom octaves' fundamentals: consistent. The variance of $V$ is carried by the directions of small denominator (large chords), at every height of the band, with the top two octaves contributing half.


## 3. Task C: the residue formulation of the pointwise constant (derived)

By Lemma A, $V(Y) - \mu(Y) = \sum_x (L_x(Y) - \bar L_x)$ with $L_x$ a bounded function of $(\alpha_x, \beta_x) = (\{Y/x\}, Y/x^2 \bmod 1)$ at resolutions $(1, 1/K(x))$ and of the deterministic curvature, $K(x)$ the resolution in the slope at which the local hull pattern over a window of length $R(x)$ is determined. The every-$Y$ constant is therefore the statement that **one integer's residues modulo the integers of the band**, $(Y \bmod x)_{Y^{1/3} < x \le Y^{1/2}}$ together with $\lfloor Y/x\rfloor \bmod x$ coarsely, sample the generic joint distribution of $(\alpha, \beta)$ that produces $\mu$. Its Weyl sums are
$$S_{h,k}(X, L) = \sum_{X < x \le X + L} e\bigl(hY/x + kY/x^2\bigr),$$
single-$Y$, with no average over $Y$. Second-derivative test (van der Corput): $f'' = 2hY/x^3 + 6kY/x^4$, never $0$ in the range ($|k| \le x^4/Y$ keeps the $k$-term smaller), so $|S_{h,k}| \ll L(hY/X^3)^{1/2} + (X^3/hY)^{1/2}$: a saving over $L$ exactly when $X > (hY)^{1/3}$ and $L > X^{3/2}/(hY)^{1/2}$; the second condition is $L \gtrsim R(X)$, the locality radius of Lemma A. So for every $Y$: the offsets $\alpha_x$ are equidistributed over windows of length $R(x)$ for $x \ge Y^{1/3 + \varepsilon}$ (frequencies $h \le Y^{3\varepsilon}$), and the slopes $\beta_x$ equidistribute over $x$-ranges of length $X$ (frequencies $k \le X^4/Y$) except in the top octave, where $Y/x^2$ sweeps only $O(1)$ units ($\beta$ cannot average at $k = O(1)$).

What this gives and what it does not:
- (a) Deterministic for every $Y$: the bottom segment $z < x \le Y^{1/3 + \varepsilon}$ holds a share $6\varepsilon$ of $\mu$ (uniform density of vertices in $\ln x$); its contribution is at most that share plus $O(1)$. The pointwise constant can therefore lose at most $6\varepsilon\mu$ to the bottom, where the Weyl sums have no saving ($f'' \asymp h$ at $x \asymp Y^{1/3}$: the offsets $\{Y/x\}$ for consecutive $x$ near $Y^{1/3}$ are not provably equidistributed for a single $Y$).
- (b) The middle $Y^{1/3 + \varepsilon} \le x \le Y^{1/2 - \varepsilon'}$: both $\alpha$ and $\beta$ equidistribute for every $Y$ at the Weyl-sum level. What is missing is the passage from Weyl sums to the functional $L_x$: $L_x$ depends on $\beta$ at a fine resolution ($\asymp 1/q^2$, $q \asymp xY^{-1/3}$ the local denominators), so its variation in $\beta$ is $\asymp K(x)$ and Koksma–Hlawka loses the factor $K$; a direct cell decomposition in $\beta$ with the equidistribution of $\alpha$ inside each cell (cells are $x$-intervals of length $x/(2Y^{1/3}K) \cdot$, shorter than $R(x)$) is the route, and it is open.
- (c) The top octave $x \in [A/2, A]$: $\beta_x = Y/x^2 \in [1, 4]$ does not average; the hull there is governed by the small-norm directions $p'/q \in [1, 4]$, $q \lesssim Y^{1/6}$, whose depth phases $2\sqrt{qp'Y}$ do not equidistribute over $x$ for a single $Y$. This is where structured $Y$ bite: for $Y = m^2$ and $x = m - j$, $Y \bmod x = j^2 \bmod (m - j)$ ($= j^2$ for $j < \sqrt m$), a quadratic residue pattern instead of a generic one; equivalently the depth phases $2m\sqrt n$ are integers for square $n$ (section 152's frozen directions). For $Y = g^2 r$ the frozen directions are those with $qp'r$ a square, and there the tangent point $x_v = g\sqrt{rq/p'}$ and $Y/x_v$ are rationals of small denominator: the offsets $\alpha$ near $x_v$ form a rational rotation, i.e. the residues $Y \bmod x$ near $x_v$ are periodic with a small period, not generic.

Sign of the square deficit (heuristic, consistent with section 152): a frozen phase $G = 2\sqrt{nY} \in \mathbb Z$ puts the first lattice line of the direction at the maximal distance ($m_0 = G + 1$, chord width $\sqrt{2G}/n$, the largest possible), so the lattice points of the region on that line are as many as possible and all collinear on one long edge, which suppresses the vertices a generic phase would produce in that $x$-range. Frozen phases therefore lower $V$: a deficit, as measured ($-0.42\,T$ at squares, negative in every test). The size: $\asymp T$ frozen directions (one-parameter family $n = s^2$, $s \le Y^{1/6}$) each costing $O(1)$ vertices.

Exceptional $Y$ in the residue formulation: those for which $Y/x$ is a rational of small denominator at many $x$ in the band whose slope $Y/x^2$ is simultaneously near a rational of small height (so that the rational rotation of the offsets is aligned with a hull direction): $x \mid sY$ for small $s$ with $x$ near $\sqrt{sY}\cdot(\text{small rational})$; this happens for $Y$ with a large square part ($Y = g^2r$, $g \gtrsim Y^{1/3}$, density $Y^{-1/3}$), in agreement with section 152. Whether there are exceptional $Y$ of another kind (not from the square part) is not settled by this note; the data of section 152 (random $Y$, highly composite $Y$, primes) show none above the mean.

## 4. Summary and labels

| statement | label |
|---|---|
| Lemma A: edge length $\le 2b^{3/2}/\sqrt Y$; vertex status local within $R(x) \asymp 2x^{3/2}/\sqrt Y$ | proved; checked $0$ mismatches ($10^7$ all $x$, $10^8$ 2000 $x$) |
| $V = \sum_x L_x$, $L_x$ a function of $Y \bmod x$ (exact) and $\lfloor Y/x\rfloor \bmod x$ (coarse) | proved (from Lemma A and $Y/x' = (Y/x)/(1 + k/x)$) |
| Local counts vary in $Y$ with period $x$ at the bottom of the band | computed (registered P1: see outcomes) |
| Period structure at $x = 8000, 16000, 28460$ | computed (registered P2: see outcomes) |
| Residue formulation; Weyl sums $S_{h,k}$; van der Corput range $x > (hY)^{1/3}$, $L > R(x)$ | derived |
| Bottom segment share $6\varepsilon$ deterministic; top octave $\beta$ does not average | derived |
| Square deficit sign from the maximal first chord | heuristic |


Clock: 23:56 UTC, 25 Dec 2026.
