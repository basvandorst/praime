# Hypothesis M for the integer-radius theorem: superseded for $H \gg T\log T$, exactly located for $H \le T$

Fork gapH92 (loops 655–658). Sources: h89 `DERIVATION.md` (Theorem I, the frozen class), h46 `DERIVATION.md` section 2 (mean Erdős–Turán lemma, Hypothesis M as $W(a,b) = o(T^2)$), VERTEX_THEOREMS_25DEC.md Lemma 5, h45. Scripts here: `dioph.py` (cell at $R = 10^5$), `mform.py`, `hist.py` (shells $T \in [50, 400]$); outputs `*.json`, `*.log`.

## 0. Result in one paragraph

Per primitive direction $v = (p', -q)$, $n = p'^2 + q^2 = t^2$, $N \equiv q\,p'^{-1} \pmod n$, the integer-radius Kronecker point is $r\,(\sqrt n, N/\sqrt n) \bmod 1$ (up to the skew of h89). For a mode $k = (k_1, k_2) \ne 0$ put $A = k_1 n + k_2 N$. Then $\|k\cdot\alpha_v\| = \|A/\sqrt n\|$ obeys an **exact dichotomy** (Lemma 2): either $v$ is frozen for $k$ in h89's sense, $(A^2 + k_2^2)/n = j^2$, and then $\|A/\sqrt n\| \asymp k_2^2/(|k| n^{3/2})$; or
$$\|k\cdot\alpha_v\| \;\ge\; \frac{n - k_2^2}{\sqrt n\,(2|A| + \sqrt n)} \;\ge\; \frac{1 - k_2^2/n}{(2|k_1| + 2|k_2|)\,t + 1}.$$
There is nothing in between: the small values of $\|k\cdot\alpha_v\|$ are arithmetic, not random. Consequently (Theorem 1) every non-frozen direction equidistributes on its own over $r \in [R, R + H)$ with discrepancy $\ll \sqrt{t\log H/H}$, so the non-frozen class of Theorem I is **unconditional for $H \ge R^{1/3 + \varepsilon}$**; Hypothesis M (the average over directions of the Weyl sums $W(a, b)$) is needed only for $H \le T \asymp R^{1/3}$, and there it is equivalent to the equidistribution of $\sqrt{M_v} \bmod 1$ over the shell, $M_v = ((k_1 n + k_2 N)^2 + k_2^2)/n \in \mathbb Z$ (Section 3), which for the pure mode $(0, 1)$ needs the roots of $x^2 \equiv -1 \pmod n$ to equidistribute in intervals of length $n^{1/2 + \varepsilon}$: beyond Hooley's $n^{3/4}$. Labels: Lemmas 1–2 and Theorem 1 proved (Theorem 1 modulo the Erdős–Turán–Koksma form already used in h46); the reformulation of Section 3 proved; the identification of the $H \le T$ obstruction derived; Hypothesis M in that range computed (decay $T^{-0.45}$ observed), not proved.

## 1. Lemma 1 (the shift is a square root of $-1$; proved)

$\gcd(p', n) = \gcd(p', q^2) = 1$, so $N$ exists, and $p'^2 \equiv -q^2 \pmod n$ gives $N^2 \equiv q^2 p'^{-2} \equiv -1 \pmod n$. Hence $w_v := (N^2 + 1)/n$ is a positive integer. (Checked on 57314 directions of the shell $T \in [200, 400]$: 0 failures.)

## 2. Lemma 2 (exact dichotomy; proved)

Let $k = (k_1, k_2) \ne 0$, $K = |k_1| + |k_2|$, $A = k_1 n + k_2 N \in \mathbb Z$, $|A| \le Kn$, $j$ the nearest integer to $A/\sqrt n$, $D = A^2 - j^2 n$. Then
$$\|k\cdot\alpha_v\| = \Bigl|\frac{A}{\sqrt n} - j\Bigr| = \frac{|A - j\sqrt n|\,|A + j\sqrt n|}{\sqrt n\,|A + j\sqrt n|} = \frac{|D|}{\sqrt n\,|A + j\sqrt n|}, \qquad |A + j\sqrt n| \le 2|A| + \tfrac12\sqrt n .$$
By Lemma 1, $D \equiv A^2 \equiv k_2^2N^2 \equiv -k_2^2 \pmod n$, so $D = -k_2^2 + mn$ with $m \in \mathbb Z$.

* $m = 0$: $A^2 + k_2^2 = j^2 n$, i.e. $(A^2 + k_2^2)/n$ is a perfect square: this is exactly h89's frozen condition for the mode $k$. Then $\|k\cdot\alpha_v\| = k_2^2/(\sqrt n\,|A + j\sqrt n|) \asymp k_2^2/(|k|\,n^{3/2})$ (and $= 0$ when $k_2 = 0$: Pythagorean $t \in \mathbb Z$).
* $m \ne 0$: $|D| \ge n - k_2^2$, hence the displayed lower bound; for $k_2^2 \le n/2$ it is $\ge 1/((4K + 1)t)$.

The bound is attained up to a constant by the near-axis directions ($q = 1$: $\|\sqrt n\| = 1/(2p') + O(p'^{-3}) \approx 1/(2t)$). Check (`dioph.py`): cell $n \in [2000, 2300]$ (142 directions), all 168 modes $|k|_\infty \le 6$: 0 violations; the minimum over non-frozen pairs of $\|k\cdot\alpha_v\|$ divided by $(n - k_2^2)/(\sqrt n(2|A| + \sqrt n))$ is $1.0011$. Small-value counts $\#\{v : \|k\cdot\alpha_v\| < 1/H\}$ at $H = 600$: modes $(1,0), (0,1), (1,1), (1,-1)$ give $0, 5, 2, 5$ directions, **all frozen for that mode**, 0 non-frozen (a uniform model would give $0.47$ per mode).

## 3. Reformulation: an integer controls each mode (proved)

$(A^2 + k_2^2)/n = k_1^2 n + 2k_1k_2N + k_2^2 w_v =: M_v(k) \in \mathbb Z$ (Lemma 1), and $A/\sqrt n = \operatorname{sign}(A)\sqrt{M_v - k_2^2/n}$. So $\|k\cdot\alpha_v\| = \|\sqrt{M_v - k_2^2/n}\|$, $v$ is frozen for $k$ iff $M_v(k)$ is a perfect square, and for the pure mode $(0, 1)$: $M_v = w_v = (N_v^2 + 1)/n$. (Identity checked on 57314 directions, 3 modes, 0 failures.) Hypothesis M for the mode $k$ at scale $1/H$ is therefore the statement that the integers $M_v(k)$, $v$ in the shell, have $\sqrt{M_v} \bmod 1$ equidistributed down to scale $1/H$ (minus the perfect squares).

## 4. Theorem 1 (per-direction equidistribution for $H \gg t\log H$; proved modulo the ETK form of h46)

Let $v$ be non-frozen for every mode with $|k|_\infty \le Q$, where $Q \le t/\sqrt 2$. Erdős–Turán–Koksma on $\mathbb T^2$ for the Kronecker sequence $r\alpha_v$, $r \in [R, R + H)$, with the Dirichlet-kernel bound $\min(1, 1/(2H\|k\cdot\alpha_v\|))$ and Lemma 2:
$$D_H(v) \ll \frac1Q + \sum_{0 < |k|_\infty \le Q}\frac{1}{r(k)}\cdot\frac{(4K + 1)t}{H} \ll \frac1Q + \frac{t\,Q\log Q}{H}, \qquad r(k) = \max(1, |k_1|)\max(1, |k_2|),$$
using $\sum_{|k|_\infty \le Q} K/r(k) \ll Q\log Q$. With $Q = \lceil\sqrt{H/(t\log H)}\rceil$ (admissible when $H \le t^3/(2\log H)$, which holds for $H = o(R)$ at $t \asymp R^{1/3}$):
$$D_H(v) \ll \sqrt{\frac{t\log H}{H}}, \qquad\text{uniformly over non-frozen } v .$$
The skew $(x, y) \mapsto (x, y - s_vx)$ of h89 is a measure-preserving piecewise-affine bijection of $[0,1)^2$ and the edge indicator has discontinuities on finitely many smooth curves (h46 section 2), so the Koksma–Hlawka step of h46 turns $D_H(v) \to 0$ into $\frac1H\sum_r E_v(\varphi_r, \theta_r) = \bar E_v^{\rm unif} + o(1)$ per direction, with no average over directions.

**Corollary (Theorem I, non-frozen class, unconditional).** In h89's Theorem I the non-frozen class contributes its uniform average $+ o(1)$ for every $H \ge R^{1/3 + \varepsilon}$ (the direction cutoff of the manuscript is $t \le \eta^{-1}R^{1/3}$, and $\sqrt{t\log H/H} \to 0$ there). The frozen correction $\Delta(R, H)$ is untouched (it is not an equidistribution failure but an exact relation), so h89's refutation of the "deficit vanishes for $H \ge 3R^{1/3}$" clause stands. Hypothesis M, i.e. $W(a, b) = o(T^2)$, is **not needed** in this range: the averaging over directions that h46 built it for is replaced by the per-direction Diophantine bound of Lemma 2.

## 5. The obstruction for $H \le T$, stated exactly (derived)

For $H \le t$ the Dirichlet-kernel bound $(4K+1)t/H$ is trivial and one needs the mean over the shell of $\min(1, 1/(H\|k\cdot\alpha_v\|))$ to be $o(1)$, i.e. by Section 3: $\#\{v : \|\sqrt{M_v(k)}\| \lesssim 1/H\} = o(\#v)$ for each fixed $k$, with the frozen (square $M_v$) directions removed. Two components.

* Deterministic non-equidistribution: near-axis directions with $q^2 \le 2p'/H$ have $\|\sqrt n\| \approx q^2/(2p') \le 1/H$, so their $r\sqrt n$ orbit covers only part of the circle in $H$ steps. Their fraction of the shell is $\ll \sqrt{2/(TH)}$: harmless in the mean, but it shows that no per-direction statement holds for $H \le t$.
* The arithmetic input: for the pure mode $(0, 1)$, $\sqrt{w_v} \in (0, \sqrt n)$ and, if $N_v$ were uniform on $[0, n)$, $\sqrt{w_v} \approx N_v/\sqrt n$ would be uniform on $[0, \sqrt n)$, so $\sqrt{w_v} \bmod 1$ equidistributed with discrepancy $\ll 1/\sqrt n$. An interval of $N$ of length $L$ maps to an interval of $\sqrt w$ of length $\approx L/\sqrt n$, which covers a full period of the fractional part only when $L \gtrsim \sqrt n$. So Hypothesis M for $(0, 1)$ follows from the equidistribution of the roots $N$ of $x^2 \equiv -1 \pmod n$ in intervals of length $n^{1/2 + \varepsilon}$, averaged over $n$ in the shell. Hooley's bound (incomplete Kloosterman sums, $\sum_{n \le X}\sum_\nu e(h\nu/n) \ll X^{3/4 + \varepsilon}$) gives intervals of length $n^{3/4 + \varepsilon}$ only (recalled, medium confidence; the sharper Duke–Friedlander–Iwaniec / Tóth results for roots of quadratic congruences are recalled with low confidence as to whether they reach $n^{1/2+\varepsilon}$ for composite $n$ on average). The mixed modes add the smooth term $k_1^2 n + 2k_1k_2N$ and need the same input. This is the same obstruction h46 met ("frequency $\asymp \sqrt n$, beyond the Weil range"), now in the sharpest form: **the integers $M_v(k)$ must avoid the $n^{1/2}$-neighbourhoods of the squares at the right rate.**

## 6. Numerics

* Cell $R = 10^5$, $H = 600$, $n \in [2000, 2300]$ (`dioph.py`, `dioph.json`): 142 directions, 58 frozen for some $|k|_\infty \le 6$ (h89's class), 84 non-frozen. Two-dimensional star discrepancy of the 50400 points $(\varphi_r, \theta_r)$ of the non-frozen class on a $50 \times 50$ grid: $0.0017$ ($1/\sqrt{M} = 0.0045$). Per-direction star discrepancy ($20 \times 20$ grid) over the 84 non-frozen directions: mean $0.014$, max $0.036$ (the ETK bound with $Q = 3$ is $0.66$ on average: $H/t \approx 13$ is too small for the bound to bite, though the equidistribution is already visible).
* Shells $T \in [50, 100], [100, 200], [200, 400]$ (`hist.py`, `hist.json`), star discrepancy of $\sqrt{M_v} \bmod 1$ over non-frozen $v$: mode $(0, 1)$: $0.126, 0.094, 0.067$; mode $(1, 0)$: $0.068, 0.054, 0.038$; mode $(1, 1)$ at $T \in [200, 400]$: $0.032$. Decay $\approx T^{-0.45}$ per doubling. The deficit sits in the first tenth of the period (relative bin masses $1.51, 0.99, 1.13, 0.89, \ldots, 0.72$ for $(0,1)$ at $T \in [200, 400]$): the integers $M_v$ fall just above squares more often than uniform, the near-axis mechanism of Section 5 for $(1, 0)$ and its arithmetic analogue for $(0, 1)$. Hypothesis M at fixed $k$ is thus computed to hold with a power-law rate; not proved.

## 7. Status

| statement | label |
|---|---|
| $N^2 \equiv -1 \pmod n$, $w_v \in \mathbb Z$ | proved |
| exact dichotomy for $\|k\cdot\alpha_v\|$: frozen $\asymp k_2^2/(|k|n^{3/2})$ or $\ge (1 - k_2^2/n)/((2K)t + 1)$ | proved; 0 violations on $142 \times 168$ pairs |
| per-direction discrepancy $\ll \sqrt{t\log H/H}$ for non-frozen $v$ | proved modulo h46's ETK form |
| Theorem I's non-frozen class unconditional for $H \ge R^{1/3 + \varepsilon}$ | proved modulo the same assembly as Theorem I |
| Hypothesis M superfluous for $H \gg T\log T$ | proved |
| Hypothesis M for $H \le T$ $\Leftrightarrow$ equidistribution of $\sqrt{M_v(k)} \bmod 1$ at scale $1/H$ | proved (reformulation) |
| reduction of the pure mode to roots of $x^2 \equiv -1 \pmod n$ in intervals $n^{1/2 + \varepsilon}$ | derived; literature recalled, medium/low |
| Hypothesis M for $H \le T$ | computed (discrepancy $\sim T^{-0.45}$), open |
