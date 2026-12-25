# gapH122 (loops 809–814, fork): the shift-coupled part $\mathrm{Mix}(Y)$ at a single integer $Y$

Scope: the $k_2 \ne 0$ (shift-coupled, "mixed") part of the pointwise fluctuation $V(Y) - \mu(Y)$ of the band hull, deterministically at every integer $Y$. Companion of Theorem H (h120, pure part via the divisor problem). Files: `mix_decomp.py` (+ `mix_100000000_10.json`, `mix_1000000000_10.json`, `run_mix.log`), `analyze.py` (+ `analyze.out`), `classsums.py` (+ `classsums_1e9.out`). All runs under `ulimit -v 1500000`, `timeout`, `nice`; longest 4 min.

## 0. Exact form of the indicator and of the decomposition (proved, exact)

Band hull = lower hull of the lattice points with $xy \ge Y_1 := Y + 1$, $z < x \le A = \lfloor\sqrt Y\rfloor$. Direction $v = (q, p')$ primitive ($q, p' \ge 1$, slope $p'/q \ge 1$), normal $(p', q)$, $n = qp'$, $G_v = 2\sqrt{nY_1} = \min\{p'x + qy : xy = Y_1\}$, $\lambda_v = 2n^{3/2}/\sqrt{Y_1}$, tangent point $x_v = \sqrt{Y_1q/p'}$, $\bar p' = p'^{-1} \bmod q$. The lattice lines $p'x + qy = m$ with $m \ge G_v$ are $m_j = \lfloor G_v\rfloor + 1 + j$, $j \ge 0$ (when $4nY_1$ is a square the line $m = G_v$ holds the single tangent point and $v$ is not an edge); their lattice points have $x \equiv m\bar p' \pmod q$, spacing $q$ in $x$; the chord is $\{x : p'x^2 - mx + qY_1 \le 0\}$ of width $W_j = \sqrt{m_j^2 - G_v^2}/n$ in lattice units, exactly $W_j = \sqrt{d_j(2G_v + d_j)}/n$ with the depth $d_j = j + \varphi'$, $\varphi' = \lfloor G_v\rfloor + 1 - G_v \in (0, 1]$ ($= 1 - \{G_v\}$, the orientation remark of the manuscript). The comb offset relative to the chord centre $x_c = m/(2p')$ is $\theta_j = \theta_0 + js'$ with
$$s' = \frac{\bar p' - 1/(2p')}{q} = s_v - \frac1{2n}, \qquad \theta_0 = \Bigl\{\frac{m_0\bar p'}{q} - \frac{m_0}{2p'}\Bigr\}, \quad m_0 = \lfloor G_v\rfloor + 1 .$$
**Lemma 1 (vertex manuscript) in this form:** $E_v = 1$ iff the first $j$ with a lattice point on the chord has at least two. `mix_decomp.py` evaluates this exactly in integers for every primitive $v$ with $\lambda_v \le \Lambda = 30$ and $x_v$ in the band, and compares the set $\{v : E_v = 1\}$ with the edge directions of the actual band hull: at $Y = 10^6$ the two sets differ by one direction (a band end); at $10^8$ by $1$–$6$, at $10^9$ by $3$–$13$ (edges with $\lambda_v > 30$ plus one end), against $V \approx 1000$ and $2500$. So the exact criterion is right and the direction set $\lambda \le 30$ misses $0.1$–$0.5$ % of the edges (the tail $\int_{30}^\infty\lambda^{-1/3}P_{\rm edge} \approx 2\cdot30^{-4/3}/I = 0.8$ % of $\mu$, consistent).

Note on $q = 1$: there $s_v = 0$ but $\theta_0 = \{-m_0/(2p')\}$ is still a phase of its own (the position of the chord centre modulo the unit lattice spacing), so the shift-coupled part exists for $q = 1$ too, with denominator $2p'$ in place of $q$. The frequency bookkeeping of h101 Lemma 1 ($\xi = 2a\sqrt{\sigma}$, $a = k_1q + k_2\bar p'$) is for $q \ge 2$ with the $1/(2n)$ term dropped; nothing below depends on it.

**Decomposition.** With $F_v(\varphi', \theta_0) := E(\lambda_v, s'; \varphi', \theta_0)$ (exact widths), $f_v(\varphi') := \int_0^1F_v\,d\theta_0$ (the $k_2 = 0$ part of the Fourier series in $\theta_0$, i.e. exactly the pure modes) and $P_v := \int_0^1f_v\,d\varphi'$:
$$V(Y) = \underbrace{\sum_vP_v}_{\mu_{\rm model}(Y)} + \underbrace{\sum_v\bigl(f_v(\varphi'_v) - P_v\bigr)}_{P(Y)} + \underbrace{\sum_v\bigl(E_v - f_v(\varphi'_v)\bigr)}_{\mathrm{Mix}(Y)} + O(\text{ends}, \lambda > \Lambda).$$
$P(Y)$ is the depth-phase (pure) part, $\mathrm{Mix}(Y)$ the shift-coupled part; both are computed exactly per direction ($\theta_0$-grid 512, $\varphi'$-grid 32).

## 1. Task A: is it a Kloosterman sum? (derived; one proved lemma)

Fix $q \ge 2$ and the mode $(k_1, k_2)$, $k_2 \not\equiv 0 \pmod q$. The mixed phase of direction $v$ is
$$e\Bigl(k_1\{G_v\} + k_2\,\frac{\bar p'\lfloor G_v\rfloor}{q}\Bigr) \qquad(\text{up to the } m_0/(2p') \text{ term, which is a smooth function of } p' \text{ and is absorbed in the weight}).$$

**Lemma A1 (structure; proved).** Split $p'$ by its residue $a \bmod q$, $(a, q) = 1$, $\bar a = a^{-1} \bmod q$. In the class $p' = a + qm$ the inverse $\bar p' = \bar a$ is constant and the phase is
$$e\bigl(\vartheta\lfloor f(m)\rfloor + k_1f(m)\bigr), \qquad \vartheta = \frac{k_2\bar a}{q}, \quad f(m) = 2\sqrt{qY_1(a + qm)} .$$
With the sawtooth expansion $e(-\vartheta\{t\}) = \sum_{j \in \mathbb Z}b_j(\vartheta)e(jt)$, $b_j = (1 - e(-\vartheta))/(2\pi i(j + \vartheta))$ (so $|b_j| \asymp 1/(|j| + 1)$ for $\vartheta$ away from $0$; truncation at $|j| \le J$ by a Vaaler majorant costs $O(1/J)$ per term), the class sum is a superposition of **van der Corput sums**
$$S_{q,a}^{(c)} = \sum_{m}w(m)\,e\bigl(c\,f(m)\bigr), \qquad c = j + \vartheta + k_1 \in \mathbb Q \setminus\{0\},$$
and no Kloosterman sum occurs: within a class the inverse is a constant, and across classes the numerators $\lfloor G_v\rfloor \bmod q$ are different for every $p'$ ($G_v$ moves by $\partial G/\partial p' = \sqrt{qY_1/p'} \asymp qY^{1/3} \gg q$ per unit step), so no residue class of $p'$ carries a fixed numerator. Conversely, decomposing instead by the pair $(p' \bmod q, \lfloor G_v\rfloor \bmod q) = (a, \mu)$ gives
$$\mathrm{Mix}_q = \sum_{a, \mu}N(a, \mu)\,e(k_2\mu\bar a/q) = \frac1q\sum_{u \bmod q}\ \sum_{a \in (\mathbb Z/q)^{\ast}}e(-ua/q)\,W(u, k_2\bar a), \qquad W(u, w) = \sum_{p'}e\Bigl(\frac{up' + w\lfloor G_v\rfloor}{q}\Bigr),$$
(the character sum over $\mu$ forces $w \equiv k_2\bar a$; the flat part of $N$ drops out because $\sum_\mu e(k_2\mu\bar a/q) = 0$): so $\mathrm{Mix}_q$ is **exactly the joint discrepancy of the pairs $(p' \bmod q, \lfloor 2\sqrt{qp'Y_1}\rfloor \bmod q)$ against the Kloosterman-type weights $e(k_2\mu\bar a/q)$**. The Weil bound enters only if one expands $e(k_2\mu\bar a/q) = q^{-1}\sum_uS(k_2\mu, -u; q)e(ua/q)$; it gives $|S| \le d(q)\sqrt q$ per term, i.e. a bound $\sqrt q$ per direction, worse than the trivial $1$: the sum over $p'$ runs through the numerators, not through the inverses. $\square$

**Proposition A2 (deterministic bound per class; proved modulo the recalled exponent pair).** In the class $(q, a)$ the index $m$ runs over $L \asymp N/q^2$ terms ($N = (\Lambda\sqrt{Y_1}/2)^{2/3} \asymp Y^{1/3}$ the norm cutoff), and
$$f'(m) = cq\sqrt{qY_1/p'} \asymp c\,q^2Y^{1/3} =: \lambda_1, \qquad f''(m) \asymp \lambda_1/L \asymp c\,q^4 \gg 1 .$$
An exponent pair $(k, l)$ (recalled: $\sum_{m \sim L}e(f(m)) \ll \lambda_1^kL^l + \lambda_1^{-1}$ for $f$ with $f^{(r)} \asymp \lambda_1L^{1 - r}$) gives
$$|S_{q,a}^{(c)}| \ll c^kY^{(k + l)/3}q^{2k - 2l}, \qquad \frac{|S_{q,a}^{(c)}|}{L} \ll c^k\,Y^{(k + l - 1)/3}\,q^{2 + 2k - 2l}.$$
For $(k, l) = (1/6, 2/3) = A(1/2, 1/2)$ the ratio is $c^{1/6}Y^{-1/18}q$; for Bourgain's $(13/84, 55/84)$ (recalled, 2017) it is $c^{13/84}Y^{-0.0635}q^{1.0}$. Because $f'' \gg 1$, the B-process maps the sum to a dual of length $f''L \asymp cq^2Y^{1/3}$ (longer than the original by $cq^4$) and gains nothing by itself; the exponent pairs above are self-dual under $B$ in this regime. The class sums are supercritical: there is **no saving unless $q < Y^{(1 - k - l)/3}$**, i.e. $q \le Y^{1/18}$ (resp. $Y^{0.0635}$). Summing the $\varphi(q)$ classes trivially and the sawtooth modes with $|b_j| \ll 1/(|j| + 1)$ (Vaaler truncation at $J = Y^\varepsilon$):
$$\mathrm{Mix}_{q \le Q_0}(Y) \ll Y^{\varepsilon}\sum_{q \le Q_0}\varphi(q)\,Y^{(k+l)/3}q^{2k - 2l} \ll Y^{(k + l)/3 + \varepsilon}Q_0^{2 + 2k - 2l} = Y^{5/18 + \varepsilon}Q_0 \quad\text{for } (1/6, 2/3),$$
which is $o(Y^{1/3})$ for $Q_0 \le Y^{1/18 - 2\varepsilon}$. $\square$

**Theorem H-complement (derived from A1, A2).** For every integer $Y$,
$$\mathrm{Mix}(Y) = \mathrm{Mix}_{q \le Q_0}(Y) + \mathrm{Mix}_{q > Q_0}(Y), \qquad |\mathrm{Mix}_{q \le Q_0}| \ll Y^{1/3 - \delta}\ (\delta = 1/18 - 3\varepsilon,\ Q_0 = Y^{1/18 - 2\varepsilon}),$$
while $\mathrm{Mix}_{q > Q_0}$ is bounded only trivially, by the number of directions with $q > Q_0$, which is $(6/\pi^2)Y^{1/3}\ln(T/Q_0)(1 + o(1))$ against $(6/\pi^2)Y^{1/3}\ln T$ in all: a fraction $1 - 6\cdot\tfrac1{18} = \tfrac23$ (resp. $0.62$ with Bourgain's pair) of the directions. So the deterministic bound removes the mixed fluctuation of the small-$q$ third of the directions with a power saving and leaves two thirds at the trivial bound: **no $o(\mu)$ statement for every $Y$ follows**, and no constant below $1$ on the trivial mixed mass helps the exact constant $c'$. The $2$-dimensional sum over $(q, p')$ has no smooth structure in $q$ (the inverse $\bar p' \bmod q$ enters the frequency), so the $2$-d van der Corput method does not apply across $q$.

**The exact remaining single-$Y$ object (stated).** For $Y^{1/18} < q \le T = Y^{1/6}$ (where each residue class holds $L \asymp Y^{1/3}/q^2 \le Y^{2/9}$ terms, down to $O(1)$ at $q \asymp T$), the cancellation must come from the sum over the classes $a$, i.e. from the pseudo-randomness of the numerators: the **floor-twisted hyperbola sum**
$$\mathcal K_q(Y) = \sum_{(a,q) = 1}\ \sum_{p' \equiv a\,(q),\ \lambda_v \le \Lambda}w(p')\,e\Bigl(k_1\{G_v\} + k_2\,\frac{\bar a\lfloor 2\sqrt{qp'Y_1}\rfloor}{q}\Bigr), \qquad \text{needed: } \sum_{Q_0 < q \le T}|\mathcal K_q(Y)| = o\bigl(Y^{1/3}\ln Y\bigr),$$
equivalently the joint equidistribution of $(p' \bmod q, \lfloor 2\sqrt{qp'Y_1}\rfloor \bmod q)$ over the band's $p'$-range at fixed $q$, with discrepancy $o(1)$ uniformly in $q \le T$ (at $q \asymp T$ the range has length $\asymp T$, one point per class, and $\lfloor G_v\rfloor \bmod q$ is a quadratic Beatty sequence modulo $q$ with slope $\asymp\sqrt Y$). No Kloosterman bound, no exponent pair and no large sieve addresses it at a single $Y$; the window averages of the manuscript handle it only because $Y$ moves.

## 2. Task B: numerics (computed)

`mix_decomp.py Y0 step 10 30`: ten values of $Y$ spaced by $1000$ at $10^8$ and by $3000$ at $10^9$ (beyond the correlation length $0.3$–$0.5\,Y^{1/3}$ of h119), $\Lambda = 30$, $D = 5332$ and $12\,893$ directions.

| $Y$ | $T$ | $V - \mu_{\rm model}$: mean, sd | sd $P$ | sd $\mathrm{Mix}$ | $\max|\mathrm{Mix}|$ | corr$(V - \mu, P)$, corr$(V - \mu, \mathrm{Mix})$ | variance shares $P$, Mix, $2\,$cov | $\mu_{\rm model}/$law |
|---|---|---|---|---|---|---|---|---|
| $10^8$ | 21.5 | $-7.0$, $19.4$ ($0.90\,T$) | $14.4$ ($0.67\,T$) | $19.9$ ($0.92\,T$) | $49.0$ | $0.34$, $0.72$ | $0.56$, $1.06$, $-0.69$ | $1.062$ |
| $10^9$ | 31.6 | $3.5$, $38.1$ ($1.21\,T$) | $29.1$ ($0.92\,T$) | $24.8$ ($0.78\,T$) | $56.0$ | $0.72$, $0.62$ | $0.64$, $0.46$, $-0.12$ | $1.054$ |

(Ten samples each: the shares carry errors of order $0.3$; both parts are of the order of $T = Y^{1/6}$, in line with the 33–62 % / 38–67 % split of the indicator variance in h101.) Scale comparison: $\max|\mathrm{Mix}| = 56$ at $10^9$ is $0.0027\,Y^{1/3}\ln Y$ and $0.08\,Y^{0.315}$; rms $|\mathrm{Mix}|/Y^{1/6} = 1.05$ and $0.79$. $\mu_{\rm model}/$law $= 1.062, 1.054$ reproduces the finite-size excess $1.060, 1.049$ of h117 from the model's own means. $V_{\rm model} - V_{\rm true} \in [-10, 1]$ (edges with $\lambda > 30$).

**Per $q$** (`analyze.out`): the rms of $\mathrm{Mix}_q$ over the ten $Y$ divided by $\sqrt{\#\{v : q\}}$ is $0.17$–$0.39$ for every $q$ among the top eight (e.g. $q = 3$: $626$ directions, rms $9.7$, ratio $0.39$; $q = 1$: $1000$ directions, rms $8.5$, ratio $0.27$ at $10^9$); and $\sqrt{\sum_q\mathrm{rms}^2} = 19.5, 25.6$ against sd$\,\mathrm{Mix} = 19.9, 24.8$: the per-$q$ mixed sums are at square-root scale and uncorrelated across $q$. The "Weil-type" comparison $d(q)\sqrt q\lceil\#/\varphi(q)\rceil$ exceeds the trivial count for every $q$ (Lemma A1). Directions with $q > Y^{1/18}$: $83$ % at $10^8$, $74$ % at $10^9$ (asymptotically $2/3$).

**Within classes** (`classsums_1e9.out`, $k = (0, 1)$, $Y = 10^9$, $q = 2..40$): rms $|S_{q,a}|/\sqrt L = 0.5$–$1.5$ and $|\sum_aS_{q,a}|/\sqrt{\sum L} = 0.3$–$1.6$ (square-root cancellation inside and across classes, $L$ from $999$ at $q = 2$ to $2.8$ at $q = 40$); the exponent-pair bound of A2 divided by the trivial $L$: $0.54$ ($q = 2$), $0.69$ ($3$), $0.89$ ($4$), $1.08$ ($5$), $2.15$ ($11$), $7.1$ ($40$): the deterministic saving exists for $q \le 4$ only at $10^9$, as $Y^{-1/18}q < 1 \iff q < 3.2$ predicts up to constants. $f'(m) = \lambda_1$ runs from $2.6\cdot10^4$ to $10^6$: the sums are far supercritical.

## 3. Task C: statement (labels)

| statement | label |
|---|---|
| exact edge criterion in integers; $\{E_v = 1\}$ = hull edge set up to $\le 13$ directions ($\lambda > 30$, ends) | proved; checked at $10^6, 10^8, 10^9$ |
| decomposition $V = \mu_{\rm model} + P + \mathrm{Mix}$ with $P$ = $\theta_0$-average part, $\mathrm{Mix}$ = rest | exact |
| Lemma A1: no Kloosterman sum at fixed $(q, a)$; $\mathrm{Mix}_q$ = joint discrepancy of $(p' \bmod q, \lfloor G\rfloor \bmod q)$; Weil useless | proved |
| Proposition A2: class sums are van der Corput sums with $f'' \asymp cq^4 \gg 1$; exponent pair $(k, l)$ saves iff $q < Y^{(1 - k - l)/3}$ | proved modulo recalled exponent pairs ($(1/6, 2/3)$; Bourgain $(13/84, 55/84)$) and the Vaaler truncation |
| Theorem H-complement: $\mathrm{Mix}_{q \le Y^{1/18 - \varepsilon}} \ll Y^{1/3 - 1/18 + \varepsilon}$ for every $Y$; $\mathrm{Mix}_{q > Y^{1/18}}$ only trivial ($2/3$ of the directions) | derived |
| no $o(\mu)$ deterministic bound on $\mathrm{Mix}(Y)$ from Kloosterman, exponent pairs or $2$-d van der Corput | derived (negative) |
| $P$ and Mix both $\asymp T$ at single $Y$; shares $0.56$–$0.64$ / $0.46$–$1.06$; per-$q$ and per-class square-root cancellation | computed |

**Obstruction, exactly:** the floor-twisted hyperbola sum $\mathcal K_q(Y)$ for $Y^{1/18} < q \le Y^{1/6}$: equidistribution of $(p' \bmod q, \lfloor 2\sqrt{qp'Y_1}\rfloor \bmod q)$ at a single $Y$, weighted by $e(k_2\bar a\mu/q)$; for $q \asymp Y^{1/6}$ one term per class and the whole cancellation lies in the quadratic Beatty sequence $\lfloor G(p')\rfloor \bmod q$ across a complete residue system. Together with Theorem H (pure part, h120), the pointwise law for every $Y$ is equivalent to $\sum_{q > Y^{1/18}}\mathcal K_q(Y) = o(Y^{1/3}\ln Y)$.
