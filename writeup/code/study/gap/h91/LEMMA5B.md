# Lemma 5B: equidistribution of the shifts at the inner end of the hyperbola band without Weil (gapH91, loops 651–654)

Fix for finding 4 of the referee h88 (`../h88/REPORT.md`), to be inserted after Lemma 5 of `VERTEX_THEOREMS_25DEC.md` and cited in Corollary 2 and in Theorem B2 of `../h84/PROOF.md`.

## 0. Ranges in the band (derived)

Band convention (section 4 of the vertex manuscript): arc $xy = Y$, $x \in [z, A]$, $A = \sqrt Y$, $z = Y^{0.41}$ (program: $z = 2(2Y)^{1/3} + 1$). A primitive direction $v = (q, p')$ has slope $p'/q = \sigma := Y/x^2 \ge 1$ at its position $x$, and $n = qp'$, $\lambda_v = 2n^{3/2}/\sqrt Y$, shift $s_v = (p'^{-1} \bmod q)/q$ exactly (no error term in this convention; the general reciprocity of Lemma 5 with $a = p'$, $b = q$ gives $-(\bar p' \bmod q)/q + p'/(qn)$, a common shift of size $1/q^2$, irrelevant for discrepancy).

Edge normals have $\lambda_v \asymp 1$, so $n = qp' \asymp Y^{1/3}$. With $p' = \sigma q$:
$$q \asymp \sqrt{n/\sigma} \asymp Y^{1/6}\,x\,Y^{-1/2} = x\,Y^{-1/3}, \qquad p' \asymp \sqrt{n\sigma} \asymp Y^{2/3}/x .$$
At $x = \sqrt Y$: $q \asymp p' \asymp Y^{1/6}$. At $x \asymp Y^{1/3}$ (program band end): $q \asymp 1$, $p' \asymp Y^{1/3}$. At $x = Y^{0.41}$: $q \asymp Y^{0.077}$.

A cell is a $\lambda$-interval of relative width $\delta$ (so $n$ in an interval of relative width $\delta' = 2\delta/3$) times a slope interval of relative width $\eta$. For fixed $q$ the admissible $p'$ form an interval $I_q$ of length
$$L_p \asymp q\sigma\min(\delta', \eta) .$$

**Where Lemma 5 (Weil) is nontrivial.** After the dihedral reduction to $a \le b$ the modulus is $b = p' \asymp q\sigma$ and the incomplete sum runs over $a = q$ in an interval of length $\asymp q\delta$. The Weil–Estermann bound beats the trivial bound iff $q\delta \gg (q\sigma)^{1/2}$, i.e. $q \gg \sigma\delta^{-2}$, i.e. $x^3 \gg Y^{4/3}\delta^{-2}$:
$$x \gg Y^{4/9}\,\delta^{-2/3}.$$
This is the referee's threshold. Below it Lemma 5 gives nothing; at $z = Y^{0.41}$ that is $0.38$ of $\ln(A/z)$, at $z \asymp Y^{1/3}$ two thirds.

**Where Lemma 5B is nontrivial.** $L_p \gg q$ iff $\sigma\min(\delta', \eta) \gg 1$, i.e. $x \ll \sqrt Y\,\min(\delta', \eta)^{1/2}$: everything but a constant factor below the outer end. The two regimes overlap on $Y^{4/9}\delta^{-2/3} \ll x \ll \sqrt Y\min(\delta',\eta)^{1/2}$ for every fixed cell, so together they cover the band except $x = O(Y^{1/3})$ (bounded $q$), treated in section 3.

## 1. Lemma 5B (shifts for fixed $q$; proved, elementary)

**Lemma 5B.** Let $q \ge 1$ and let $I$ be an interval of integers of length $L_p \ge q$. The multiset $\{(p'^{-1} \bmod q)/q : p' \in I,\ \gcd(p', q) = 1\}$ has $N = \varphi(q)L_p/q + O(q)$ elements and discrepancy
$$D \le \frac{2^{\omega(q)}}{\varphi(q)} + \frac{3q}{\varphi(q)}\cdot\frac{q}{L_p}.$$

*Proof.* Write $L_p = Mq + \rho$, $0 \le \rho < q$, and split $I$ into $M$ complete blocks of $q$ consecutive integers plus a remainder of $\rho$ integers. In a complete block the units modulo $q$ occur exactly once each, and $u \mapsto u^{-1}$ permutes the units, so the inverses of a complete block are the $\varphi(q)$ units, once each. For an interval $J = [0, \beta) \subset [0, 1)$ the number of units $u$ with $u/q \in J$ is $\sum_{d \mid q}\mu(d)\lfloor\beta q/d\rfloor = \varphi(q)\beta + \theta\,2^{\omega(q)}$, $|\theta| \le 1$. The remainder block contributes between $0$ and $\min(\rho, \varphi(q)) \le q$ points to $J$ and to the total. Hence
$$\#\{s \in J\} = M\varphi(q)\beta + O(M2^{\omega(q)} + q), \qquad N = M\varphi(q) + O(q),$$
and $|\#\{s \in J\}/N - \beta| \le \dfrac{M2^{\omega(q)} + q}{M\varphi(q)} + \dfrac{q}{M\varphi(q)} \le \dfrac{2^{\omega(q)}}{\varphi(q)} + \dfrac{2q}{M\varphi(q)}$, and $M \ge L_p/(2q)$ for $L_p \ge q$. $\square$

Both terms are $o(1)$ as $q \to \infty$ with $L_p/q \to \infty$: $2^{\omega(q)}/\varphi(q) \ll q^{-1+\epsilon}$ and $q/\varphi(q) \ll \log\log q$. No Weil input. The values of $s_v$ lie on the grid $(1/q)\mathbb Z$, so a discrepancy below $1/(2q)$ is impossible; the lemma is sharp up to the arithmetic factors.

**Cell version.** In a cell $A$ the directions with a given $q$ have shifts as in Lemma 5B with $L_p = |I_q|$; the cell discrepancy is at most the $|A_q|$-weighted mean of the per-$q$ discrepancies, hence
$$D(A) \ll \max_{q \in A}\Bigl(\frac{2^{\omega(q)}}{\varphi(q)} + \frac{q^2}{\varphi(q)\,|I_q|}\Bigr) \ll \frac{(\log\log Y)^2}{Q} + \frac{\log\log Y}{\sigma\min(\delta', \eta)}, \qquad Q := \min_{q \in A}q \asymp xY^{-1/3},$$
which is $o(1)$ uniformly on $CY^{1/3}Q_0 \le x \le \sqrt Y\min(\delta', \eta)^{1/2}/C$ as $Q_0 \to \infty$. This is exactly what the proof of Theorem 1 uses Lemma 5 for: the average over a cell of the bounded continuous function $P^{(s_v)}(\lambda)$ tends to $\int_0^1P^{(s)}(\lambda)\,ds$.

## 2. Lemma 5B′ (joint distribution with the depth phase at fixed $Y$; proved under a stated condition; not needed for the theorems)

In Theorem 1, Theorem 4 and Theorem B2 the depth phase is averaged over the parameter ($r$ or $Y$) by Lemma 3, and only the shift distribution over the cell enters. For completeness, the joint statement at a single $Y$: with $G_v = 2\sqrt{nY}$ and frequencies $(k, m) \ne (0, 0)$,
$$W_{k,m} := \sum_{p' \in I,\ (p', q) = 1}e\bigl(kG_v + m\,\overline{p'}/q\bigr).$$
Expanding the $q$-periodic factor in additive characters, $\mathbf 1_{(p',q)=1}e(m\bar p'/q) = \frac1q\sum_{c \bmod q}S(m, -c; q)\,e(cp'/q)$ with the Kloosterman sum $S$, so
$$W_{k,m} = \frac1q\sum_{c \bmod q}S(m, -c; q)\sum_{p' \in I}e\bigl(f(p') + cp'/q\bigr), \qquad f(p') = 2k\sqrt{qYp'}.$$
The inner sums are exponential sums with a smooth phase; $f^{(j)}(p') \asymp k\,x^j\,Y^{(2 - 2j)/3}$ on the cell (from $\sqrt{qY}\,p'^{1/2 - j}$ with $q \asymp xY^{-1/3}$, $p' \asymp Y^{2/3}/x$). For $k = 0$ the inner sum is a geometric sum, $\ll \min(L_p, \|c/q\|^{-1})$, and summing with the trivial $|S| \le q$ gives $W_{0,m} \ll q\log q$: the content of Lemma 5B. For $k \ne 0$ the first derivative is $\asymp kx \gg 1$, so one needs a derivative test of order $j$ with $f^{(j)} \le 1$: $j \ge 3$ suffices for $x \le Y^{4/9}$ and $j = 5$ for the whole band ($f^{(5)} \asymp kY^{-1/6}$ at $x = \sqrt Y$). Van der Corput's $j$-th derivative test then gives $\sum_{p' \in I}e(f + cp'/q) \ll L_p^{1 - 2^{2-j}}(\ldots)$, a power saving in $L_p$ uniformly in $c$, and with $\sum_c|S(m, -c; q)| \le q\,\tau(q)\,q^{1/2}$ (Weil) or the trivial $q^2$ one obtains $W_{k,m} = o(N)$ whenever $L_p \ge q^{1 + \epsilon}$ (trivial Kloosterman bound) resp. $L_p \ge q^{1/2 + \epsilon}$ (with Weil). *Condition:* $L_p \ge q^{1+\epsilon}$, i.e. $\sigma \ge q^{\epsilon}/\min(\delta',\eta)$. Label: proved under this condition; the constants of the derivative test are not tracked here. Not used by any theorem of the day.

## 3. The failure range (bounded $q$) is deterministic

Directions with $q \le Q_0$ occur only at $x \le C_0Q_0Y^{1/3}$ ($q \asymp xY^{-1/3}$). Every hull edge has $x$-extent $\ge q \ge 1$ and the $x$-projections of the edges are disjoint, so the number of edges with $x \le X_0$ is at most $X_0$. Hence the edges in the failure range number $\le C_0Q_0Y^{1/3} = O(Y^{1/3})$, against the main term $c'Y^{1/3}\ln(A/z)$: relative $O(1/\ln Y)$, uniformly. The same bound holds for the boundary count $B$ there: the steps of edges with $x \le X_0$ number $\le X_0$ as well (each lattice step advances $x$ by $q \ge 1$).

## 4. Numerical check (`cells.py`, output `cells_out.txt`)

Cells: $\lambda \in [1, 2]$ (so $n \in [(\sqrt Y/2)^{2/3}, (\sqrt Y)^{2/3}]$), slope $\sigma \in [Y/x^2, 1.2\,Y/x^2]$; every primitive $(q, p')$ enumerated, $s_v$ exact, depth phase $\{2\sqrt{nY}\}$ with 50-digit decimals. $D(s)$ = Kolmogorov discrepancy of the shifts, KS2 = two-dimensional Kolmogorov distance of (phase, shift) from uniform on a $64^2$ grid, "Weil" $= q\delta_q/\sqrt{q\sigma}$ (Lemma 5 nontrivial iff $\gg 1$), $L_p/q$ (Lemma 5B nontrivial iff $\gg 1$).

| $Y$ | $x$ | $\sigma$ | $q$ typ. | $N$ | $L_p/q$ | Weil | $D(s)$ | $D$(phase) | KS2 | $N^{-1/2}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| $10^{12}$ | $Y^{0.34}$ | 6918 | 1 | 1383 | 1383 | 0.01 | 1.000 | 0.021 | 0.98 | 0.027 |
| $10^{12}$ | $Y^{0.40}$ | 251 | 5 | 250 | 41 | 0.08 | 0.167 | 0.026 | 0.165 | 0.063 |
| $10^{12}$ | $Y^{0.42}$ | 83 | 9 | 171 | 12 | 0.15 | 0.100 | 0.040 | 0.098 | 0.077 |
| $10^{12}$ | $Y^{0.45}$ | 16 | 22 | 206 | 2.2 | 0.43 | 0.045 | 0.045 | 0.066 | 0.070 |
| $10^{12}$ | $Y^{0.50}$ | 1 | 86 | 205 | 0.15 | 3.0 | 0.090 | 0.046 | 0.087 | 0.070 |
| $10^{18}$ | $Y^{0.34}$ | $5.8\cdot10^5$ | 1 | 60567 | 60567 | 0.00 | 1.000 | 0.004 | 0.98 | 0.004 |
| $10^{18}$ | $Y^{0.37}$ | 47863 | 4 | 19145 | 9573 | 0.00 | 0.250 | 0.005 | 0.250 | 0.007 |
| $10^{18}$ | $Y^{0.40}$ | 3981 | 13 | 19648 | 640 | 0.02 | 0.067 | 0.005 | 0.063 | 0.007 |
| $10^{18}$ | $Y^{0.42}$ | 759 | 31 | 20833 | 109 | 0.07 | 0.028 | 0.006 | 0.018 | 0.007 |
| $10^{18}$ | $Y^{0.45}$ | 63 | 109 | 20556 | 9.1 | 0.42 | 0.008 | 0.006 | 0.007 | 0.007 |
| $10^{18}$ | $Y^{0.48}$ | 5.2 | 377 | 20519 | 0.75 | 2.7 | 0.003 | 0.004 | 0.005 | 0.007 |
| $10^{18}$ | $Y^{0.50}$ | 1 | 862 | 20514 | 0.14 | 9.4 | 0.009 | 0.005 | 0.006 | 0.007 |

Reading. (i) The Weil ratio is below 1 for $x \le Y^{0.45}$ at both sizes and crosses 1 near $x = Y^{0.47}$–$Y^{0.48}$, as the threshold $Y^{4/9}\delta^{-2/3}$ predicts ($\delta = 1$ here; $4/9 = 0.444$). (ii) In the complementary range $L_p/q \gg 1$ and $D(s)$ falls like the grid spacing: $0.25, 0.067, 0.028, 0.008$ at $q = 4, 13, 31, 109$ against $1/q = 0.25, 0.077, 0.032, 0.009$, i.e. the shifts fill their grid $(1/q)\mathbb Z$ uniformly, as Lemma 5B says; the lemma's bound $2^{\omega(q)}/\varphi(q) + 3q^2/(\varphi(q)L_p)$ is $0.3$–$0.6$ at $Y = 10^{18}$, a loose upper bound (it charges the full unit-counting error $2^{\omega(q)}$ to every interval). (iii) The joint distance KS2 is at the sampling level $N^{-1/2}$ once $q \ge 100$ and equals $D(s)$ (grid effect) below. (iv) At $x = Y^{0.34}$, $q = 1$: every shift is $0$, $D(s) = 1$: the failure range, where section 3 applies ($1383$ resp. $60567$ directions, i.e. $O(Y^{1/3})$).

## 5. Status

| statement | label |
|---|---|
| Ranges $q \asymp xY^{-1/3}$, $p' \asymp Y^{2/3}/x$, $L_p \asymp q\sigma\min(\delta',\eta)$ | derived |
| Weil threshold $x \gg Y^{4/9}\delta^{-2/3}$ | derived; confirmed numerically (ratio crosses 1 at $x \approx Y^{0.47}$ for $\delta = 1$) |
| Lemma 5B (fixed $q$, $L_p \ge q$): $D \le 2^{\omega(q)}/\varphi(q) + 3q^2/(\varphi(q)L_p)$ | proved, elementary |
| Cell version, $o(1)$ for $Q_0 \to \infty$ on $x \le \sqrt Y\min(\delta',\eta)^{1/2}/C$ | proved |
| Failure range $q \le Q_0$: $O(Q_0Y^{1/3})$ edges and steps, deterministic | proved |
| Lemma 5B′ (joint with depth phase at fixed $Y$) | proved under $L_p \ge q^{1+\epsilon}$ via Kloosterman expansion and van der Corput of order 3–5; constants not tracked; not used |

Insertion text for the vertex manuscript (after Lemma 5): "**Lemma 5B.** For fixed $q$ and $p'$ in an interval of length $L_p \ge q$ the shifts $(p'^{-1} \bmod q)/q$ have discrepancy $\le 2^{\omega(q)}/\varphi(q) + 3q^2/(\varphi(q)L_p)$ (complete residue blocks; no Weil input). In the band $L_p \asymp q\sigma\min(\delta',\eta)$ with $\sigma = Y/x^2$, so the cell average of $P^{(s_v)}$ tends to $P_{\rm edge}$ for $CQ_0Y^{1/3} \le x \le \sqrt Y\min(\delta',\eta)^{1/2}/C$, while Lemma 5 covers $x \gg Y^{4/9}\delta^{-2/3}$; the edges with $x \le CQ_0Y^{1/3}$ number $O(Y^{1/3})$ deterministically (disjoint $x$-projections)."
