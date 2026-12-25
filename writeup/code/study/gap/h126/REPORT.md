# Referee of h122 (Mix at a single $Y$; GAP section 156) — fork h126, loops 831–834

Files: `ref_edge.py` (+ `edge_1e6.out`, `edge_1e8.out`, `edge_1e9.out`), `ref_decomp.py` (+ `grid.out`, `ten_1e8.out`, `ref_mix_1e8.json`), `classsums_ref.out` (rerun of h122's `classsums.py` at $10^9$, $q \le 12$). All runs under `ulimit -v 1500000`, `timeout 600`, `nice`.

| item | verdict |
|---|---|
| 1. edge criterion in integers | **holds** (own code: 0 hull edges missed at $10^6$, $10^8$; 3 at $10^9$, all $\lambda > 30$; one spurious $E = 1$ at the band end $(1, z)$ each time) |
| 2. decomposition, $\mu_{\rm model}/$law $= 1.062$ | **holds**; the variance *shares* do not: ten samples, $P$ and Mix strongly anticorrelated (own ten $Y$: shares $2.60$, $2.31$, $2\,$cov $-3.91$) |
| 3. Lemma A1 (no Kloosterman sum) | **holds after fix**: the $m_0/(2p')$ term is not "absorbed in the weight", it is the phase $e(-k_2x_v)$ with derivative $\asymp q^3$ in $m$; harmless for $q \le Y^{1/9}$ |
| 4. Proposition A2 (class sums, exponent pairs) | **holds after fix**: threshold is $q < Y^{(1-k-l)/(3(2+2k-2l))}$, which is $Y^{1/18}$ only because $l - k = 1/2$ for the two pairs used; $(1/2, 1/2)$ gives no saving at all; sawtooth truncation loss $Y^{\varepsilon}$ not stated |
| 5. Theorem H-complement exponent | **fails as stated, holds in corrected form**: $\mathrm{Mix}_{q \le Q_0} \ll Y^{5/18+\varepsilon}Q_0$, so at $Q_0 = Y^{1/18-2\varepsilon}$ the bound is $Y^{1/3-\varepsilon}$, **not** $Y^{1/3-1/18+\varepsilon}$ |
| 6. "two thirds of the directions have $q > Y^{1/18}$" | **holds for candidate directions** (reproduced $0.826$, $0.740$), **not for hull edges** ($0.40$, $0.53$, $0.49$ at $10^6$–$10^9$); asymptotically $2/3$ for both; $q$ is the band position: $q \asymp xY^{-1/3}$ |

## 1. Edge criterion (own implementation, brute-force chord enumeration)

`ref_edge.py` lists, for every primitive $(q, p')$ with $x_v$ in the band and $\lambda_v \le 30$, the first line $p'x + qy = m_j$ ($m_j = \lfloor G\rfloor + 1 + j$) that carries a lattice point with $x \equiv m\bar p' \pmod q$ in the chord $p'x^2 - mx + qY_1 \le 0$, enumerating the $x$ of the chord one by one (no quadratic-formula shortcut), and compares $\{E_v = 1\}$ with the edge directions of the band hull (monotone chain, plain integers):

| $Y$ | $V$ | tested | $\lvert E = 1\rvert$ | hull not $E$ | $E$ not hull |
|---|---|---|---|---|---|
| $10^6$ | 165 | 863 | 166 | 0 | 1: $(1, 100)$, $\lambda = 2.0$ |
| $10^8$ | 998 | 5332 | 999 | 0 | 1: $(1, 464)$, $\lambda = 2.0$ |
| $10^9$ | 2460 | 12893 | 2458 | 3 (all $\lambda > 30$, outside the tested set) | 1 |

The spurious direction is always $(1, z)$: the vertical-ish line at the band's lower end, where the chord's second point lies at $x \le z$, outside the band (the criterion is applied to the full region, the hull to the band). So the criterion is exact up to that one end direction and the $\lambda > 30$ cutoff; h122's statement ("1 at $10^6$, 1–6 at $10^8$, 3–13 at $10^9$") is consistent (its $10^8$ values at other $Y$ include $\lambda > 30$ edges; on my ten $Y$ near $10^8$ hull-not-$E$ ran $0$–$4$). No repeated edge directions (as a convex chain requires).

## 2. Decomposition and the variance shares

`ref_decomp.py grid`: at $Y = 10^6 + 7$ the $\theta_0$ grid $512 \to 2048$ changes $\mu_{\rm model}$ by $< 0.005$, $P$ by $0.04$, Mix by $0.04$: the grid is adequate. The identity $\mu_{\rm model} + P + \mathrm{Mix} = V_{\rm model}$ holds to $10^{-12}$ (it is a tautology by construction, so $P$ is exactly the $\theta_0$-average part and Mix the remainder).

`ref_decomp.py ten`: ten $Y = 10^8 + 537 + 1237i$ (step $2.7\,Y^{1/3}$, beyond the correlation length): $\mu_{\rm model}/$law $= 1.062$ (reproduced). But sd$(V - \mu) = 15.0 = 0.69\,T$ while sd $P = 23.2$ and sd Mix $= 21.9$: on this sample the two parts are strongly anticorrelated (shares $P$ $2.60$, Mix $2.31$, $2\,$cov $-3.91$), against h122's $0.56$, $1.06$, $-0.69$ on its sample. **Fix for section 156:** drop "shares $P$ $0.56$–$0.64$, Mix $0.46$–$1.06$"; state instead "sd $P$ and sd Mix are both $\asymp T$ ($0.7$–$1.1\,T$), with a sample covariance of either sign and comparable size: ten samples do not determine the shares, and $P$ and Mix are not orthogonal at a single $Y$". The qualitative conclusion (both parts of order $T$, neither negligible) stands.

## 3. Lemma A1

Within the class $p' \equiv a$: $\bar p' = \bar a$, constant; $e(k_2\bar p'\lfloor G\rfloor/q)$ depends on $\lfloor G\rfloor$ only through $\lfloor G\rfloor \bmod q$ because $\bar a$ is an integer: exact. The sawtooth expansion of $e(\vartheta\lfloor f\rfloor) = e(\vartheta f)e(-\vartheta\{f\})$ is right. **Error in the text:** the comb offset is $\theta_0 = \{m_0\bar p'/q - m_0/(2p')\}$ and the second term is $m_0/(2p') = (G + \varphi')/(2p') = x_v + \varphi'/(2p')$ with $x_v = \sqrt{qY_1/p'}$ the tangent point. The factor $e(-k_2\varphi'/(2p'))$ is a smooth correction $1 + O(k_2/p')$; the factor $e(-k_2x_v)$ is an oscillating phase, not "a smooth function of $p'$ absorbed in the weight": in the index $m$ its derivative is $k_2q\,\partial_{p'}\sqrt{qY_1/p'} \asymp k_2\,q^{5/2}Y^{1/2}p'^{-3/2} \asymp k_2q^3$ (at $p' \asymp Y^{1/3}/q$). It adds to the class phase $cf(m)$, whose derivative is $\lambda_1 \asymp cq^2Y^{1/3}$; for $|c| \ge 1/q$ and $q \le Y^{1/9}$ the added term is $o(\lambda_1)$ and the class sum stays a van der Corput sum with the same $\lambda_1$ and $f''$. Fix the sentence accordingly. The "no Kloosterman sum" conclusion and the joint-discrepancy identity are right (the character sum over $\mu$ argument is exact).

## 4. Proposition A2

Rederived: $p' = a + qm$, $L \asymp n_{\max}/q^2$ terms; $f(m) = 2\sqrt{qY_1p'}$, $f'(m) = q\sqrt{qY_1/p'} \asymp q^2Y^{1/3}$ at $p' \asymp Y^{1/3}/q$ (so $\lambda_1 \asymp cq^2Y^{1/3}$: right), $f'' \asymp \lambda_1/L \asymp cq^4$: right. Exponent-pair convention: for $|f'| \asymp \lambda_1$ on a range of length $L$, $\sum e(f) \ll \lambda_1^kL^l$ (the classical form with $F = \lambda_1L$). Ratio to the trivial bound: $\lambda_1^kL^{l-1} = c^kq^{2k}Y^{k/3}(Y^{1/3}q^{-2})^{l-1} = c^kY^{(k+l-1)/3}q^{2+2k-2l}$: right. **Threshold:** a saving needs $Y^{(k+l-1)/3}q^{2+2k-2l} < 1$, i.e.
$$q < Y^{\frac{1-k-l}{3(2+2k-2l)}},$$
not $Y^{(1-k-l)/3}$ as the text says. The two coincide only when $2 + 2k - 2l = 1$, i.e. $l - k = 1/2$, which holds for $(1/6, 2/3)$ and for Bourgain's $(13/84, 55/84)$ ($l - k = 42/84$), so the quoted thresholds $Y^{1/18}$ and $Y^{0.0635}$ are right; the general formula is not. Check with $(1/2, 1/2)$: $k + l = 1$, no saving for any $q$ (the trivial pair), and the text's formula would wrongly give $q < Y^0 = 1$ as well, so no contradiction there, but $(k, l) = (0, 1)$ (trivial) gives exponent $\infty$ in neither formula; an asymmetric pair such as $(1/14, 11/14)$ ($l - k = 5/7$) gives $(1/7)/(3\cdot 4/7) = 1/12$ by the right formula and $1/21$ by the text's. Numerics: `classsums_ref.out` reproduces vdC$/$trivial $= 0.54, 0.69, 0.89, 1.08$ at $q = 2, 3, 4, 5$ and $\lambda_1 = 2.6\cdot10^4$–$2.5\cdot10^5$ for $q \le 12$ at $10^9$: consistent with $\lambda_1 \asymp cq^2Y^{1/3}$ ($c = \bar a$ here, $Y^{1/3} = 1000$).

**Sawtooth sum.** $|b_j| \asymp 1/(|j| + 1)$ and the bound per mode carries $c^k = (j + \vartheta + k_1)^k$; the sum over $|j| \le J$ gives $\sum_j |b_j|\,|j|^{k} \asymp J^k$, i.e. a loss $Y^{\varepsilon k}$ at $J = Y^\varepsilon$: not stated but harmless. The truncation error of the sawtooth series is not $O(1/J)$ per term uniformly (Gibbs at the integers); the standard repair is a Vaaler-type smoothing or Erdős–Turán, whose error term is again an exponential sum of the same shape with $c \in \mathbb Z$, bounded by the same exponent pair. Label: proved modulo the recalled exponent pairs and this standard step. The "B-process gains nothing" remark is right ($f'' \gg 1$).

## 5. Theorem H-complement: the exponent is wrong

Line 35 of the note is right: with $(1/6, 2/3)$, $2k - 2l = -1$ and
$$\mathrm{Mix}_{q \le Q_0} \ll Y^\varepsilon\sum_{q \le Q_0}\varphi(q)\,Y^{5/18}q^{-1} \ll Y^{5/18+\varepsilon}Q_0 .$$
Line 39 then states $|\mathrm{Mix}_{q \le Q_0}| \ll Y^{1/3-\delta}$ with $\delta = 1/18 - 3\varepsilon$ at $Q_0 = Y^{1/18-2\varepsilon}$. That does not follow: $Y^{5/18+\varepsilon}\cdot Y^{1/18-2\varepsilon} = Y^{1/3-\varepsilon}$. The saving $Y^{-1/18}$ is available only for bounded $q$ (per class the relative saving is $Y^{-1/18}q$, and the directions with $q \le Q_0$ number $\asymp Y^{1/3}\ln Q_0$). **Correct statement:** for every integer $Y$ and $1 \le Q_0 \le Y^{1/6}$,
$$\mathrm{Mix}_{q \le Q_0}(Y) \ll Y^{5/18+\varepsilon}Q_0,\qquad\text{against the trivial } \asymp Y^{1/3}\ln Q_0 \text{ (edges) or } Y^{1/3}\ln Q_0\cdot\Lambda\text{-factor (candidates)},$$
so the mixed part of the directions with $q \le Q_0$ is $o(Y^{1/3})$ exactly when $Q_0 \le Y^{1/18-\varepsilon}$, and the power saving at $Q_0 = Y^\eta$ is $Y^{-(1/18-\eta)}$. GAP section 156's "$\mathrm{Mix}_{q \le Y^{1/18-\varepsilon}} \ll Y^{1/3-1/18+\varepsilon}$" must be replaced by this. The qualitative conclusions of the note (no $o(\mu)$ bound on Mix for every $Y$; the obstruction is $\mathcal K_q$ for $q > Y^{1/18}$) are unchanged; the $(k_1, k_2)$ summation uses only $|c_{k_1,k_2}| \ll$ summable decay with a Vaaler cut at $Y^\varepsilon$, which costs another $Y^\varepsilon$: fine. Label: derived, with the exponent corrected; unrefereed beyond this report.

## 6. Which directions have $q > Y^{1/18}$

Candidate directions ($\lambda \le 30$): $0.769$, $0.826$, $0.740$ at $10^6$, $10^8$, $10^9$ (h122: $0.83$, $0.74$ at $10^8$, $10^9$: reproduced). Hull **edges**: $0.400$, $0.526$, $0.487$. The two differ because $q$ encodes the band position: at the tangent point $p'/q = Y_1/x_v^2$ and $n = qp' \asymp Y^{1/3}$ for an edge, so $q \asymp x_vY^{-1/3}$; the edges with $q \le Q_0$ are the edges of the band segment $x \le Q_0Y^{1/3}$, a fraction $\ln Q_0/\ln(A/z) \to (1/18)/(1/6) = 1/3$ of all edges (uniform in $\ln x$), with the discreteness of $q \in \{1, 2, 3\}$ at these scales explaining $0.40$–$0.53$ instead of $0.67$. So "two thirds" is right asymptotically for edges and candidates alike, but the better description of the H-complement is geometric: **the mixed fluctuation is deterministically $\ll Y^{5/18+\varepsilon}Q_0$ on the band segment $z < x \le Q_0Y^{1/3}$, and only trivially bounded on $x > Y^{7/18}$.** Suggest adding this sentence to section 156 and to the locator note's open-list paragraph.

## Summary of fixes for GAP 156 / LOCATOR open list / WINDOW_PARITY
1. Replace "$\mathrm{Mix}_{q \le Y^{1/18-\varepsilon}} \ll Y^{1/3-1/18+\varepsilon}$" by "$\mathrm{Mix}_{q \le Q_0} \ll Y^{5/18+\varepsilon}Q_0$ for every $Y$, $o(Y^{1/3})$ iff $Q_0 \le Y^{1/18-\varepsilon}$" (item 5).
2. Threshold formula $q < Y^{(1-k-l)/(3(2+2k-2l))}$ (item 4).
3. "$m_0/(2p')$ absorbed in the weight" $\to$ the phase $e(-k_2x_v)$, derivative $\asymp k_2q^3$, lower order for $q \le Y^{1/9}$ (item 3).
4. Drop the variance shares; keep "both parts $\asymp T$" (item 2).
5. "two thirds of the directions" $\to$ "the band above $x \asymp Y^{7/18}$ (two thirds of the edges asymptotically; $0.40$–$0.53$ at $10^6$–$10^9$)" (item 6).
