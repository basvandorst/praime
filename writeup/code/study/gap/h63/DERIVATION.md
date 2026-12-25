# gapH63: Lemma SC$^{\ast}$ (pure-norm cells of the every-prime theorem): the Cauchy–Schwarz route is circular; the exact reduction; the $s$-part is 0.6 % of the mass (loops 528–533, fork)

Setting (h61 §1): $\mathcal S(h) = \sum_{n \asymp N} a_n\overline{a_{n+h}}\,e(f_h(n))\,w(n/N)$, $f_h(n) = g(n) - g(n+h)$, $g(n) = 2k_1R\sqrt n$, $R = \sqrt Y \asymp N^{3/2}$, $N \asymp Y^{1/3}$, $L = \sqrt N/(k_1H)$; the pure-norm half of (V$'_{\rm hyp}$) is $\sum_{h \le L}|\mathcal S(h)| \ll L^{1-\delta}N$, equivalently $\sum_c|A_c|^2 \ll L^{1-\delta}\sum|a_n|^2$ for the smooth cells. Lemma A (h61, proved) handles the smooth main term; Lemma SC$^{\ast}$ is the fluctuating part.

## 1. The route of the brief is circular (refuted)

The brief proposed: approximate $f_h(n) \approx -\beta(n)h + \gamma(n)h^2$ with $\beta(n) = k_1R/\sqrt n$, $\gamma(n) = k_1R/(4n^{3/2}) \asymp 1$; write $\sum_h W(h/L)\mathcal S(h) = \sum_n a_n\overline{T_n}$ with $T_n = \sum_h W(h/L)a_{n+h}e(f_h(n))$; Cauchy–Schwarz over $n$; and bound $\sum_n|T_n|^2 = \sum_{h,h'}W W\sum_n a_{n+h}\overline{a_{n+h'}}\,e(f_{h'}(n) - f_h(n))$ by the classical binary additive divisor problem, claiming that "the $n$-phase cancels since $\beta$ does not depend on $n$".

**That claim is false.** $\beta(n) = k_1R/\sqrt n$ changes by $2\gamma(n) \asymp 1$ per unit step of $n$, so $e(\beta(n)g)$ with $g = h - h'$ makes $\asymp Ng$ full turns over the dyadic range (measured: $1190$ turns for $g = 1$ at $Y_0 = 10^9$). Exactly: $f_{h'}(n) - f_h(n) = g(n + h) - g(n + h') = f_{h'-h}(n + h)$, so
$$\sum_n |T_n|^2 \;=\; \sum_g (W \ast W)(g)\,\mathcal S(g) \qquad\text{(exact identity; verified numerically to } 10^{-4}\text{)},$$
which is the smooth-cell sum $\sum_c|A_c|^2$ itself with a wider cell weight. Cauchy–Schwarz on a positive-definite quadratic form returns the form. The "$\delta = 1/2$" of the brief does not exist; the step "mean square of short twisted divisor sums $= \sum_{h,h'}e(\beta(h - h'))\cdot$[binary divisor asymptotic]" is only valid for $\beta$ constant in $n$, which would require $g'' = 0$, the opposite of the critical scale $g'' \asymp 1$. Label: **refuted**.

## 2. The exact reduction (derived)

Let $f_h'(n) = 2\gamma(n)h$ sweep an interval of length $\asymp h$ as $n$ runs over $[N, 2N]$; it crosses $\asymp h$ integers $m_j$ at points $n_j$ ($f_h'(n_j) = m_j$), spaced $\asymp N/h$ apart. On integers, $e(f_h(n)) = e(F_j(n))$ with $F_j = f_h - m_jn$, $F_j' = f_h' - m_j =: \rho_j(n)$, $|\rho_j| \le 1/2$ on the block $I_j$ around $n_j$ of length $\asymp N/h$, and $F_j'' = f_h'' \asymp h/N$.

Partition each block into sub-blocks $J$ of length $M \le c\,(N/h)^{1/2}$ (so that $F_j''M^2 \ll 1$): on $J$, $F_j(n) = F_j(n_J) + \rho_J(n - n_J) + O(1)$ with $\rho_J = F_j'(n_J)$, and the $O(1)$ quadratic remainder is a smooth factor removable by partial summation at cost $O(1)$. Hence
$$\mathcal S(h) \;=\; \sum_{J}\, e(F_J)\,\sum_{n \in J} r_h(n)\,e(\rho_J\,n)\,(1 + O(M^2h/N)) \;+\; (\text{Lemma A part}),$$
and **Lemma SC$^{\ast}$ is equivalent to**: for sub-blocks $J \subset [N, 2N]$ of length $M \asymp (N/h)^{1/2}$ and real $\rho$,
$$\sum_{n \in J} r_h(n)\,e(\rho n) \;\ll\; M^{1-\delta_1} \quad\text{on average over the } \asymp N/M \text{ sub-blocks } J \text{ and over } h \le L. \tag{SC$^{\ast\ast}$}$$
(Trivially $\ll M N^{\varepsilon}$; summing the trivial bound over the $N/M$ sub-blocks gives $N^{1+\varepsilon}$, the trivial bound for $\mathcal S(h)$; a saving $M^{-\delta_1}$ per sub-block gives $|\mathcal S(h)| \ll N^{1-\delta_1/2 + \varepsilon}(h)^{\delta_1/2}$, enough for (2) with $\delta = \delta_1/2 - \varepsilon$ when $L \le N^{1/2}$.) The sub-block length $M \asymp (N/h)^{1/2} \in [N^{1/4}, N^{1/2}]$ is the stationary width; for $h \ge N^{\varepsilon}$ it lies **below** $N^{1/2}$. (SC$^{\ast\ast}$) is the **binary additive divisor problem in short intervals of length $M \le N^{1/2 - \varepsilon}$ with a linear additive twist**, for the band-restricted divisor function. What is known about untwisted short intervals (recalled, medium confidence): the spectral method gives asymptotics for $\sum_{x < n \le x + y}d(n)d(n + h)$ when $y \ge x^{1/2 + \varepsilon}$ (Jutila 1996; the error is $\ll x^{1/2 + \varepsilon}$-type and does not improve for shorter $y$), nothing for $y \le x^{1/2 - \varepsilon}$ with power saving uniform in $h$. The twist $e(\rho n)$ with $\rho$ up to $1/2$ is a second obstacle (DFI's oscillation parameter would be $P \asymp \rho M$, far beyond $P \ll M^{1/5}$ unless $\rho \le M^{-4/5}$). So (SC$^{\ast\ast}$) sits one step beyond the short-interval binary divisor problem, and the "average over $J$" is the only slack: it is a mean-value statement over $N/M$ short intervals, not a pointwise one. Status: **open, sharply posed**.

Two remarks. (a) Per-direction pointwise form: opening $a'(n) = \sum_{qp' = n}$ in $S(\theta) = \sum a'(n)e(g(n) + \theta n)$ gives $S(\theta) = \sum_{q \asymp N^{1/2}}\sum_{p' \asymp N^{1/2}}e(2k_1R\sqrt q\,\sqrt{p'} + \theta qp')$; each inner sum has phase second derivative $\asymp N \gg 1$ and length $N^{1/2}$; square-root cancellation in each ($\ll N^{1/4}$) would give $|S(\theta)| \ll N^{3/4}$, exactly the pointwise target of h61 §3. No method bounds a sum of $P$ terms with $f'' \gg 1$ below $P$. (b) The Voronoi dual of $S(\theta)$ has length $N^{3/2}$ (the brief's route 1): recorded, useless.

## 3. The $s$-dependent part: exact open statement, and its size

$a_n = \bar a_n + \tilde a_n$, $\bar a_n = \bar c(\lambda_n)a'(n)$, $\tilde a_n = \sum_{qp' = n}\tilde c(\lambda_n, s_{q,p'})$, $s = \overline{p'}/q$, $\int_0^1\tilde c\,ds = 0$. The $\tilde a$-contribution to $\sum_c|A_c|^2$ is
$$\sum_h (W \ast W)(h)\sum_{(q_1,p_1),(q_2,p_2):\ q_2p_2 - q_1p_1 = h}\tilde c(\lambda, \overline{p_1}/q_1)\,\overline{\tilde c(\lambda, \overline{p_2}/q_2)}\;e\bigl(g(q_1p_1) - g(q_2p_2)\bigr),$$
a four-variable sum over pairs of points of the quadric $q_2p_2 - q_1p_1 = h$ with Kloosterman-fraction weights (Fourier expansion in $s$: $e(m\overline{p_1}/q_1 - m'\overline{p_2}/q_2)$) and the analytic phase of §2. Trivial size $\asymp L\sum|\tilde a_n|^2$; needed $\ll L^{1-\delta}\sum|\tilde a_n|^2$ (or $\ll L^{1-\delta}\sum|a_n|^2$, see below). For fixed $(q_1, q_2)$ the quadric is a progression in $p_1$ of length $N/(q_1q_2')$ modulo $q_1$, and Weil's bound for the incomplete Kloosterman sum saves only when $q_1^{3/2}q_2' \le N^{1 - \varepsilon}$ (h61 §4); for $q_1, q_2 \asymp N^{1/2}$, a positive proportion, there is no free variable left and the sum is a Bombieri–Iwaniec-type coincidence sum. **Open.**

**Its size (computed, new).** With the exact union-of-arcs $P(\text{edge}\mid\lambda, \varphi, s)$ (h42), $c(\lambda, s; 1) = \int e(-\varphi)P\,d\varphi$ on a $60 \times 256$ grid in $(\lambda, s)$ ($\varphi$: 32 nodes, $\theta$: 2048; checks: $|\bar c| = 0.119, 0.198, 0.190, 0.122, 0.047$ at $\lambda = 0.5, 1, 2, 3, 5$ as in h53; $P_{\rm edge} = 1 - \lambda/4$ reproduced to $10^{-3}$):
$$\frac{\sum_n|\tilde a_n|^2}{\sum_n|a_n|^2} = 0.0064 \ (Y_0 = 10^9),\quad 0.0059\ (4\cdot10^9).$$
The $k_1 = 1$ Fourier coefficient of the edge indicator depends only weakly on the shift $s$: the $s$-dependent part carries $0.6$ % of the $\ell^2$ mass. Consequence (proved, trivial bound): $\sum_c|A_c|^2 \le (1 + \eta)\sum_c|\bar A_c|^2 + (1 + 1/\eta)\,L\sum|\tilde a_n|^2$, so for $L \le 0.006^{-1}\cdot L^{1-\delta}$, i.e. in the range $L^{\delta} \le 160$, the $s$-part is covered by the trivial bound once the $\bar c$-part is proved. Asymptotically it is not; but any proof of the $\bar c$-part (Lemma SC$^{\ast}$ for the weights $a'(n)$, a pure divisor-function statement) settles (V$'$) up to a factor $1 + O(L^{\delta}\cdot 0.006)$ with no arithmetic of the roots involved.

## 4. Numerics (`meansq.py`; $k_1 = 1$, band $p'/q \in [1, Y_0^{0.18})$, $\lambda \in [0.3, 6]$, triangle cell weight $W$, $K_0 = \sum W^2 \approx 2L/3$)

ratio $= \sum_n|T_n|^2/(K_0\sum|b_n|^2)$: $1$ = square-root cancellation, trivial $= (\sum W)^2/K_0 \approx 1.5L$. $T_n = \sum_{|h| < L}W(h/L)\,a_{n+h}e(g(n + h))$.

| $Y_0$ | $N$ ($n$-range) | $L$ | weights | ratio | trivial | identity $\sum_n\lvert T_n\rvert^2 = \sum_g K\mathcal S$ (rel. err.) | mean $\lvert\mathcal S(h)\rvert/(\sqrt N\,\overline{\lvert a\rvert^2})$ |
|---|---|---|---|---|---|---|---|
| $10^9$ | 1799 (282–2082) | 12 | plain $a'$ | 0.874 | 17.9 | $2\cdot10^{-4}$ | 0.73 |
| | | | proxy $\bar c\,a'$ | 0.965 | | $<10^{-4}$ | 0.88 |
| | | | full $a_n$ | 0.968 | | $10^{-4}$ | 0.87 |
| | | | remainder $\tilde a_n$ | 1.080 | | $5\cdot10^{-3}$ | 1.23 |
| $10^9$ | 1799 | 40 | plain / proxy / full / remainder | 0.884 / 0.966 / 0.977 / 1.109 | 60.0 | $\le 3\cdot10^{-3}$ | 0.92 / 1.02 / 1.02 / 1.10 |
| $4\cdot10^9$ | 2854 | 14 | plain / proxy / full / remainder | 0.826 / 0.882 / 0.878 / 1.147 | 20.9 | $\le 1.3\cdot10^{-3}$ | 0.91 / 1.06 / 1.06 / 1.10 |

Reading: (i) the identity of §1 holds to the numerical precision of the truncation at the range ends, which is the circularity; (ii) every weight class, including the full $s$-dependent weights and the $s$-remainder alone, shows square-root cancellation (ratio $0.83$–$1.15$ against trivial $18$–$60$); (iii) the plain weights are at $0.83$–$0.88$, slightly below $1$, the Lemma-A regime; (iv) $|\mathcal S(h)| \approx \sqrt N\cdot\overline{|a|^2}$ for every $h$: the data satisfy (2) with $\delta \to 1$, as h61 found for the proxy.

## Status

| item | label |
|---|---|
| brief's Cauchy–Schwarz + binary divisor route ($\delta = 1/2$) | **refuted**: $\beta(n)$ varies by $\asymp 1$ per step; $\sum_n|T_n|^2 = \sum_g(W \ast W)(g)\mathcal S(g)$ exactly |
| reduction of Lemma SC$^{\ast}$ to (SC$^{\ast\ast}$): short intervals of length $M \asymp (N/h)^{1/2}$ with linear twist, averaged over the $N/M$ intervals | derived |
| (SC$^{\ast\ast}$) | open; one step beyond the short-interval binary divisor problem ($y \ge x^{1/2 + \varepsilon}$ known, recalled medium) |
| per-$q$ pointwise form: square-root cancellation in $f'' \gg 1$ inner sums $\Rightarrow N^{3/4}$ | derived; no method |
| $s$-dependent part: four-variable quadric sum with Kloosterman fractions | open, stated exactly |
| $s$-dependent mass fraction $0.6$ % of $\sum|a_n|^2$ | computed (exact $c(\lambda, s; 1)$ table) |
| pure-norm half of (V$'_{\rm hyp}$) | not proved; equivalent to (SC$^{\ast\ast}$) for the band-restricted divisor function plus the $s$-part (0.6 % of the mass) |
| square-root cancellation for plain, proxy, full and remainder weights | computed |
