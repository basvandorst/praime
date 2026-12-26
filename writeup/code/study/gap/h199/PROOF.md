# h199: the exceptional set of the one-interval formula is a divisor set (Lemma E1; proved)

Loops 1225–1232, 26 Dec 2026. Files: `PREDICTION.txt`, `REGISTERED.sha256` (10:23:49 UTC, before any run), `excset.py`, `excset_small.json`, `excset_1000000000000.json`, `excset_195955200000.json`, `small.log`, `big1.log`, `big2.log`.

Closes gap A1 of the paper referee (GAP_25DEC.md section 238): Theorem K on the whole Farey range $\eta < 1/27$ and Theorem R on every block no longer need the divisor-tie statement of section 228 as an unproved input. The exceptional set is bounded by $2.4\,XY^{-1/3}\,(d(Y-1) + d(Y) + d(Y+1))$ per block, which is $O(Y^{\eta + \varepsilon})$, below the block mean $0.48\,Y^{1/3}$ by $Y^{-(1/3 - \eta) + \varepsilon}$, hence below every error term of Theorems K, R and S for all $\eta \le 1/6$.

## 1. Setting (from THEOREM_K_26DEC.md, Sections 1–4)

$Y$ integer, $x$ in a block $[X, 2X]$ inside the band, $n = \lfloor Y/x\rfloor$, $\alpha = \{Y/x\}$, $\beta = Y/x^2 = B + \beta'$, $\gamma = Y/x^3$. Exact heights $H_k = \lfloor Y/(x + k)\rfloor + 1$. Model heights: $n - kB + \lfloor u_k\rfloor$ with $u_k = \alpha - k\beta' + k^2\gamma$. The one-interval formula $\Phi(\alpha, \beta'; \gamma) = \mathbf 1[\alpha \ge 1 - m_W(\beta')]$, $m_W = \min_{1 \le k \le W}(k^2\gamma + \|k\beta'\|)$, is the strict-vertex indicator at $0$ of the model heights over $|k| \le W$ (Theorem 1 of the manuscript, valid for every window $W \ge 1$). Lemma D: every minimiser has $k \le K_0 = (3/2)^{1/3}\gamma^{-1/3} = 1.1447\gamma^{-1/3}$ and $m_W \le (3/2)^{2/3}\gamma^{1/3} = 1.3104\gamma^{1/3}$; so $\Phi$ does not depend on $W$ once $W \ge K_0$. Lemma A: $L_x$ (true strict-vertex status of $b^+(x)$ on the global lower hull) equals the strict-vertex status over the window $|k| \le R_{\rm loc} = 2.1x^{3/2}/\sqrt Y + 1$ with exact heights.

**Exact Taylor remainder (proved, one line).** With $t = k/x$, $1/(1 + t) = 1 - t + t^2 - t^3/(1 + t)$, so
$$\frac{Y}{x + k} = n + \alpha - kB - k\beta' + k^2\gamma + \rho_k,\qquad \rho_k = -\frac{k^3\gamma}{x + k}\quad\text{exactly}.$$
Hence $H_k = n - kB + \hat h_k$ with $\hat h_k = \lfloor u_k + \rho_k\rfloor$. For $k > 0$: $\rho_k < 0$; for $k < 0$: $\rho_k > 0$. For $|k| \le K$ and $|k| < x$: $|\rho_k| \le K^3\gamma/(x - K)$.

**Flip equivalence (proved).** Say offset $k$ *flips* if $\hat h_k \ne \lfloor u_k\rfloor$. Since $u_k + \rho_k = Y/(x + k) - (n - kB)$ and $n - kB \in \mathbb Z$, $\{u_k + \rho_k\} = \{Y/(x + k)\} = (Y \bmod (x + k))/(x + k)$.
- $k > 0$ ($\rho_k < 0$): flip iff $\{u_k\} < |\rho_k|$ iff $\{Y/(x + k)\} \ge 1 - |\rho_k|$ iff $Y \bmod (x + k) \ge (x + k) - k^3\gamma$. If $k^3\gamma < 2$ this says $Y \bmod (x + k) = x + k - 1$, i.e. $(x + k) \mid (Y + 1)$.
- $k = -j < 0$ ($\rho_{-j} = j^3\gamma/(x - j) > 0$): flip iff $\{u_{-j}\} \ge 1 - \rho_{-j}$ iff $\{Y/(x - j)\} < \rho_{-j}$ iff $Y \bmod (x - j) < j^3\gamma$. If $j^3\gamma < 2$ this says $Y \bmod (x - j) \in \{0, 1\}$, i.e. $(x - j) \mid Y$ or $(x - j) \mid (Y - 1)$.

## 2. Lemma E1 (proved)

**Lemma E1.** Let $K_1 = K_1(x) = 1.2006\,\gamma_x^{-1/3}$ and suppose $R_{\rm loc}(x) \le x/10$ (true throughout the band for $Y \ge 10^4$: $R_{\rm loc} \le 2.1\sqrt{x/Y}\,x + 1 \le 2.1Y^{-1/4}x + 1$) and that $[x - R_{\rm loc}, x + R_{\rm loc}]$ lies inside the band. If $L_x(Y) \ne \Phi(\alpha_x, \beta'_x; \gamma_x)$, then there is an integer $k$ with $1 \le k \le K_1$ such that
$$(x - k) \mid Y\quad\text{or}\quad (x - k) \mid (Y - 1)\quad\text{or}\quad (x + k) \mid (Y + 1).$$
Consequently, for every block $[X, 2X]$ in the band,
$$|E_X(Y)| \;\le\; K_1(2X)\,\bigl(d(Y - 1) + d(Y) + d(Y + 1)\bigr) \;=\; 2.4012\,XY^{-1/3}\bigl(d(Y - 1) + d(Y) + d(Y + 1)\bigr),$$
and over the whole band $z < x \le \sqrt Y$: $|E(Y)| \le 2.41\,Y^{1/6}\,(d(Y - 1) + d(Y) + d(Y + 1))$.

Note $K_1^3\gamma = 1.2006^3 = 1.7306 < 2$, so for $1 \le |k| \le K_1$ the flip equivalence holds in its divisor form, and $K_0 < K_1$.

*Proof.* Write $w_k = \{k\beta'\}$, $n_k = \lfloor k\beta'\rfloor$, so for $k \ge 1$: $\hat h_k = \hat G_k - n_k$, $\hat h_{-k} = \hat F_k + n_k$ with
$$\hat G_k = \lfloor \alpha + k^2\gamma - w_k + \rho_k\rfloor,\qquad \hat F_k = \lfloor \alpha + k^2\gamma + w_k + \rho_{-k}\rfloor,$$
and $G_k, F_k$ the same without $\rho$. The true status is: $0$ is a strict vertex iff $k\hat h_{-j} + j\hat h_k \ge 1$ for all $1 \le j, k \le R_{\rm loc}$ (chord test; Lemma A). Assume no offset $k$ with $1 \le |k| \le K_1$ flips. We show $L_x = \Phi$.

*(a) $\Phi = 0 \Rightarrow L_x = 0$.* $\Phi = 0$ means $\alpha < 1 - m_W$, so for a minimiser $k_0$ (which has $k_0 \le K_0 < K_1$ by Lemma D), $t := \alpha + k_0^2\gamma < 1 - \|k_0\beta'\|$. Then $G_{k_0} + F_{k_0} = \lfloor t - w\rfloor + \lfloor t + w\rfloor \le 0$ with $w = w_{k_0}$ (manuscript, proof of Theorem 1, necessity: the sum is $\ge 1$ iff $t \ge 1 - \|k_0\beta'\|$). Since $k_0$ does not flip in either direction, $\hat G_{k_0} = G_{k_0}$ and $\hat F_{k_0} = F_{k_0}$, so $\hat h_{k_0} + \hat h_{-k_0} = \hat G_{k_0} + \hat F_{k_0} \le 0$: the pair $(k_0, k_0)$ fails the chord test, and $0$ is not a strict vertex of the exact local hull. By Lemma A, $L_x = 0$.

*(b) $\Phi = 1 \Rightarrow L_x = 1$.* $\Phi = 1$ means $\alpha \ge 1 - m_W \ge 1 - k^2\gamma - \|k\beta'\|$ for every $1 \le k \le W$, and $\alpha \ge 1 - 1.3104\gamma^{1/3}$ by Lemma D. We claim $\hat F_j \ge 1$ and $\hat G_k \ge 0$ for all $1 \le j, k \le R_{\rm loc}$.

- $\hat F_j \ge 1$: the manuscript's sufficiency step gives $F_j \ge 1$ for every $j \le W$ (both cases $w_j \le 1/2$, $w_j > 1/2$), and $\rho_{-j} > 0$ can only raise a floor, so $\hat F_j \ge F_j \ge 1$. ($R_{\rm loc} \le W$.)
- $\hat G_k \ge 0$ for $k \le K_1$: $G_k \ge 0$ by the same sufficiency step, and $k$ does not flip, so $\hat G_k = G_k \ge 0$.
- $\hat G_k \ge 0$ for $K_1 < k \le R_{\rm loc}$, with no floor information: we need $\alpha + k^2\gamma - w_k - k^3\gamma/(x + k) \ge 0$. Since $w_k < 1$ and $k \le R_{\rm loc} \le x/10$ gives $k/(x + k) \le 1/11$, it suffices that $\alpha \ge 1 - k^2\gamma(1 - 1/11) = 1 - (10/11)k^2\gamma$. As $\alpha \ge 1 - 1.3104\gamma^{1/3}$, it suffices that $(10/11)k^2\gamma \ge 1.3104\gamma^{1/3}$, i.e. $k \ge (1.44144)^{1/2}\gamma^{-1/3} = 1.20060\,\gamma^{-1/3} = K_1$. $\checkmark$

Now for every $1 \le j, k \le R_{\rm loc}$, exactly as in the manuscript,
$$k\hat h_{-j} + j\hat h_k = k\hat F_j + j\hat G_k + (kn_j - jn_k) = k\hat F_j + j\hat G_k + jw_k - kw_j \ge k(1 - w_j) + jw_k > 0,$$
an integer $> 0$ is $\ge 1$, so $0$ is a strict vertex of the exact local hull, and $L_x = 1$ by Lemma A.

*(c) Counting.* A mismatch forces a flip at some $1 \le |k| \le K_1(x)$, hence one of the three divisibilities. For each divisor $m$ of $Y$ or $Y - 1$ in $[X - K_1(2X), 2X]$ the possible $x = m + k$ are at most $K_1(2X)$ in number (since $K_1(x) \le K_1(2X)$ on the block), and likewise $x = m - k$ for divisors $m$ of $Y + 1$ in $[X, 2X + K_1(2X)]$. With $K_1(2X) = 1.2006\,(Y/(8X^3))^{-1/3} = 2.4012\,XY^{-1/3}$ the block bound follows; summing $X$ over the dyadic blocks of the band gives $\sum X \le \sqrt Y$ and the band bound. $\square$

*Remarks.* (i) The proof uses only Lemma A, Theorem 1 and Lemma D of the manuscript (all proved and refereed) and the exact remainder $\rho_k$: nothing recalled, no exponent pair. (ii) It replaces the paragraph "Exceptional set" of THEOREM_K Section 3 entirely; the discrepancy term $WNY^{-\delta(\eta)}$ and the term $X^3/Y$ are no longer needed. (iii) Relative to the block mean $c'Y^{1/3}\ln 2 = 0.48\,Y^{1/3}$ the bound is $5\,Y^{\eta - 1/3}(d(Y-1) + d(Y) + d(Y+1)) \ll Y^{-(1/3 - \eta) + \varepsilon}$, and $1/3 - \eta \ge 1/6$ on the band; this is below the Farey saving $Y^{-\delta'}$ ($\delta' \le 1/45$), below Theorem R's $Y^{-\min(0.0184, \eta/4)}$ and below Theorem S's error at every $\eta \le 1/6$. (iv) The data (Section 3) show the true size is far smaller: the mismatches sit exactly at $x = m + k^{\ast}$ with $m \mid Y$ and $k^{\ast}$ the deciding offset, one per divisor and side at most, as section 228 found; Lemma E1 does not need this. (v) Band ends: Lemma A needs the window inside the band; for $x$ within $R_{\rm loc}$ of $z$ or $A$ the band hull and the global hull may differ (section 228 measured exactly one vertex at the top end); this is a separate $O(1)$-per-end effect of the hull definition, not of the parametrisation, and is outside this lemma.

## 3. Registered check (all three predictions held)

`excset.py`: true status from the strict lower hull of $b^+(x)$ over the band extended by $3R$ on both sides (exact integers, monotone chain, $\le 0$ pops); $\Phi$ in floating point with the per-$x$ Lemma D window, every mismatch and every near-tie ($|\alpha - a| < 10^{-7}$) recomputed in exact rationals; each confirmed mismatch tested for the three divisibilities with $k \le K_1(x)$.

| $Y$ | $d(Y-1), d(Y), d(Y+1)$ | block $\eta$ | $X$ | $V_{\rm true}$ | $\sum\Phi$ | mismatches | explained | bound of Lemma E1 | divisors near block |
|---|---|---|---|---|---|---|---|---|---|
| $10^9$ | 4, 100, 8 | 0.02 / 0.03 / 0.06 / top | 1513 / 1862 / 3467 / 15811 | 507 / 490 / 471 / 466 | 505 / 488 / 470 / 464 | 2 / 2 / 1 / 2 | all | 552 / 679 / 1265 / 5768 | 7 / 7 / 4 / 5 |
| $10^9 + 7$ | 48, 2, 64 | same | same | 508 / 490 / 472 / 466 | same | 0 / 0 / 0 / 0 | – | 545 / 670 / 1248 / 5692 | 7 / 8 / 8 / 6 |
| $1\,008\,000\,000$ | 8, 350, 4 | same | 1517 / 1867 / 3478 / 15874 | 504 / 489 / 473 / 472 | 494 / 476 / 458 / 461 | 10 / 13 / 15 / 11 | all | 1721 / 2118 / 3946 / 18010 | 24 / 25 / 26 / 28 |
| $3\,265\,920\,000$ | 24, 770, 8 | same | 2299 / 2862 / 5523 / 28574 | 771 / 737 / 707 / 695 | 754 / 716 / 688 / 668 | 17 / 21 / 19 / 27 | all | 2901 / 3611 / 6969 / 36053 | 41 / 44 / 46 / 50 |
| $10^{12}$ | 8, 169, 12 | same | 17378 / 22908 / 52480 / 500000 | 4878 / 4783 / 4742 / 4762 | 4877 / 4783 / 4739 / 4761 | 1 / 0 / 3 / 1 | all | 1806 / 2381 / 5454 / 51960 | 16 / 18 / 15 / 17 |
| $195\,955\,200\,000$ | 16, 1248, 8 | same | 9770 / 12671 / 27642 / 221334 | 2940 / 2870 / 2801 / 2806 | 2908 / 2840 / 2768 / 2770 | 32 / 30 / 33 / 36 | all | 5135 / 6660 / 14528 / 116331 | 57 / 58 / 66 / 70 |
| $195\,955\,200\,001$ | 1248, 8, 32 | same | same | 2940 / 2870 / 2800 / 2806 | 2940 / 2870 / 2799 / 2806 | 0 / 0 / 1 / 0 | all | 5167 / 6702 / 14620 / 117062 | 57 / 58 / 67 / 70 |

Totals over the $28$ blocks: $277$ mismatches, $277$ explained (P1 holds); every one is $\Phi = 0$, $L_x = 1$, at $k$ equal to the deciding offset $k^{\ast}$, with $(x - k^{\ast}) \mid Y$ in $276$ cases and $(x - k^{\ast}) \mid (Y - 1)$ in $1$ case (the $\eta = 0.06$ block of $195\,955\,200\,001$); no case of $(x + k) \mid (Y + 1)$; $\max|\alpha - a| = 5\cdot10^{-4}$ (the ties). P2 (bound of Lemma E1) holds with room $10^2$–$10^5$. P3 (mismatches $\le$ divisors of $Y - 1, Y, Y + 1$ within $K_1$ of the block) holds in every block. The $Y - 1$-composite case shows that divisors of $Y \pm 1$ rarely produce a mismatch: the flip at a divisor of $Y - 1$ needs $Y \bmod (x - k) = 1 < k^3\gamma$, and then still a tie; the lemma counts them anyway.

## 4. Text for the manuscripts (paste-ready)

**THEOREM_K_26DEC.md, Section 3, replace the paragraph beginning "*Exceptional set.*" through "Label: proved modulo the pair." by:**

*Exceptional set (Lemma E1, [h199](../gap/h199/PROOF.md); proved).* The remainder after the quadratic term is exactly $\rho_k = -k^3\gamma/(x + k)$. Let $K_1 = 1.2006\,\gamma_x^{-1/3}$, so $K_1^3\gamma < 2$ and $K_1 > K_0$. If $L_x(Y) \ne \Phi(\alpha_x, \beta'_x; \gamma_x)$ then some offset $|k| \le K_1$ has a floor flip, and a flip at $|k| \le K_1$ forces $(x - k) \mid Y$, $(x - k) \mid (Y - 1)$ or $(x + k) \mid (Y + 1)$: for $\Phi = 0$ the deciding pair $(k_0, k_0)$, $k_0 \le K_0$, fails the chord test with the exact heights unless $\pm k_0$ flips; for $\Phi = 1$ the sufficiency argument of Theorem 1 runs with the exact heights, because $\rho_{-j} > 0$ only raises $\hat F_j$, offsets $k \le K_1$ do not flip, and for $K_1 < k \le R_{\rm loc} \le x/10$ the inequality $\alpha \ge 1 - 1.3104\gamma^{1/3} \ge 1 - (10/11)k^2\gamma$ gives $\hat G_k \ge 0$ without any floor information. Hence
$$|E_X(Y)| \le 2.41\,XY^{-1/3}\bigl(d(Y - 1) + d(Y) + d(Y + 1)\bigr) \ll Y^{\eta + \varepsilon}$$
on every block, and $|E(Y)| \ll Y^{1/6 + \varepsilon}$ on the band: relative to the block mean this is $Y^{-(1/3 - \eta) + \varepsilon}$, below every error term of Theorems K, R and S for $\eta \le 1/6$. No exponent pair and no discrepancy bound enter. Registered check at seven $Y$ up to $2\cdot10^{11}$, $28$ blocks: $277$ mismatches, all at a divisor of $Y$ or $Y - 1$ at distance exactly the deciding offset, bound met with room $10^2$–$10^5$.

**Section 3 heading:** "## 3. Parametrisation (Lemma 1; proved, exceptional set proved: Lemma E1)".

**Theorem K's label** ("proved modulo the exponent pair $(1/6, 2/3)$ and Vaaler's construction") is unchanged: the exceptional set no longer adds an input.

**PAPER_HULL_26DEC.md, Section 2.3, replace the two sentences inserted by h198 (A1) by:**

The exceptional set is a divisor set: $|E_X(N)| \le 2.41\,XN^{-1/3}(d(N - 1) + d(N) + d(N + 1))$ (Lemma 2.3 below, proved from the exact remainder $-k^3\gamma/(x + k)$, Theorem 3.2 and Lemma 3.4 alone). Relative to the block mean this is $N^{-(1/3 - \eta) + \varepsilon}$, below every error term in this paper.

and add Lemma 2.3 = Lemma E1 with the proof of Section 2 above. The sentence "Theorem K for $0.019 \le \eta < 1/27$ and Theorem R are stated modulo that statement as well" is deleted; Section 3.5's divisor-tie statement becomes a remark on the fine structure (one tie per divisor and side at most, measured $0.4$–$0.5$ per divisor), no longer an input.

**GAP_25DEC.md 238's sentence** "Theorem K is proved (modulo the pair and Vaaler) for $\eta < 0.019$; for $0.019 \le \eta < 1/27$ and for Theorem R on every block it is stated modulo the divisor-tie statement" is superseded: Theorem K is proved modulo the pair and Vaaler on the whole Farey range, Theorem R modulo its listed inputs on every block.

## 5. Labels

Exact remainder: proved. Flip equivalence: proved. Lemma E1 (a), (b), (c): proved, using Lemma A, Theorem 1, Lemma D (proved, refereed) and the condition $R_{\rm loc} \le x/10$ (holds on the band for $Y \ge 10^4$). Constants: $K_1 = 1.2006\gamma^{-1/3}$ from $(11/10)\cdot(3/2)^{2/3} = 1.44144$, square root $1.20060$; $K_1^3\gamma = 1.7306$. Registered check: computed, three predictions held, $277/277$. Band-end effect: out of scope (noted). The observation that no mismatch has $\Phi = 1$, $L_x = 0$ and none involves $Y + 1$: computed, not explained here.
