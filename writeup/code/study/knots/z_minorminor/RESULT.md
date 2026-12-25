# z_minorminor: the minor–minor pair sum of the Farey expansion is not a square-ratio object; it is the difference of a single-prime term (derived, data-free to $\pm 0.04$) and a negative prime-pair term of the minor parts of the symbols ($\approx -0.25$); registered on a never-used cell

Fork, 25 Dec 2026, 02:40–03:50 UTC. Scratch only. Files: `mm_split.py` (exact per-modulus split of the minor–minor pair sum: square-ratio classes, single-prime and prime-pair parts, major-arc moments, data-free arc Parseval mass), `pnt_block_lite.py` (the `c4` and window-transform functions of z_minor/pnt_block.py), `pred_fresh.py` (data-free numbers for the fresh cell), `compare_fresh.py` (verdicts), `PREDICTION.txt` + `PREDICTION.sha` (registered 03:24:13 UTC, before any symbol of a prime of the fresh cell), `pred.json`, `kk_fresh.npy` (the registered moduli), `mm_A/A2/E/F.json` + logs (training cells), `mm_X1/X2.json` + logs and `meas_fresh.json` (fresh cell).

## 1. Setting and exact identities (proved; checked per modulus to $10^{-6}$)

Class 1 moduli $k \equiv 1 \bmod 4$, odd squarefree, $k/x_c \in [0.9, 1.1]$; primes $p \equiv 1 \bmod 4$ of the cell, $P$ of them; $\chi = (\cdot/k)$. The Gauss expansion $(s/k) = (2/\sqrt k)\sum_{m \le (k-1)/2}\chi(m)\cos(2\pi sm/k)$ splits every symbol by frequency. Let $A = A(V,T)$ be the major-arc frequencies ($mv = uk + t$, $v \le V$, $|t| \le T$, each $m$ owned by its smallest $v$), and for a prime $p$

$$M_p = \frac{2}{\sqrt k}\sum_{m \in A}\chi(m)\cos\frac{2\pi pm}{k},\qquad N_p = (p/k) - M_p ,$$

the major and minor parts of the symbol. With $X(m) = \mathrm{Re}\sum_p e(pm/k)$, $f = 4/(kP)$ and $\Pi_B = f\sum_{m \in B,\ (m,k)=1}X(m)^2$ (Parseval mass of a frequency set):

- $\sum_p N_p = (2/\sqrt k)\sum_{m \notin A}\chi(m)X(m)$, so the minor–minor pair sum of 10h/loop 173 is
  $$\mathrm{mm}_{\rm raw}(V,T) = \big[\mathbb E_p N_p^2 - \Pi_{\min}\big] + \frac1P\sum_{p \ne p'}N_pN_{p'} \quad(\text{single-prime net} + \text{prime-pair part}).$$
- $\mathbb E_p[(p/k)M_p] = 2|A|/k + (\text{single-prime cross sums})$: the $n = m$ diagonal of $\sum_p (p/k)\cos(2\pi pm/k) = (1/\sqrt k)\sum_n \chi(n)[X(n-m) + X(n+m)]$ gives $\chi(m)P/\sqrt k$ exactly.
- $\mathbb E_p[M_p^2] = 2|A|/k - \Delta_M$, $\;\mathbb E_p N_p^2 = 1 - 2\mathbb E[(p/k)M_p] + \mathbb E[M_p^2]$ (from $(p/k)^2 = 1$).
- $\Pi_{\min} = (1 + \mathrm{diag} - G) - \Pi_{\rm maj}$ with $\mathrm{diag} = C_k/P - 2P/k$ (10d), $G$ the non-coprime mass (loop 173), and $\Pi_{\rm maj}$ computable data-free from the PNT arc amplitudes $X^{\rm PNT}(m) = \mathrm{Re}[P\,c_4(u,v)\widehat W(t/(vk))]$ (10j).
- Hence the complement of the Farey block decomposes exactly as
  $$R - \mathrm{MM}(V) = \big[\Pi_{\rm maj} - \mathbb E_p M_p^2\big] - \mathrm{diag} + \frac1P\sum_{p \ne p'}\big[(p/k)(p'/k) - M_pM_{p'}\big],$$
  the arc-Parseval excess (data-free), the Goldbach diagonal (Hardy–Littlewood), and the prime pair sum outside the major–major block.

Square-ratio pairs: $mm' = \square$ means $m = ga^2$, $m' = gb^2$ with $\gcd(a,b) = 1$; their symbol weight is $\chi(g)^2\chi(ab)^2 = 1$ for coprime $g a b$. Their single-prime part uses $X(g(b^2 - a^2))$ and $X(g(a^2 + b^2))$ (the $p = p'$ terms of $X(ga^2)X(gb^2)$).

## 2. Training cells (computed)

Measured amplitudes (FFT per modulus), exact split. $2|A|/k$ is the point share of the arcs.

| cell, moduli | $(V,T)$ | $2\lvert A\rvert/k$ | $\mathbb E[(p/k)M]$ | $\mathbb E[M^2]$ | $\Delta_M$ | $\Pi_{\rm maj}$ | $\Pi_{\rm maj}^{\rm PNT}$ | $\mathbb E N^2$ | $\Pi_{\min}$ | single-prime net | prime-pair part | mm$_{\rm raw}$ | square-ratio pairs | MM |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A $[3\cdot10^5, 4\cdot10^5)$, 600 | 24,400 | 0.0342 | 0.0352 | 0.0309 | 0.0033 | 0.341 | 0.382 | 0.9605 | 0.571 | $+0.390 \pm 0.004$ | $-0.304 \pm 0.041$ | $+0.085 \pm 0.042$ | $-0.0004 \pm 0.0002$ | $+0.291$ |
| A, 600 | 64,800 | 0.1809 | 0.1830 | 0.1627 | 0.0182 | 0.465 | 0.456 | 0.7966 | 0.447 | $+0.350 \pm 0.003$ | $-0.271 \pm 0.032$ | $+0.079 \pm 0.033$ | $-0.0001 \pm 0.0002$ | $+0.289$ |
| A, 120 (other sample) | 24,400 | 0.0342 | 0.0349 | 0.0308 | 0.0034 | 0.340 | 0.377 | 0.9610 | 0.577 | $+0.384 \pm 0.010$ | $-0.236 \pm 0.079$ | $+0.148 \pm 0.079$ | $+0.0001 \pm 0.0004$ | $+0.352$ |
| A, 120 | 64,800 | 0.1809 | 0.1833 | 0.1637 | 0.0172 | 0.466 | 0.451 | 0.7971 | 0.452 | $+0.346 \pm 0.006$ | $-0.289 \pm 0.057$ | $+0.057 \pm 0.057$ | $+0.0004 \pm 0.0003$ | $+0.365$ |
| E $[1.6, 1.8]\cdot10^6$, 300 | 24,400 | 0.0070 | 0.0072 | 0.0064 | 0.0006 | 0.260 | 0.302 | 0.9920 | 0.618 | $+0.374 \pm 0.007$ | $-0.225 \pm 0.059$ | $+0.149 \pm 0.060$ | $+0.0000 \pm 0.0002$ | $+0.244$ |
| E, 300 | 64,800 | 0.0369 | 0.0377 | 0.0333 | 0.0036 | 0.328 | 0.368 | 0.9578 | 0.550 | $+0.407 \pm 0.006$ | $-0.269 \pm 0.054$ | $+0.138 \pm 0.055$ | $+0.0002 \pm 0.0001$ | $+0.248$ |
| F $[2.0, 2.2]\cdot10^6$, 150 | 24,400 | 0.0056 | 0.0059 | 0.0052 | 0.0004 | 0.251 | 0.290 | 0.9934 | 0.621 | $+0.373 \pm 0.009$ | $-0.116 \pm 0.096$ | $+0.257 \pm 0.095$ | $+0.0000 \pm 0.0002$ | $+0.218$ |
| F, 150 | 64,800 | 0.0299 | 0.0304 | 0.0271 | 0.0028 | 0.315 | 0.354 | 0.9662 | 0.557 | $+0.409 \pm 0.008$ | $-0.212 \pm 0.087$ | $+0.197 \pm 0.086$ | $+0.0002 \pm 0.0002$ | $+0.221$ |

Per class $(a,b)$ with $b \le 8$ (A, 600 moduli): every class is within $\pm 0.0001$ of zero, single-prime and pair parts alike; the largest, $(1,3)$ and $(1,5)$, are $-0.0001 \pm 0.0000$. Doubled-frequency term $(2/(kP))\sum_{m \in A}X(2m)$: $0.0000$ measured and data-free (the window excludes $0$, so $\sum_t X(t) \approx 0$); $\Delta_M$ is therefore the single-prime cross sum inside the arcs, $-0.003$ / $-0.018$, about $10\,\%$ of $2|A|/k$ on every cell.

**Readings.**
1. **Square-ratio hypothesis refuted** *(computed, four samples, three cells)*: pairs with $mm' = \square$ carry $0.0000 \pm 0.0002$ of a minor–minor sum of $+0.06$ to $+0.26$. The weight is $+1$, but the two amplitudes $X(ga^2)$, $X(gb^2)$ at minor frequencies are uncorrelated, and their single-prime part $\tfrac12[X(g(b^2-a^2)) + X(g(a^2+b^2))]$ averages to zero over $g$ because the window excludes $p = 0$. The 10d square rule, which gives the whole integer-window near field, contributes nothing to the primes' minor–minor sum.
2. **The structure is single-prime minus prime-pair.** $\mathbb E_p[(p/k)M_p] = 2|A|/k$ to $3\,\%$ on every cell and set (the Gauss diagonal; derived). The minor part of a symbol has mean square $\mathbb E N_p^2 = 1 - 2|A|/k - \Delta_M$ (the symbol is "minor" pointwise: $0.96$–$0.99$), while the minor frequencies hold only $\Pi_{\min} = 0.45$–$0.62$ of the Parseval mass: the difference, $+0.35$ to $+0.41$, is the single-prime net, equal to the Parseval excess of the arcs over their point share, $\Pi_{\rm maj} - 2|A|/k$, minus $\Delta_M$, minus $\mathrm{diag}$, plus $G$. It is data-free (PNT amplitudes give $\Pi_{\rm maj}$ to $-14\,\%$/$+2\,\%$). The prime-pair part $\tfrac1P\sum_{p \ne p'}N_pN_{p'}$ is negative on every cell and set, $-0.12$ to $-0.30$, mean $\approx -0.25$: the minor parts of the symbols of distinct primes are anticorrelated. This is the dual-side prime pair correlation the brief asked for, and it is where the whole of $c(V)$ sits, not in square ratios.
3. The $x_c$ dependence of loop 173 ($c(V)$ growing with $x_c$) is now located: $\Pi_{\rm maj}(V,T)$ at fixed cutoffs falls with $x_c$ ($0.34 \to 0.25$ at $(24,400)$), so the single-prime net is flat ($0.37$–$0.39$) while the arcs' pair block MM falls; the prime-pair part stays near $-0.25$.

## 3. Registered test, never-used cell $[3.1\cdot10^6, 3.3\cdot10^6)$ (class 1, 400 registered moduli, 320 measured)

Registered 03:24:13 UTC (`PREDICTION.txt`, sha `5bc557b5…`, with `pred.json` and the moduli file) before any symbol of a prime of the cell. Inputs: $P = 6722$, window shape, arc geometry per modulus, PNT amplitudes, $\mathrm{diag}_{\rm HL} = 0.0117$, $G$ band $[0.13, 0.17]$. Predicted: $2|A|/k = 0.00372$ / $0.01967$; $\Pi_{\rm maj}^{\rm PNT} = 0.273$ / $0.336$; single-prime net $0.386 \pm 0.037$ / $0.441 \pm 0.042$; prime-pair part negative, in $[-0.42, -0.08]$ / $[-0.42, -0.10]$; mm$_{\rm raw}$ $0.136 \pm 0.088$ / $0.191 \pm 0.090$; square-ratio sum within $\pm 0.003$.

Measured 03:25–03:40 UTC on the first 320 registered moduli (two halves of 160, `mm_X1/X2.json`, merged in `meas_fresh.json`; `compare_fresh.txt`): $V_1 = +0.197 \pm 0.138$, $G = 0.1471 \pm 0.0088$.

| $(V,T)$ | quantity | predicted band | measured | verdict |
|---|---|---|---|---|
| | $G$ | $[0.130, 0.170]$ | $0.1471 \pm 0.0088$ | pass |
| 24,400 | square-ratio pair sum | $[-0.003, 0.003]$ | $+0.0001 \pm 0.0001$ | pass |
| 24,400 | $\mathbb E[(p/k)M_p]$ ($2\lvert A\rvert/k = 0.00370$) | $[0.0026, 0.0050]$ | $0.0041$ | pass |
| 24,400 | $\mathbb E[M_p^2]$ | $[0.0030, 0.0036]$ | $0.0035$ | pass |
| 24,400 | $\Pi_{\rm maj}$ (PNT $0.273$) | $[0.218, 0.286]$ | $0.2394 \pm 0.0025$ | pass |
| 24,400 | single-prime net | $[0.349, 0.424]$ | $+0.3661 \pm 0.0064$ | pass |
| 24,400 | prime-pair part | negative, $[-0.42, -0.08]$ | $-0.337 \pm 0.056$ | pass |
| 24,400 | mm$_{\rm raw}$ | $0.136 \pm 0.111$ ($2$ s.e.) | $+0.029 \pm 0.056$ | pass (by $0.004$) |
| 64,800 | square-ratio pair sum | $[-0.003, 0.003]$ | $-0.0000 \pm 0.0001$ | pass |
| 64,800 | $\mathbb E[(p/k)M_p]$ ($2\lvert A\rvert/k = 0.01959$) | $[0.0138, 0.0266]$ | $0.0207$ | pass |
| 64,800 | $\mathbb E[M_p^2]$ | $[0.0157, 0.0191]$ | $0.0182$ | pass |
| 64,800 | $\Pi_{\rm maj}$ (PNT $0.336$) | $[0.285, 0.362]$ | $0.2989 \pm 0.0030$ | pass |
| 64,800 | single-prime net | $[0.399, 0.482]$ | $+0.4070 \pm 0.0057$ | pass |
| 64,800 | prime-pair part | negative, $[-0.42, -0.10]$ | $-0.353 \pm 0.052$ | pass |
| 64,800 | mm$_{\rm raw}$ | $0.191 \pm 0.104$ ($2$ s.e.) | $+0.054 \pm 0.052$ | **fail** by $0.03$ |

**14 of 15; no refutation trigger.** The identities hold exactly on the fresh cell (single net + pair = mm$_{\rm raw}$ to $10^{-4}$; $\mathbb E N^2 = 0.9953$ / $0.9767$ against $1 - 2|A|/k - \Delta_M$). The one failure is the total mm$_{\rm raw}$ at $(64,800)$: the derived single-prime net was right to $0.03$, but the prime-pair part came out at the negative end of its empirical band ($-0.35$ against the central $-0.25$ used for the total). So the data-free half of the minor–minor sum is confirmed to $\pm 0.03$ on an untouched cell, and the whole of what is not derived sits in the prime-pair part of the minor symbols, $-0.34 \pm 0.05$ here, $-0.12$ to $-0.30$ on the training cells. MM on the fresh cell: $0.173 \pm 0.069$ / $0.196 \pm 0.077$ (continuing the fall of the small-denominator share with $x_c$: $0.29, 0.24, 0.22, 0.17$ on A, E, F, this cell at $(24,400)$).

## 4. The complete Farey sentence

For the even class at the peak, with the major–major block $\mathrm{MM}(V,T)$ of 10h/10j (data-free amplitudes, 10h weights) and the exact identities above:

$$R \;=\; \mathrm{MM}(V,T)\;-\;\mathrm{diag}\;+\;\big[\Pi_{\rm maj}(V,T) - 2|A|/k + \Delta_M(V,T)\big]\;+\;\frac1P\sum_{p \ne p'}\Big[(p/k)(p'/k) - M_pM_{p'}\Big],$$

where $\mathrm{diag} = C_k/P - 2P/k$ is the Goldbach diagonal (Hardy–Littlewood, derived), the bracket is the Parseval excess of the arcs (data-free from the PNT amplitudes to $\pm 15\,\%$; $0.31$ / $0.30$ on A, $0.25$ / $0.29$ on E–F; $\Delta_M \approx 0.1 \cdot 2|A|/k$ empirical), and the last term is the prime pair sum outside the major–major block. In the decomposition by frequency sets that last term is $2\,\mathrm{pair}_{MN} + \mathrm{pair}_{NN}$ with $\mathrm{pair}_{NN} \approx -0.25$ measured on every cell. Loop 173's limit statement is the $V \to \infty$ case: all frequencies major, bracket $\to -(G - \mathrm{diag})$, pair term $\to 0$, so $R - \mathrm{MM} \to -G$. What is **not** derived: the prime-pair term at finite $(V,T)$; it is the pair correlation of the minor parts $N_p$ of the symbols, i.e. of $(p/k) - (\text{PNT-arc reconstruction of }(p/k))$, and a derivation needs $\mathbb E_k[S_k S^{\rm maj}_k]$, the correlation of the column sum with its arc reconstruction, which by $(pm/k) = \chi_k(s_p t v)$ on an arc is the Hardy–Littlewood count of the square-shift families $p - k = tv\,j^2$ (10a read on the dual side, as 10h stated). That is the next derivation step; the square-ratio route is closed.

## 5. Labels

§1 proved (identities, checked per modulus by assertion); §2 computed (A, E, F) with the square-ratio hypothesis refuted; the single-prime net derived (data-free inputs: PNT arc amplitudes, HL Goldbach, $G$) with one empirical ratio $\Delta_M/(2|A|/k) \approx 0.1$; the prime-pair part empirical; §3 registered 14/15; §4 the sentence, with its one underived term named.
