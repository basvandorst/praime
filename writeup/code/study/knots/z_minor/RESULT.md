# z_minor: the minor-arc complement of the Farey block is $-G$, the Parseval mass of the non-coprime dual points, $G = 1 - \prod_{q \ge 3}(1 - 1/(q(q+1))) = 0.1547$ (derived), plus a cross term that shrinks with the Farey cutoff; registered on a fresh cell F

Fork, 25 Dec 2026, 23:50–01:15 UTC. Scratch only. Files: `minor.py` (exact per-modulus split of $R$ into the major block MM$(V,T)$, the cross blocks Mm, mm and $G$, measured amplitudes by FFT; $V = 4..64$, $T = 50..800$; per-$(v,v')$ groups), `pnt_block.py` (data-free block DER$^{\rm PNT}(V,T)$ of 10j with the per-denominator ladder; code of 10h/10j copied), `gcheck.py` ($G_k$ against $1 - \varphi(k)/k$ per modulus), `ladder.sh`, `PREDICTION.txt` + `PREDICTION.sha` (registered 00:50:xx UTC, before any Legendre symbol of a prime of cell F was read), logs `minor_A.log` (3000 moduli), `minor_E.log` (1000), `minor_F.log` (800), `pnt_A_V12/V16/V24.log`, `pnt_F_V24.log`, json files.

## 1. Exact identity (proved; checked to $10^{-6}$ relative on every modulus)
With $X(m) = \mathrm{Re}\sum_p e(pm/k)$, $a(m) = \chi_k(m)X(m)$, $f = 4/(kP)$, $m \le (k-1)/2$:
$$R_k = V_k - \mathrm{diag}_k = f\sum_{m \ne m'} a(m)a(m') \;-\; G_k,\qquad G_k = f\sum_{\gcd(m,k) > 1} X(m)^2 .$$
The pair sum runs over coprime $m, m'$ (10h's object); $G_k$ is the Parseval mass of the dual points that are **not** coprime to $k$, which 10d's diagonal $P + C_k - 2P^2/k$ contains and 10h/10j's pair block does not. For a cutoff $(V, T)$: $R = \mathrm{MM} + \mathrm{Mm} + \mathrm{mm}_{\rm raw} - G$ exactly (MM = both points on major arcs, Mm = one, mm$_{\rm raw}$ = none).

## 2. $G$ derived (derived to first order; computed)
The non-coprime points are a fraction $1 - \varphi(k)/k$ of all $m$; with the Parseval average $X^2 \approx P/2$ per point, $G_k \approx 1 - \varphi(k)/k$. Over odd squarefree $k$ (each odd $q$ divides $k$ with probability $1/(q+1)$):
$$G = \mathbb E_k\Big[1 - \frac{\varphi(k)}{k}\Big] = 1 - \prod_{q \ge 3}\Big(1 - \frac{1}{q(q+1)}\Big) = 0.1547 .$$
Measured: $0.1590 \pm 0.0032$ (A, 3000 k), $0.1555 \pm 0.0052$ (E, 1000 k). Per modulus (A, 600 k): corr$(G_k, 1 - \varphi(k)/k) = 0.996$, slope $1.10$; the excess for $k$ with small prime factors is the extra Goldbach mass at $p + p' = ak/q$ (10b's far families); the arc part of $G$ (small $t$, $\gcd > 1$) is $0.0008$.

## 3. The Farey ladder with measured amplitudes (computed)
| cell | $V$: | 4 | 8 | 12 | 16 | 24 | 32 | 48 | 64 | $R$ |
|---|---|---|---|---|---|---|---|---|---|---|
| A ($T = 400$) | MM | 0.195 | 0.224 | 0.302 | 0.314 | 0.352 | 0.356 | 0.359 | 0.372 | $0.246 \pm 0.036$ |
| A | $R - $ MM | $+0.051$ | $+0.022$ | $-0.055$ | $-0.068$ | $-0.105$ | $-0.110$ | $-0.113$ | $-0.125$ | |
| E ($T = 400$) | MM | 0.157 | | 0.265 | | 0.313 | 0.318 | | 0.365 | $0.246 \pm 0.064$ |
| E | $R - $ MM | $+0.089$ | | $-0.020$ | | $-0.068$ | $-0.073$ | | $-0.119$ | |

$T$-independent ($T = 50$ to $800$ agree to $0.005$ at every $V$). The ladder's steps sit at $w = 4, 12, 20, 28, 60$ (denominators $4 \times$ odd: the arcs that exist only for $p \equiv 1 \bmod 4$); the largest groups are $(1,4)$ $0.089/0.069$, $(4,12)$, $(3,4)$, $(1,2)$ (A/E), as in 10h. The data-free block tracks the exact one: DER$^{\rm PNT}_A(V, 400) = 0.324, 0.339, 0.372$ at $V = 12, 16, 24$ (60 k, s.e. $0.03$) vs MM $= 0.302, 0.314, 0.352$.

**Reading.** $R - \mathrm{MM}(V) = -G + c(V)$ with the cross term $c(V) = \mathrm{Mm} + \mathrm{mm}_{\rm raw}$: $c(12) = 0.10$ (A), $0.14$ (E); $c(24) = 0.054$, $0.088$; $c(64) = 0.034$, $0.036$. As $V \to \infty$ every point becomes major and $c \to 0$ (tautology), so the Farey block converges to $R + G$, not to $R$: **the complement of 10j's block is negative, and its limit is $-G = -0.155$, a derived constant**; at $V = 12$ (10j's cutoff) the complement is $-0.155 + c(12) \approx -0.02$ to $-0.06$, which is what 10j/10k saw.

## 4. Registered test, fresh cell F $= [2\cdot10^6, 2.2\cdot10^6)$, $P = 6868$, class 1, 800 moduli
Registered 00:50 UTC (`PREDICTION.txt`, sha `9a86f1d0…`), data-free input only: $P = 6868$, window shape, DER$^{\rm PNT}_F(24, 400) = 0.303 \pm 0.065$ (40 k). Measured afterwards (`minor_F.log`, 800 k): $V_1 = 0.218$, diag $= 0.020$, $R_F = 0.198 \pm 0.069$; $G_F = 0.1495 \pm 0.0057$; MM$(V, 400) = 0.105, 0.191, 0.221, 0.226, 0.235$ at $V = 4, 12, 24, 32, 64$; $R - \mathrm{MM}(24) = -0.023 \pm 0.055$, $R - \mathrm{MM}(64) = -0.037$; $c(24) = 0.126$, $c(64) = 0.112$.
- (F1) $G_F \in [0.140, 0.172]$: $0.1495$: **pass** (derived $0.1547$, $0.9$ s.e.).
- (F2) $R_F - \mathrm{MM}_F(24) < 0$ and $R_F < \mathrm{DER}^{\rm PNT}_F$: $-0.023$ and $0.198 < 0.303$: **pass** (the sign at $0.4$ s.e. only).
- (F3) $R_F - \mathrm{MM}_F(64) \in [-0.17, -0.07]$: $-0.037 \pm 0.055$: **fail** (the cross term $c(64) = 0.11$ on F against $0.035$ on A and E).
- (F4) $R_F \in [0.13, 0.31]$: $0.198$: **pass**.
- (F5) three largest ladder steps at $w = 4, 12, 20$: measured $w = 4$ ($0.065$), $12$ ($0.040$), $6$ ($0.019$), $20$ ($0.016$): **fail** ($w = 6$ and $20$ are within $0.005$ of each other on every cell; the clause was too tight).
Refutation not triggered. **3/5.**

What F adds: the exact major block is $T$-independent on F as well, but at fixed $(V, T)$ it carries a smaller share of $R$ as $x_c$ grows: MM$(24) - G = 0.197, 0.158, 0.072$ on A, E, F against $R = 0.246, 0.246, 0.198$, i.e. $c(24) = 0.05, 0.09, 0.13$. The remaining share sits in the minor–minor pairs, $\mathrm{mm}_{\rm raw}(64) = +0.065, +0.041, +0.108$ (A, E, F): pairs of dual points off every arc of denominator $\le 64$, whose amplitudes are the PNT error terms, correlated through $\mathbb E_k[\chi_k(m)\chi_k(m')]$. So the data-free block of 10j (denominators $\le 12$) is not a scale-free predictor of $R$: its complement is $-G + c(V)$ with $G$ derived and $c$ growing with $x_c$; the next derivation step is the minor–minor pair sum (prime pair correlation on the dual side), or the Farey block with $T$ and $V$ scaled with $k$ (the covered $\theta$-measure $\propto V^2 T / k$ shrinks at fixed cutoffs).

## 5. Labels
§1 proved (identity, checked); §2 derived (first order) and computed; §3 computed; §4 registered 3/5 (G and the sign confirmed, the convergence-rate clauses failed). Housekeeping: the 8 MB intermediate `D_prime.npz` of z_paircorr was deleted for the /tmp quota.
