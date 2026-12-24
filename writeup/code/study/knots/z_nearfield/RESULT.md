# Near-field residual of 9ii: zeros or prime side? (fork, 24 Dec 2026, 16:05–17:25 UTC)

Setting: cell primes $p \equiv 1 \pmod 4$ near $\bar p = 11623$ ($M = 21161$), moduli $m$ odd squarefree in $[0.3, 7)\,\bar p$ (31647 moduli, all of them, not a sample). Window: Gaussian in $\log p$, $W(p) = e^{-(\log p - \log\bar p)^2/2\sigma^2}$, $\sigma = 0.25$ (so the explicit formula converges with zeros to height 15; the sharp cell gives the same profile, `prime_side_sig0.25.log`). $S_m = \sum_p (p/m)W(p)$, diagonal $\sum W^2 = 273.18$, kernel unit $= \pi_{\rm cell}/\bar p = 0.0287$ as in 9ii.

## 1. Explicit formula per modulus (exact; `ef_check.log`, `analyze_full.log`)
For $p \equiv 1 \pmod 4$: $(p/m) = \chi_D(p)$, $D = \pm m$ the fundamental discriminant, and the restriction to $p \equiv 1 \pmod 4$ is $\tfrac12[\chi_D + \chi_{-4D}]$: two $L$-functions per modulus (conductors $m$ and $4m$; `zeros_band.py`, pari `lfunzeros` to height 15, 63294 $L$-functions, 71 min on 2 cores). With $G(x) = W(e^x)e^{x/2}/x$ and $h(t) = \int G(x)\cos(tx)\,dx$:
$$S_m = -\tfrac12\sum_{L \in \{D, -4D\}}\Big[\sum_{\gamma_L} h(\gamma_L) + \mathrm{arch}_L\Big] - C, \qquad C = \sum_{p^k \equiv 1 (4),\ k\ \mathrm{even}}\frac{\log p}{p^{k/2}}G(k\log p) = 3.755$$
(the even prime powers are the mean field of the dual squares; the odd prime powers $\ge 3$ are below $10^{-6}$). Checked on 6 $L$-functions with zeros to height 40 to 4 digits, and per modulus: corr$(S_m, \text{zeros side}) = 0.9999$, rms residual (zeros above 15) $0.20$ against rms $S = 16.6$. So the zeros to height 15 reproduce every $S_m$; "zeros versus prime side" is an identity, and the question becomes **which part of the zero statistics carries the dip**.

## 2. Decomposition of the variance profile (kernel units; `analyze_full.log`)
$E[S^2] - \mathrm{diag} = \underbrace{E\big[\tfrac14\sum_\gamma h(\gamma)^2\big]}_{\text{one-level}} + \underbrace{\mathrm{Var}(Z) - E[\tfrac14\sum h^2]}_{\text{two-point, connected}} + \text{mean}^2 - \mathrm{diag}$ (all in units; bootstrap s.e. in brackets).

| $m/\bar p$ | $n$ | actual | one-level | two-point conn. | mean$^2$ | mean $S$ |
|---|---|---|---|---|---|---|
| [0.3, 0.4) | 473 | $-3.1 \pm 2.0$ | 14.42 (0.13) | 9.4 (1.4) | 7.9 | $-7.9 \pm 0.6$ |
| [0.4, 0.5) | 470 | $+4.5 \pm 2.3$ | 14.73 (0.13) | 12.1 (1.5) | 12.4 | $-9.9 \pm 0.7$ |
| [0.5, 0.7) | 941 | $+1.8 \pm 1.6$ | 15.48 (0.09) | 15.5 (1.3) | 5.7 | $-6.7 \pm 0.5$ |
| [0.7, 0.9) | 944 | $-0.9 \pm 1.6$ | 15.96 (0.09) | 17.7 (1.6) | 0.3 | $-1.4 \pm 0.5$ |
| [0.9, 1.1) | 936 | $-1.0 \pm 1.6$ | 16.12 (0.10) | 17.5 (1.5) | 0.2 | $+1.3 \pm 0.5$ |
| [1.1, 1.4) | 1417 | $-3.6 \pm 1.2$ | 16.71 (0.08) | **14.5 (1.1)** | 0.0 | $-0.1 \pm 0.4$ |
| [1.4, 1.8) | 1885 | $-4.8 \pm 0.9$ | 17.27 (0.07) | **12.5 (0.9)** | 0.2 | $-1.2 \pm 0.35$ |
| [1.8, 2.2) | 1885 | $-1.7 \pm 1.1$ | 17.67 (0.07) | **15.1 (1.0)** | 0.2 | $-1.4 \pm 0.4$ |
| [2.2, 7.0) baseline | 22607 | $+0.9 \pm 0.3$ | 19.05 | 16.70 | 0.0 | $+0.1 \pm 0.1$ |

(one-level rises smoothly as $\log q$; baseline one-level + two-point $= 35.8$ units $= $ diag $= 34.8$ units: saturation, as in the 9ii dictionary.)

**Finding.** The one-level density (variance of the zero-counting fluctuation in the window) has no dip: it is smooth to $\pm 0.1$ units across the band. The dip of $-4$ to $-5$ units at $1.1$–$2.2\,\bar p$ sits entirely in the **connected pair correlation of the zeros**: $-2.2 \pm 1.1$, $-4.2 \pm 0.9$ ($4.5\sigma$), $-1.6 \pm 1.0$ units below the baseline $16.7$. Height split (band covariances, units): zeros below height 3 carry about 70 % ($22.6, 21.5, 22.3$ against baseline $25.1$), heights 3–8 about 25 % ($9.9, 9.3, 9.4$ against $10.5$), cross terms $\le 1$. The test function $h(t) \approx 7.25\,e^{-\sigma^2t^2/2}\cos(t\log\bar p)$ oscillates with period $2\pi/\log\bar p = 0.67$, equal to the mean zero spacing $2\pi/\log(q)$ at $q \approx 10^4$: the statistic probes the pair correlation at one mean spacing ($\tau = \log\bar p/\log q \approx 1$), the Bogomolny–Keating regime where the form factor leaves the diagonal approximation through prime sums. So the near-field residual is the arithmetic (off-diagonal) part of the pair correlation of the low zeros of $L(s,\chi_m)$ for $m$ between $1.1$ and $2.2$ times the prime size: not a one-level effect, and not a prime-power or smooth term (those are the constant $C$ and $\mathrm{arch} = -0.067$ per even $L$, modulus-independent to $10^{-3}$). *(computed)*

## 3. Side finding: the mean of the column sums (`means.log`, `mean_pred.log`)
Mean of $S_m$ over moduli: $-7.9, -9.9, -6.7$ for $m \in [0.3, 0.7)\,\bar p$ (13–15 s.e.), $-1.3 \pm 0.25$ at $[1.4, 2.2)$, $0$ above $2.8\,\bar p$ (squarefree $m$). The sub-$\bar p$ means are the square terms of the Pólya Fourier expansion $\sum_{n \le x}(n/p) = (\sqrt p/\pi)\sum_k (k/p)\sin(2\pi kx/p)/k$, coherent over $p$ for $k = j^2$: predicted $-6.6, -11.4, -7.5$ (all odd $m$; measured $-7.1, -8.7, -5.9$), i.e. the dual squares of 9cc once more, now in the mean; above $1.8\,\bar p$ the all-odd-$m$ means ($-0.8$ to $-1.5$) are exactly the removed odd squares $-(\#\text{odd squares in bin})\sum W/n$ (six bins within $1.3\sigma$); in the near zone $0.7$–$1.4\,\bar p$ the square terms overshoot by 2–5 s.e. The mean$^2$ contributes up to 12 units to the profile below $0.5\,\bar p$ and nothing in the dip. *(computed; prediction heuristic)*

## Files
`zeros_band.py` + `zb_*.npz/log` (zeros), `prime_side.py` (+log/npz), `ef_check.py/.log` (convention check), `analyze.py`, `analyze_half.log`, `analyze_full.log`, `decomp.npz`, `means.py/.log`, `mean_pred.py/.log`, `timing.py`.
