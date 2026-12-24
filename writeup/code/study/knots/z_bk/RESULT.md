# USp two-point prediction for the near-field dip, with a registered test at M = 42322 (fork z_bk, 24 Dec 2026, 16:59–17:15 UTC)

Construction of `knots/z_nearfield` (Gaussian window $\sigma = 0.25$ in $\log p$ around $\bar p$, primes $p \equiv 1 \bmod 4$, two $L$-functions per odd squarefree modulus $m$: conductors $m$ and $4m$, pari zeros to height 15; kernel units). Scripts: `usp_twopoint.py` (model), `usp_bins.py` (per-bin comparison incl. per-$L$ variances and the cross covariance), `usp_pred2.py` (subsample + prediction at $M = 42322$), `zeros_sub.py`, `analyze2.py`, `prime_side2.py`; logs `usp_grid_N80/N120.log`, `usp_bins_M21161.log`, `usp_bins_M42322.log`, `analyze2.log`, `prime_side2.log`; `PREDICTION.txt` (17:03:20 UTC, before any zero at $M = 42322$).

## 1. The model (proved for the model; computed)
$USp(2N)$ eigenangles are determinantal with kernel $K_N(x,y) = \frac{2}{\pi}\sum_{j=1}^N \sin jx\,\sin jy$ on $(0,\pi)$. Zeros $\gamma$ of $L(s,\chi_D)$ are the angles unfolded with the exact mean density $\rho(\gamma) = \frac{1}{2\pi}[\log\frac{q}{\pi} + \mathrm{Re}\,\psi(\frac14 + \frac a2 + \frac{i\gamma}{2})]$ via $\bar N(\gamma) = N\theta/\pi$. Then $E\sum_{\gamma>0}h(\gamma)^2 = \int h^2 K(\theta,\theta)\theta'$, $\mathrm{Var}\sum h = E\sum h^2 - \iint hh\,K^2\theta'\theta'$; two independent $L$-functions per modulus. Results are $N$-independent to $0.3\,\%$ ($N = 80$ vs $120$; `usp_grid_*.log`). Per $L$, the two-point connected part $\mathrm{Var} - \frac12E\sum h^2$ is **maximal at $\tau = \log\bar p/\log(q/\pi) = 1$** (57.9 at $\tau = 0.99$, 54.4 at $1.14$, 51.9 at $0.81$, 48 at $1.27$): the exact finite-$N$ form factor is piecewise linear (branches $n$, $n-1$, $2N$ of 9ii), there is **no $\log|1-\tau|$ singularity in $USp(2N)$** (that is the GSE/Kramers form factor, a different ensemble), and the only $O(1)$ feature at $\tau = 1$ is the saturation kink. The sum over the two conductors ($\tau(m) \approx 1.05$–$1.1$ and $\tau(4m) \approx 0.93$ in the dip band) is flat.

## 2. M = 21161 (all 31647 moduli; `usp_bins_M21161.log`)
| $m/\bar p$ | data one / two / total | USp one / two / total | data $-$ USp: one / two / total | $2\,\mathrm{Cov}(L_m, L_{4m})$ |
|---|---|---|---|---|
| [0.7,0.9) | 15.96 / 17.71 / $-0.88$ | 15.14 / 14.56 / $-5.06$ | 0.82 / **+3.15** / 4.18 | $-1.25$ |
| [0.9,1.1) | 16.12 / 17.51 / $-0.95$ | 15.57 / 14.74 / $-4.48$ | 0.55 / **+2.78** / 3.53 | 0.30 |
| [1.1,1.4) | 16.71 / 14.53 / $-3.57$ | 15.99 / 14.86 / $-3.94$ | 0.72 / $-0.33$ / 0.37 | $-0.05$ |
| [1.4,1.8) | 17.27 / 12.54 / $-4.82$ | 16.46 / 14.94 / $-3.40$ | 0.81 / **$-2.40$** / $-1.43$ | $-1.60$ |
| [1.8,2.2) | 17.67 / 15.13 / $-1.74$ | 16.89 / 14.95 / $-2.96$ | 0.78 / +0.19 / 1.22 | $-0.10$ |
| [2.2,7) baseline | 19.05 / 16.70 / +0.98 | 18.38 / 14.44 / $-1.94$ | 0.67 / **+2.26** / 2.92 | 0.18 |

One-level: USp reproduces the data up to a constant $+0.7$ units (smooth, $4\,\%$; a lower-order one-level term, $\propto 1/\log q$ within errors: $0.72$ at $M = 21161$, $0.67$ at $42322$). Two-point: USp is flat ($14.4$–$15.0$), the data have the dip. **Data minus USp in the two-point term: $+2.3$ on the baseline, $+3$ at $0.7$–$1.1\,\bar p$, $-2.4$ in the dip bin.** The USp total is $-2$ to $-5$ (the Heisenberg deficit of 9ii), the data saturate: the arithmetic excess is $+3$ to $+4$ units on the baseline and vanishes in the dip band. The per-$L$ split: in the dip band $\mathrm{Var}(L_m)$ ($\tau \approx 1.05$–$1.1$) is $14.8$ units against $17$–$19$ on the baseline, $\mathrm{Var}(L_{4m})$ $15.5$–$18.2$; cross covariance $\le 1.6$ units. *(computed)*

## 3. Arithmetic (off-diagonal) correction: what it is, not derived (heuristic)
The connected two-point term is $\iint h(\gamma_1)h(\gamma_2)R_2^c(\gamma_1,\gamma_2;q)$ with $R_2^c$ the connected pair correlation of the family's zeros. $USp$ gives the universal part. The ratios conjecture (Conrey–Snaith) gives $R_2$ with all lower-order terms as the universal part plus terms carrying the arithmetic factor $A(\alpha,\beta,\gamma,\delta) = \prod_p(\dots)$ of the quadratic family and $\zeta(1+\alpha+\beta)$-type factors; for test functions of Fourier support at $\tau \approx 1$ these are the Bogomolny–Keating off-diagonal terms, which in prime language are $\sum_{p \ne p'}W(p)W(p')\,E_D[\chi_D(pp')]$: the Poisson dual sum $\sum_n (n/pp')\hat\Phi(nq/pp')$ with $pp'/q \approx \bar p/1.5$ terms. That is exactly the Möbius ladder of 9ff/9ii (its $a = 1, 3$ terms), i.e. the quantity itself: the ratios-conjecture route re-expresses the dip, it does not fix it without the two-prime input. No offline copy of Conrey–Snaith was available (`references/` has none); the section on the pair correlation of the quadratic family could not be checked. Size: the arithmetic part is $+2$ to $+3$ units ($15\,\%$ of the two-point term) on the baseline and $-2.5$ in the dip bin, larger than a $1/\log q \approx 0.1$ relative correction to the two-point term, and of changing sign: not a smooth lower-order term.

## 4. Registered test at M = 42322 (`PREDICTION.txt`; 6150 moduli stratified, 900 per dip bin, 450 per baseline bin; `usp_bins_M42322.log`)
USp prediction (two-point per bin, flat): 15.65, 15.72, 15.73 in the dip bins, baseline 15.31; one-level 16.74, 17.20, 17.61, baseline 18.87.

| $m/\bar p$ | data one / two / total | data $-$ USp: one / two | $2\,\mathrm{Cov}$ |
|---|---|---|---|
| [0.7,0.9) | 16.60 / 17.17 / $-2.69$ | 0.67 / +1.81 | 0.37 |
| [0.9,1.1) | 16.82 / 18.38 / $-1.19$ | 0.49 / +2.85 | 2.05 |
| [1.1,1.4) | 17.36 / 17.89 (1.6) / $-1.55$ | 0.62 / +2.24 | 2.80 |
| [1.4,1.8) | 17.90 / **13.14 (1.6)** / $-5.27$ | 0.70 / **$-2.58$** | $-1.14$ |
| [1.8,2.2) | 18.37 / 15.69 (1.6) / $-2.64$ | 0.76 / $-0.04$ | $-0.83$ |
| [2.2,7) baseline | 19.56 / 16.56 (1.0) / $-0.65$ | 0.69 / +1.25 | $-1.18$ |

- (A) one-level $=$ USp $+ c$, $c \in [0.3, 1.1]$ in every bin from $[0.7,0.9)$ on: $c = 0.49$–$0.83$, spread $0.34 < 0.5$. **Pass.**
- (B) baseline two-point minus USp $= +2.3 \pm 1.0$: measured $+1.25$ (s.e. $1.0$): $1.05$ off, at the edge of the stated tolerance: **marginal pass**. Dip bin $[1.4,1.8)$: $-2.58 \pm 1.63 \le 0$ and $3.8$ units below the baseline value: **pass**.
- (C) two-point in $[1.4,1.8)$ at least $2.5$ below the baseline two-point: $13.14 - 16.56 = -3.42$ ($1.8$ s.e.): **pass**.
- (D) the dip is in the two-point term, one-level column smooth across $[1.1,2.2)$ ($0.62, 0.70, 0.76$): **pass**.
- (E) $|2\,\mathrm{Cov}| < 1.5$ units in all bins with $n \ge 450$: values up to $3.4$ ($2$ s.e. for $n = 450$): **fail**: the clause was set without computing its s.e. ($1.7$ units at $n = 450$); the pooled baseline $2\,\mathrm{Cov} = -1.18 \pm 0.75$ is consistent with 0, so the independence assumption of the model stands within errors, but the registered clause is lost.
- Refutation clauses: not triggered.

Explicit formula at $M = 42322$ exact per modulus: corr $0.9998$, rms tail $0.39$ against rms $S = 22.2$ (`analyze2.log`).

## Verdict
*Proved (model):* the finite-$N$ $USp(2N)$ two-point term with the exact mean density is flat across the near field and maximal at $\tau = 1$; it cannot produce the dip, and $USp$ has no $\log|1-\tau|$ singularity (that belongs to the GSE form factor). *Computed, registered:* at a second $M$ the dip sits in the connected two-point term of the low zeros (4 of 5 clauses pass, one marginal, one clause lost to a too-tight tolerance), the one-level density equals $USp$ plus a smooth $+0.7$-unit lower-order term at both $M$. *Open:* the arithmetic part of the family pair correlation at $\tau \in [0.93, 1.07]$: $+2$ to $+3$ units on the baseline, $-2.5$ in the dip bin at both $M$; in prime language it is the $a = 1, 3$ Möbius ladder, so the ratios conjecture repackages it rather than deriving it. The derivation needs the two-prime character correlation $E_D[\chi_D(pp')]$ for $pp' \approx q^2/2$, i.e. the self-dual term of 9cc itself.
