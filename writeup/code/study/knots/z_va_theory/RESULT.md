# V_A(r) from theory: explicit formula, USp model, height split

Setting. Cell of all primes with a Gaussian window in $\log p$: $w(p) = \exp(-\tfrac12((\log p - \log x_c)/\sigma)^2)$, $x_c = 27712.8$ (the D2 centre), $\sigma = 0.1$ (primes $19528 \le p < 39327$, $N = 1926$, $P_0 = \sum w^2 = 476.6$). Odd squarefree $k$, $\chi_k(p) = (p/k) = (k^\ast/p)$ with $k^\ast = \pm k \equiv 1 \pmod 4$ (conductor $k$, parity by the sign). $A_k = \sum_p \chi_k(p) w(p)$, $P_k = \sum_{p \nmid k} w(p)^2$, $V_A(r) = \langle (A_k^2 - P_k)/P_k\rangle$ over $r = k/x_c$ in the 24 log-bins of 9jj. Scripts: `va_measure.py` (all $k$, prime bootstrap), `va_zeros.py` (pari zeros, 120 $k$ per bin for $r \ge 0.255$, $T = 40$), `va_usp.py` (models), `va_analyze.py`; logs alongside.

## 1. Explicit formula (proved; checked per k)

$\sum_n \Lambda(n)\chi_k(n) g(n) = -\sum_\rho G(\rho) + (\text{trivial zeros, negligible here})$ with $g(x) = w(x)/\log x$, $G(s) = \int g(x)x^{s-1}dx$. Hence
$$A_k = -\sum_{\gamma > 0} 2\,\mathrm{Re}\,G(\tfrac12 + i\gamma) - \tfrac12\sum_{p^2 \in \text{cell},\ p \nmid k} w(p^2) - \tfrac13\sum_{p^3 \in \text{cell}}\chi_k(p)w(p^3).$$
The prime-square term is $c_{sq} = 2.01$, $k$-independent up to $p \mid k$; the cube term ($p = 29, 31$) has mean zero over $k$. Check with pari zeros to height 40 on 1680 moduli ($0.255 \le r < 9$): correlation $0.99982$, rms residual $0.47$ against rms $A_k = 22.1$ (with height 20 the residual is $1.8$). So $V_A$ computed from the zeros equals $V_A$ computed from the primes bin by bin (table in `va_analyze.log`, columns 3 and 5). *(computed)*

## 2. Models (heuristic: Katz–Sarnak beyond the proved support, since the window sits at $\log x_c/\log k \approx 1$)

Unfolded coordinate $u(\gamma) = \int_0^\gamma \rho$, $\rho(\gamma) = \frac{1}{2\pi}[\log(k/\pi) + \mathrm{Re}\,\psi(\tfrac14 + \tfrac a2 + \tfrac{i\gamma}{2})]$; $\Phi(\gamma) = 2\mathrm{Re}\,G(\tfrac12 + i\gamma)$.
- USp: $E[\sum\Phi] = \int \Phi W_1 \rho\,d\gamma$, $\mathrm{Var} = \int \Phi^2 W_1\rho - \iint \Phi\Phi' K_-^2 \rho\rho'$, $W_1 = 1 - S(2u)$, $K_- = S(u - u') - S(u + u')$.
- Poisson (independent zeros): $\mathrm{Var} = \int\Phi^2\rho$. Unitary: $K = S(u - u')$ only.
- $V^{\rm model} = [\mathrm{Var} + (E[\sum\Phi] + c_{sq})^2]/P_0 - 1$. Averaged over parity $a = 0, 1$.

| band (r) | measured (all k, boot se) | USp | diff (se) | Poisson |
|---|---|---|---|---|
| $< 0.153$ | $-0.257 \pm 0.029$ | $-0.336$ | $+0.08$ (2.8) | $-0.32$ |
| $0.153$–$0.329$ | $-0.21, -0.13, -0.12$ | $-0.22, -0.20, -0.17$ | $\approx 0$–$+0.05$ | similar |
| $0.33$–$0.91$ | $+0.001 \pm 0.015$ | $-0.113$ | $+0.11$ (7.8) | $-0.09$ |
| $0.91$–$1.17$ (peak) | $+0.191 \pm 0.028$ | $-0.067$ | $+0.26$ (9.2) | $-0.03$ |
| $1.17$–$1.95$ (dip) | $-0.094 \pm 0.012$ | $-0.045$ | $-0.05$ (4.2) | $+0.01$ |
| $1.95$–$3.25$ | $-0.024 \pm 0.010$ | $-0.020$ | $0.0$ (0.4) | $+0.06$ |
| $4.19$–$6.98$ (excess) | $+0.041 \pm 0.006$ | $-0.009$ | $+0.05$ (7.7) | $+0.14$ |
| $6.98$–$9$ | $+0.005 \pm 0.008$ | $-0.008$ | $+0.01$ | $+0.17$ |

$\chi^2$ over the 14 bins $r \ge 0.255$: USp $257$, Poisson $1044$ (unitary $\approx$ USp for $r > 1$, between for $r < 1$). USp (= the saturation picture of 9ii) reproduces the orthogonality fall-off for $r < 0.33$ and the plateau $0$ for $r > 2$ except the excess band; Poisson fails on the plateau (it grows like $\log r$). Neither model has the peak, the dip or the excess: the USp curve is smooth and monotone in $r$. Relative to USp the near field $0.33 < r < 1.2$ is an **excess** of $+0.11$ to $+0.26$, the dip is $-0.05$, the $4.2$–$7$ band $+0.05$.

Ratios conjecture (level b): not computed. Its lower-order terms for the one-level density are smooth in $\log k$ and cannot by themselves make a structure at fixed $r$; the two-level ratios prediction, which contains the $pp' = \square$ versus dual-square swap, would be the right object and remains to be done.

## 3. Height split (computed, 120 k per bin, errors 0.08–0.18 per bin)

Decomposing $E[A^2]/P$ into the own variances of the zero bands $\gamma < 2$, $2$–$6$, $6$–$12$, $> 12$ plus the cross term (covariances between bands and with the constant): own variances are $0.13$–$0.23$, $0.28$–$0.46$, $0.25$–$0.38$, $0.06$–$0.12$ in every bin (sum $\approx 1.0$–$1.2$: the independent-signs value is built from all heights up to 12), while the bin-to-bin oscillation sits in the cross term: $+0.22, +0.24$ at $r = 0.7$–$1.2$, $-0.27$ in the dip bin $1.17$–$1.5$, $+0.20$ at $4.2$–$5.4$; the $2$–$6$ band's own variance is also low in the dip bin ($0.29$ vs $0.43$ typical). So, as in 9dd for the pair map, the near-field structure is a cross-height covariance of the first $\sim 30$ zeros of $L(s, \chi_k)$, not the variance of any one band.

## Notes
- The prime bootstrap for $(A^2 - P)/P$ must use $\sum_p m_p^2 w_p^2$ as the baseline of a resample with multiplicities $m_p$ (the diagonal of the resampled square); with $\sum m_p w_p^2$ the s.e. come out 2–3 times too large. `va_measure.py` uses the corrected form; the forks of loops 124–125 may have the uncorrected one (outside this directive).
- Gaussian window rather than the sharp cell: the sharp cut needs zeros far beyond height 40 to close the explicit formula; the features (peak, dip, excess) are the same as in D2's sharp-window $V_A$ ($+0.177$, $-0.117/-0.053$, $+0.047/+0.034$).
