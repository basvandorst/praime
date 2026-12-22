# Kurtosis of the character sums per family: does any family carry $\varphi_0$? (22 December 2026)

Question (after [MS_22DEC.md](MS_22DEC.md)): the pair-count variance is an amplitude statement in $|x_\chi| = |G(\chi)\pi_n(\chi)|$; the connected phase term is negligible. So if $\varphi_0$ ($0.027$ at $q = 3$, odd $n$; $0.012$ at $q = 5$) sits in the zeros at all, it must sit in the fourth moments $s_4 = \sum|x_\chi|^4$ per family against their Hardy–Littlewood or random-matrix value. Code: [`kurt.py`](kurt.py) (primitive characters per modulus by the kernel test on every prime divisor, parity by the constants, the zero sum $Y_\chi = \sum_j \alpha_j^n = -(n\pi_n(\chi) + \mathrm{PP}_\chi)$ with the prime-power term $\mathrm{PP}_\chi$ removed exactly; the $\Lambda$ identity and the zero count $g = d - 1 - [\chi \text{ even}]$ checked on sample characters at every modulus: $0$ failures at all points). Tables [`k_3_7.txt`](k_3_7.txt), [`k_3_9.txt`](k_3_9.txt), [`k_3_11.txt`](k_3_11.txt), [`k_5_6.txt`](k_5_6.txt) (full family rows; $(5,7)$ reached $d \le 3$ inside the 900 s cap, its lines are quoted below).

## 1. Reference (proved for Haar, Rains)

For a primitive $\chi$ of conductor degree $d$ the $L$-polynomial has $g = d - 1 - [\chi\ \mathrm{even}]$ inverse zeros of modulus $\sqrt q$. If the unitary matrix of the zeros were Haar-distributed, Rains' theorem (for $n \ge g$ the eigenvalues of $U^n$ are i.i.d. uniform) gives $Y$ = a sum of $g$ independent uniform phases times $q^{n/2}$, hence

$$M_2 := \mathbb{E}|Y|^2 = g\,q^n, \qquad M_4 := \mathbb{E}|Y|^4 = (2g^2 - g)\,q^{2n}, \qquad \kappa := \frac{M_4}{M_2^2} = 2 - \frac1g .$$

(Complex Gaussian: $\kappa = 2$; the $-1/g$ is the finite-size term asked for in (a).) In the variance formula the family enters through $\mathrm{diag}_m = (s_2^2 - s_4)/U^3 + \text{offsets}$ ($U = \Phi(m)$), and with $|G(\chi)|^2 = q^d$ on primitive characters $s_4/U^3 = q^{2d} M_4/U^2$ while $s_2^2/U^3 = q^{2d}M_2^2/U$: **the kurtosis enters the variance at relative order $\kappa/U$** (proved from the formula). A kurtosis excess $\Delta\kappa$ in a family of $U$ characters moves $\sum E^2$ by $q^{2d} M_2^2 \Delta\kappa / U^2$, i.e. by $\Delta\kappa/U$ of that family's share of the variance.

## 2. Measured kurtosis per family (computed)

$\kappa_Y$ (zeros only) for the large families; $\kappa_Z$ with the prime-power terms differs by $< 0.5$ % everywhere (the "diagonal arithmetic term" of (b) is below $10^{-3}$ of $M_2$ at $n \ge 6$, as $q/(g q^n)$ says). Type = factorisation pattern of $m$ (degrees, with exponents).

| $(q,n)$ | $d$, type, parity | #prim | $g$ | $M_2/(gq^n)$ | $\kappa_Y$ | Rains $2 - 1/g$ |
|---|---|---|---|---|---|---|
| (3,7) | 4, irreducible, odd | 720 | 3 | 1.138 | 1.510 | 1.667 |
| (3,7) | 4, irreducible, even | 702 | 2 | 0.900 | 1.578 | 1.5 |
| (3,9) | 5, irreducible, odd | 5808 | 4 | 1.027 | 1.766 | 1.75 |
| (3,9) | 5, irreducible, even | 5760 | 3 | 0.945 | 1.786 | 1.667 |
| (3,11) | 5, irreducible, odd | 5808 | 4 | 1.024 | 1.762 | 1.75 |
| (3,11) | 5, irreducible, even | 5760 | 3 | 1.079 | 1.612 | 1.667 |
| (3,11) | 5, $(1)(4)$, odd | 2106 | 4 | 0.913 | 1.892 | 1.75 |
| (3,11) | 5, $(2)(3)$, odd | 2088 | 4 | 1.096 | 1.701 | 1.75 |
| (3,9), (3,11) | 5, $(1)(2^2)$, odd | 288 | 4 | 0.70, 0.61 | **2.893, 2.855** | 1.75 |
| (3,9), (3,11) | 4, $(1)(3)$, even | 312 | 2 | 1.11, 0.77 | 1.207, 1.871 | 1.5 |
| (5,6) | 3, irreducible, odd | 3720 | 2 | 0.987 | 1.477 | 1.5 |
| (5,6) | 3, $(1)(2)$, odd | 2550 | 2 | 1.036 | 1.440 | 1.5 |

Readings. The large families (irreducible moduli, thousands of characters) sit within a few per cent of Rains, and closer at $n = 11$ than at $n = 7$. Small structured families (moduli with repeated or linear factors) deviate by $O(1)$ and the deviation is stable in $n$ (type $(1)(2^2)$ odd: $2.89$ at $n = 9$, $2.86$ at $n = 11$): a fixed-$q$ property of those $L$-functions, not noise. The second moments $M_2/(gq^n)$ of these small families are also far from $1$ ($0.33$ exactly for $(1^3)$ odd at $(3,7)$: $|Y|^2 = \tfrac23 q^n$ for every character, a rational structure).

## 3. The weighted sum (computed)

Excess of the variance over its value with Rains' kurtosis in every (parity, primitivity) subfamily, $\sum_m (s_4^{\mathrm{ref}} - s_4)/U^3$, in Poisson units, summed over $d \le \lfloor n/2 \rfloor$ (plus the overlap class at $(3,7)$ and $(3,9)$, divided by its multiplicity):

| $(q,n)$ | vs Rains | vs Gaussian ($\kappa = 2$) | $\varphi_0$ |
|---|---|---|---|
| (3,7) | $+0.0030$ | $+0.0069$ | $0.023$ |
| (3,9) | $+0.0002$ | $+0.0013$ | $0.029$ |
| (3,11) ($d \le 5$) | $+0.00001$ | $+0.00007$ | $0.025$ |
| (5,6) | $-0.00000$ | $+0.0006$ | ($-0.021$ raw; $0.013$ corrected) |
| (5,7) ($d \le 3$; $d = 4$ timed out) | $-0.00000$ | $+0.00008$ | $0.009$ |

Per conductor degree the excess is largest at $d = \lfloor n/2 \rfloor$ and never above $0.003$. **No family carries $\varphi_0$ through its kurtosis**: the weighted kurtosis excess is $10$ to $2000$ times smaller than $\varphi_0$ and falls with $n$, while $\varphi_0$ is flat. The $O(1)$ kurtosis anomalies of the small families are real but weigh $\kappa/U$ with $U \le 2 \cdot 10^2$ against a share of the variance below $10^{-3}$.

## 4. Closed forms tested (computed; (a), (b) of the brief)

- (a) Finite-size term $\kappa = 2 - 1/g$: predicts a variance excess over Gaussian of $+0.004$ at $(3,7)$, $+0.001$ at $(3,9)$ and $(5,6)$ (the "vs Gaussian minus vs Rains" columns); measured kurtosis follows it in the large families. As a candidate for $\varphi_0$: rejected, two orders too small and $n$-dependent.
- (b) Prime-power diagonal term: $\mathrm{PP}_\chi = \sum_{e \mid n, e < n} e\sum_{\deg P = e}\chi(P)^{n/e}$ changes $M_2$ by $q/(gq^n) \le 10^{-3}$ and $\kappa$ by $< 5 \cdot 10^{-3}$ at $n \ge 6$; its contribution to the variance is $< 10^{-5}$ in Poisson units. Rejected.

## Verdict

- Kurtosis enters the pair-count variance at relative order $1/U$ per family: **proved** from the exact formula of MS_22DEC.
- Large families have Rains' kurtosis $2 - 1/g$ to a few per cent; small structured families deviate by $O(1)$, stably in $n$: **computed** ($0$ gate failures).
- The weighted kurtosis excess is $\le 0.003$ (falling with $n$) against $\varphi_0 = 0.027$: $\varphi_0$ is **not** in the fourth moments of the zero sums, and not in the prime-power terms. Together with MS (not in the phases), the amplitude side that is left is the **second moments per family against the Hardy–Littlewood major-arc bookkeeping** ($\mathrm{lin}_o$, $D$ of FOURIER), i.e. a first-moment mismatch at the $10^{-4}$ level of $\sum P^2$, and the overlap classes $d > n/2$, where no null is available (MS: $9.7$ of $64$ units of $\sum P^2$ at $(3,7)$). Status of a derivation: **open**; the next object is the exact HL prediction of $\sum_a P(\psi_a)^2$ per conductor class, to be compared with $(2s_2^2 + s_2^{-2} - 3s_4 + s_4^{\mathrm{re}})/U^3$ class by class.
