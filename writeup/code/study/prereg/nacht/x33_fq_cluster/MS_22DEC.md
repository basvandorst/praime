# The pair-count variance from the zeros: exact fixed-$q$ formula and what it says about $\varphi_0$ (22 December 2026)

Question (after [FOURIER_22DEC.md](FOURIER_22DEC.md)): the four-point residual $\varphi_0$ ($0.027$ at $q = 3$, odd $n$; $0.012$ at $q = 5$) is the variance of the pair counts over shifts relative to Hardy–Littlewood, $\sum_g E(g)^2 = \frac1N\sum_\psi (P - P_0)^2$. Can it be written as a sum over the zeros of the Dirichlet $L$-functions and evaluated? Code: [`ms_fixedq.py`](ms_fixedq.py) (conductor classes, characters by the regular representation, $L$-polynomials, two nulls); tables `ms_q_n.txt`; [`ms_tk.py`](ms_tk.py) (the family mod $t^k$, kept as a documented failure, `ms_tk_3_7.txt`).

## 1. The exact formula (proved)

Let $m$ be monic of degree $d$ with $2d \le n$. The additive characters of conductor $m$ are $\psi_a(g) = e_q([ag \bmod m]_{d-1})$, $a$ coprime to $m$, $\deg a < d$ (the residue of $x/m$ at infinity is the top coefficient of $x$ for $\deg x < d$). Every irreducible of degree $n > d$ is coprime to $m$, so with $\pi_n(\chi) = \sum_{u\ \mathrm{irr}} \chi(u)$ and the Gauss sum $G(\chi) = \sum_{x \bmod m}^{\ast} \bar\chi(x)\, e_q(x_{d-1})$:

$$F(\psi_a) = \frac{1}{\Phi(m)} \sum_{\chi \bmod m} \chi(a)\, G(\chi)\, \pi_n(\chi), \qquad x_\chi := G(\chi)\pi_n(\chi).$$

Summing over the class ($a$ runs over the units, so $\sum_a \chi_1\chi_2\bar\chi_3\bar\chi_4(a) = \Phi\,[\chi_1\chi_2 = \chi_3\chi_4]$):

$$\sum_a P(\psi_a) = \frac{1}{\Phi}\sum_\chi |x_\chi|^2, \qquad \sum_a P(\psi_a)^2 = \frac{1}{\Phi^3} \sum_{\chi_1\chi_2 = \chi_3\chi_4} x_1 x_2 \bar x_3 \bar x_4 .$$

Zeros: for $\chi \ne \chi_0$, $L(u,\chi) = \sum_{k<d}\big(\sum_{\deg f = k} \chi(f)\big)u^k = \prod_j (1 - \alpha_j u)$ and $\sum_{\deg f = n}\Lambda(f)\chi(f) = -\sum_j \alpha_j^n$, so $\pi_n(\chi) = -\frac1n\big[\sum_j \alpha_j^n + \sum_{e \mid n,\, e < n} e \sum_{\deg P = e}\chi(P)^{n/e}\big]$: the whole statistic is a quartic form in the $n$-th powers of the inverse zeros (all $|\alpha_j| = \sqrt q$ or $1$). Gates at every point: $|F(\psi_a)|^2$ from the characters equals the FFT value to $10^{-8}$ for all $a$; RH and the $\Lambda$ identity hold for every non-principal character ($39{,}123/39{,}123$ at $(3,11)$, $d \le 5$).

**Nulls.** Terms forced by symmetry: the pairings $\{\chi_1,\chi_2\} = \{\chi_3,\chi_4\}$ (independent phases, exact amplitudes) give $(2s_2^2 - s_4)/\Phi^3$, $s_k = \sum|x_\chi|^k$. But $x_{\bar\chi} = \chi(-1)\bar x_\chi$ is deterministic, so $\chi_2 = \bar\chi_1,\ \chi_4 = \bar\chi_3$ is forced too; by inclusion–exclusion
$$\mathrm{NULL}_m = \big(2 s_2^2 + s_{2}^{-\,2} - 3 s_4 + s_4^{\mathrm{re}}\big)/\Phi^3, \quad s_2^- = \sum_\chi \chi(-1)|x_\chi|^2,\ s_4^{\mathrm{re}} = \sum_{\chi = \bar\chi} |x_\chi|^4,$$
and $\mathrm{CONN}_m = \sum_a P^2 - \mathrm{NULL}_m$ is the connected four-character correlation of the family. For $n/2 < d \le (n+1)/2$ the families overlap (each character of complexity $d$ sits in exactly $q^{2d-n-1}$ families, checked: multiplicity $3.00$ at $q = 3$, $5.00$ at $q = 5$), and no character of lower complexity enters; the per-character numbers below divide by that multiplicity. Beyond $(n+1)/2$ the families mix complexities and the null fails (row $d = 5$ of `ms_3_7.txt`); the family mod $t^k$ fails for the same reason: its characters include the major arcs, whose large $P$ are coherent phases, not amplitudes (`ms_tk_3_7.txt`: total $13.5$ against null $1.07$ at $v = 0$).

## 2. Results (computed; Poisson units $\sum_{g\ne0} bS$, per character)

| $(q,n)$ | classes | share of $\sum E^2$ covered | pairing-only conn | conj-aware conn | $\varphi$ (X33) |
|---|---|---|---|---|---|
| (3,7) | $d \le 4$ | 95 % | $-0.037$ | $+0.0029 - 0.0032 = -0.0003$ | $+0.0226$ |
| (3,9) | $d \le 5$ | 95 % | $-0.046$ | $+0.0037 - 0.0065 = -0.0028$ | $+0.0285$ |
| (3,11) | $d \le 6$ | 96 % | $-0.038$ | $-0.0017 - 0.0030 = -0.0047$ | $+0.0254$ |
| (5,5) | $d \le 3$ | 99 % | $-0.058$ | $+0.0037 - 0.0213 = -0.0176$ | $+0.0362$ |
| (5,6) | $d \le 3$ | 92 % | $+0.008$ | $+0.0163$ | $-0.0205$ |
| (5,7) | $d \le 4$ | 99 % | $-0.011$ | $+0.0028 - 0.0005 = +0.0023$ | $+0.0091$ |

(The two summands are $d \le n/2$ and the overlapping class $d = \lceil (n+1)/2 \rceil$. Full rows, with $\sum P$, $\sum(P-P_0)^2$, total and null per class, in `ms_q_n.txt`.)

Readings.

- With the conjugation-aware null the fourth moment of the irreducibles' Fourier transform is reproduced class by class to $0.1$–$0.5$ % of the class value at $q = 3$ (e.g. $(3,11)$, $d = 6$: $0.7721$ against $0.7811$, i.e. $-0.009$ for three copies). The pairing-only null is wrong by an order of magnitude: the "$-0.02$" it leaves is the symmetry $x_{\bar\chi} = \chi(-1)\bar x_\chi$, which makes $F$ real-type on even characters and imaginary-type on odd ones ($\langle|F|^4\rangle/\langle|F|^2\rangle^2 = 2 + \kappa^2$ with $\kappa = s_2^-/s_2$, not $2$). This is the explanation of FOURIER's "7–14 % sub-Gaussian fourth moment": it is not sub-Gaussian once the real/imaginary split is in the null.
- The Fano factor $\sum E^2 \approx 0.022\,n$ ($q = 3$) is therefore an amplitude statement: given the exact $|G(\chi)\pi_n(\chi)|$ per character, independent phases per conjugate pair give it. What the zeros fix is $s_2$, $s_4$ and $s_2^-$ per family (second and fourth moments of $|\sum_j \alpha_j^n|$ across the family); their $q \to \infty$ limits are Katz–Sarnak integrals, their fixed-$q$ values are the finite sums above.
- The connected term is $\le 0.005$ at $q = 3$, odd $n$, with no fixed sign, against $\varphi = 0.023$–$0.029$: **$\varphi_0$ is not a phase correlation of the zeros.** The same holds at $(5,7)$ ($+0.002$ against $0.009$). At $(5,5)$ ($n = q$) and $(5,6)$ (even $n$) the connected term is of $\varphi$'s size, with the opposite sign to $\varphi$ in both cases; at $(5,6)$ the real-character term is visible as $\sum(P-P_0)^2 = 0.040$ at $d = 1$ with zero connected part: the quadratic characters move the mean $P_0$, not the fourth moment.

## 3. Verdict

- Exact formula for $\sum_a P^2$ per conductor class as a quartic form in $G(\chi)\pi_n(\chi)$, hence in the $n$-th powers of the zeros: **proved**, all gates pass.
- The zeros reproduce $\sum E^2$ through the amplitudes alone; the connected four-character correlation is $< 0.005$ at $q = 3$ and does not carry $\varphi_0$: **computed** over 95–99 % of the spectrum.
- Which term is missing: not a zero correlation but the **Hardy–Littlewood side**. X33's bookkeeping compares $\sum_g A^2$ with $\mathrm{HL4} + \mathrm{lin}$, i.e. with first-moment (singular-series) sums; the fourth moment of $F$ is $2s_2^2 + (s_2^-)^2 - 3s_4 + s_4^{\mathrm{re}}$ per family, and the sum rule only fixes $\sum s_2$. A derivation of $\varphi_0$ needs the HL secondary terms of $s_4$ (the variance of $|\pi_n(\chi)|^2$ across a family at fixed $q$, a fourth moment of $L$-values at $u = q^{-1/2}$-type) and of $s_2^-$ (the even/odd split of the power), in closed form. Neither exists here; the $q \to \infty$ versions are the Katz–Sarnak fourth moment ($2M^2 - M$, Rains) and the symplectic/orthogonal split, both of which fall like $1/n$ and so cannot give a flat $\varphi_0$. **Open** (heuristic): a fixed-$q$ formula for $s_4/s_2^2$ per family; the data `ms_q_n.txt` give its value class by class.
