# The two-scale (2-adic Poisson) theorem for the self-dual pair term: exact per pair, closed on cell data, registered mirror-scale test

Fork hand-off, 24 Dec 2026, scratch only. Files: `theorem_check.py` (+ `theorem_M21161.log`, `theorem_M42322.log`), `colsub.py` (sub-cell column sums),
`hybrid.py` (+ `hybrid_train.log`, `hybrid_test.log`, `.npy`), `boot2.py` (+ `boot2_train.log`, `boot2_test.log`), `PREDICTION.txt` (registered 18:34 UTC).
The large column-sum arrays (4 x 168 MB) were deleted after use (tmp quota).

## 1. Theorem (exact per pair). *proved; checked to 1e-13*
Let $N = pp'$ with $p \ne p'$ primes $\equiv 1 \pmod 4$, $\chi_N(n) = (n/N)$ (even primitive, Gauss sum $\sqrt N$), $s = \chi_N(2) = (2/p)(2/p')$,
$\Phi(x) = x^4e^{-x^2/2}$, $\hat\Phi(\xi) = \sqrt{2\pi}\,e^{-z^2/2}(z^4 - 6z^2 + 3)$, $z = 2\pi\xi$. For every $L > 0$:
$$H(N, L) := \sum_{m\ \mathrm{odd} \in \mathbb Z}\chi_N(m)\Phi(m/L) = \frac{L}{2\sqrt N}\Big[\sum_{e \ge 0} s^e\,O(N, 2^eL) - s\,O(N, L/2)\Big], \qquad O(N, L') := \sum_{b\ \mathrm{odd} \in \mathbb Z}\chi_N(b)\,\hat\Phi(L'b/N),$$
and the odd squarefree pair term is $P(N; M) = \sum_{k\ \mathrm{odd\ sqfree} \ge 1}\chi_N(k)\Phi(k/M) = \tfrac12\sum_{a\ \mathrm{odd},\ (a,N)=1}\mu(a)\,H(N, M/a^2)$.

*Proof.* Odd $m$: $\sum_{m\ \mathrm{odd}} = \sum_{m} - \sum_{m}(\cdot)(2m)$, and $\chi_N(2m) = s\chi_N(m)$, so $H(N,L) = S(L) - sS(L/2)$ with $S(L) = \sum_{m\in\mathbb Z}\chi_N(m)\Phi(m/L)$. Poisson for the even primitive $\chi_N$ with Gauss sum $\sqrt N$: $S(L) = (L/\sqrt N)\sum_n\chi_N(n)\hat\Phi(Ln/N)$. Split $n = 2^eb$, $b$ odd: $\chi_N(n) = s^e\chi_N(b)$, so $S(L) = (L/\sqrt N)\sum_{e\ge0}s^eO(N, 2^eL)$ and $S(L/2) = (L/2\sqrt N)\sum_{e \ge 0}s^eO(N, 2^{e-1}L)$. Then $H = (L/\sqrt N)[\sum_e s^eO(2^eL) - \tfrac12 sO(L/2) - \tfrac12\sum_{e\ge0}s^{e+2}O(2^eL)]$ and $s^2 = 1$ gives the claim. The Möbius form of $P$ is the squarefree indicator $\sum_{d^2 \mid k}\mu(d)$ with $\chi_N(a^2m) = \chi_N(m)[\gcd(a,N) = 1]$. $\square$

Check (`theorem_M*.log`): 20 pairs per $M$ (13 same-class mod 8, 7 mixed), $a = 1, 3, 5, 7$: $H$ direct vs the $e$-expansion agree to $1.1\cdot10^{-13}$ relative; $P$ direct over odd squarefree $k \le 9M$ vs the Möbius sum of direct $H$ to $2\cdot10^{-13}$ ($M = 21161$) and $10^{-14}$ ($M = 42322$).

**Mirror-scale form.** $O(N, L') = H^{\hat\Phi}(N, N/L')$ is the same kind of odd character sum with the dual window $\hat\Phi$ at the mirror scale. With $\lambda = L/\sqrt N$ and $H^{\Psi}(\lambda) := \sum_{b\ \mathrm{odd}}\chi_N(b)\Psi(b/(\lambda\sqrt N))$:
$$H^{\Phi}(\lambda) = \frac{\lambda}{2}\Big[\sum_{e\ge0}s^e\,H^{\hat\Phi}\big(2^{-e}\lambda^{-1}\big) - s\,H^{\hat\Phi}(2/\lambda)\Big].$$
In Mellin space ($\hat h(u) = \int H(\lambda)\lambda^{u-1}d\lambda$): $\hat h^{\Phi}(u) = \tfrac12\hat h^{\hat\Phi}(-u-1)\cdot\big[(1 - s2^{-u-1})^{-1} - s2^{u+1}\big] = \hat h^{\hat\Phi}(-u-1)\cdot\dfrac{1 - s\,2^{u}}{1 - s\,2^{-u-1}}$.
For $s = +1$ this is exactly the factor $(1 - 2^{s})/(1 - 2^{-s-1})$ of $G$ in 9oo (their variable); for mixed pairs ($s = -1$) it is $(1 + 2^u)/(1 + 2^{-u-1})$, a different 2-adic factor: the class split of 9qq is this sign. The remaining factors of $G$ (the $\zeta(2s+2)/\zeta(-2s)$ ratio with its 2-Euler factors) come from the Möbius sum over odd $a$, not from the per-pair relation. *(derived; not re-checked numerically here)*
The dual window is explicit: $\hat\Phi(y) = \sqrt{2\pi}\,e^{-2\pi^2y^2}(16\pi^4y^4 - 24\pi^2y^2 + 3)$; it is not $\Phi$-like (nonzero at $0$, two sign changes), so the relation does **not** give $P^{\Phi}$ at $\lambda$ from $P^{\Phi}$ at $1/\lambda$; it gives $P^{\Phi}(\lambda)$ from the $\hat\Phi$-window sums at $1/(2^e\lambda)$ and $2/\lambda$. "Predict pair($\lambda = 2$) from pair($\lambda = 0.5$)" is therefore not an exact consequence; what is exact is the closure test of section 2, and what is transferable is section 3.

## 2. Closure on cell data (blind clause A). *computed*
Cells of primes $\equiv 1$ and $5 \pmod 8$, each split into 6 geometric sub-cells so that $\sqrt{pp'} \to \sqrt{x_ix_j}$ is within $\pm1.7\,\%$; prime side $= \sum_k\Phi(k/M)T[k]$ over odd squarefree $k$ from the column sums, hybrid dual side $=$ the theorem's $e$-expansion per sub-cell pair for $a \le a_{\max}$ (set by $n \le 7\cdot10^6$) plus the exact $m$-side for $a > a_{\max}$. Kernel units as in 9cc. Residual prime $-$ hybrid:

| $\lambda$ | $a_{\max}$ | (1,1) | (5,5) | (1,5) | registered bound |
|---|---|---|---|---|---|
| 0.25 | 1 (train 3) | 0.052 (train 0.095) | 0.141 (0.076) | 0.053 (0.022) | 0.15 |
| 0.5 | 3 | 0.013 (0.043) | 0.032 (0.012) | 0.045 (0.060) | 0.10 |
| 2 | 5 (train 7) | 0.010 (0.005) | $-0.007$ (0.002) | $-0.007$ (0.014) | 0.05 |
| 4 | 9 (train 11) | 0.021 (0.024) | $-0.006$ (0.005) | $-0.013$ (0.002) | 0.05 |

Test cell: **12/12 pass**; the pair terms themselves are $-5.9$ to $+5.7$ at $\lambda = 0.25$, so the identity closes to about 1 % of the signal there and to better than 0.02 units at $\lambda \ge 2$. The residual is the sub-cell approximation only.

## 3. Registered mirror-scale test at $\lambda = 0.25$ (blind clauses B, C, D). *registered*
Training $[30000, 60000)$ vs test $[60000, 90000)$, prime bootstrap (200), full window ($k \le 9M$):

| $\lambda = 0.25$ | train | test | pull |
|---|---|---|---|
| pair$_{11}$ | $-4.06 \pm 0.76$ | $-5.86 \pm 1.02$ | 1.4 |
| pair$_{55}$ | $+0.42 \pm 0.72$ | $+0.50 \pm 0.83$ | 0.1 |
| pair$_{15}$ | $+3.53 \pm 1.00$ | $+5.74 \pm 1.45$ | 1.3 |
| $D = (11 + 55 - 2\cdot15)/4$ | $-2.68 \pm 0.53$ | $-4.21 \pm 0.81$ | 1.6 |
| pair$_{11} -$ pair$_{55}$ | $-4.49 \pm 1.10$ | $-6.35 \pm 1.32$ | |

(B) transfer per combination: pass 3/3. (C) ordering pair$_{15} >$ pair$_{11}$ at $\lambda = 0.25$: $+11.6 \pm 1.8$ (6 s.e.), pass; the reverse of $\lambda = 0.5$ (pair$_{11} -$ pair$_{15} = +8.9 \pm 1.7$ on the test cell); pair$_{11} <$ pair$_{55}$: $4.8$ s.e., pass. (D) $D(0.25)$ within 2 s.e. of training (1.6) and negative at 5 s.e.: pass. Total registered: **17/17 pass** (A 12, B 3, C 2 counted as one clause each with D 2 = 19 checks; no refutation clause triggered).

## 4. What the per-combination dual split shows (unregistered). *computed*
The odd-frequency functional $D^{\rm dual}$ computed from each combination's own columns ($a \le a_{\max}$ part) is **not class-blind**: at $\lambda = 2$ it is $+0.63$, $+0.79$, $-1.82$ for (1,1), (5,5), (1,5); at $\lambda = 0.25$: $-1.34$, $-0.24$, $-5.83$ (test; training has the same pattern). So the 9qq reading "pair $= C + sD$ with class-blind $C, D$" holds only for the core-1 (dual-square) part; the exact statement is the per-pair theorem above, in which the mixed combination's odd-frequency sum is its own object. The prime-side $D = ({\rm pair}_{11} + {\rm pair}_{55} - 2\,{\rm pair}_{15})/4$ is therefore a class contrast, not the odd-frequency functional. The strong $\lambda = 0.25$ structure (mixed pairs $+5.7$, same-class $-5.9$ and $+0.5$) is a near-field class effect at $k \approx p/4$, i.e. $pp' \approx 16k^2$, one octave below the self-dual point in $k$; its derivation is open (it sits in the free half of 9oo).

Labels: section 1 proved and checked; section 2 computed (registered bound passed); section 3 registered, passed; section 4 computed, unregistered.
