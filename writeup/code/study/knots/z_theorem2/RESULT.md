# Z analogue of Theorems 2/4: exact Poisson decomposition of the self-dual cell

Cell: primes $p, p' \equiv 1 \pmod 4$ in $[0.4, 0.7)M$, odd squarefree $k$ with window $\Phi_4(k/M)$. Kernel units: divide by $W^2 = \sum_{p \ne p'} (pp')^{-1/2}$. Scripts: `zdecomp.py` (v1), `zdecomp2.py`, `zdecomp3.py` (chunked), `pera.py`, `pera2.py`; logs alongside.

## Identity used (exact, checked)

$G(N) = \sum_{k\ \mathrm{odd\ sqfree}} \Phi(k/M)(k/N) = \sum_{a\ \mathrm{odd}, (a,N)=1} \mu(a) H(N, M/a^2)$, $H(N,L) = \sum_{m\ \mathrm{odd}} \Phi(m/L)(m/N)$, and for $N = pp' \equiv 1 \pmod 4$ (even primitive $\chi_N$, Gauss sum $\sqrt N$):
$$H(N, L) = \frac{L}{4\sqrt N}\Big[\sum_{n \in \mathbb Z} \chi_N(n)\hat\Phi(Ln/N) - \chi_N(2)\sum_{n\ \mathrm{odd}} \chi_N(n)\hat\Phi(Ln/2N)\Big].$$
Direct $m$-sum versus Poisson on 3 pairs, $a = 1, 3$, both $M$: agreement to $10^{-6}$ relative (after extending the direct sum to $7L$; a first run truncated at $4.5L$ was off by 1 %).

## Numbers, M = 21161 (334 primes, 111222 ordered pairs, Den = 32248.0, W^2 = 9.7572)

| piece | value | kernel units |
|---|---|---|
| (A) exact pair term (map2d) | $+7.425$ | $+0.761$ |
| (B) kernel law $-\sum (pp')^{-1/2}K_s(J)$ | $-9.7567$ | $-0.9999$ |
| (C') square-dual part, Euler–Maclaurin form (squares $n = \pm j^2$ minus their continuous part, exact finite Möbius sum $a \le 325$) | $-9.7563$ | $-0.9999$ |
| (D') = (A) − (C') | $+17.18$ | $+1.761$ |

**(C') = (B) to 4 digits** (ratio 1.0000; same at $M = 42322$: $-17.5006$ vs $-17.5008$). The kernel law is exactly the Euler–Maclaurin remainder of the square duals: $C'_1 = -\pi^2/8$ per unit, $C'_a \propto \mu(a)/a^2$. The $\chi(2)$ (odd-$n$) term averages to $+0.0006$: negligible.

A naive split "squares vs nonsquares" without subtracting the continuous part gives (C) = 0.56 (B): the finite Möbius sum $\sum_{a \le A}\mu(a)/a$ of the squares' mean field converges only on the window scale ($a^2 \lesssim 36M$). Exact resolution: the $m$-side squares $\mathrm{mf}_a = \sum_{j\ \mathrm{odd}}\Phi(a^2j^2/M)$ satisfy $\sum_a \mu(a)\,\mathrm{mf}_a = \Phi(1/M) \approx 0$ **exactly** (no odd squarefree $k > 1$ is a square). So

$$f = \sum_a \mu(a)\,T'_a, \qquad T'_a = \frac{H_a - \mathrm{mf}_a - C'_a}{\mathrm{Den}\,W^2},$$

the remainder of the kernel law for the family of **all odd non-square moduli** at scale $L = M/a^2$ (per-pair conductor ratio $p/k \approx 0.275\,a^2$).

## (E) Per-index ladder (pera2_M21161.log)

| $a$ | $\mu$ | $p/k$ | $T'_a$ | cumulative $\sum \mu T'$ |
|---|---|---|---|---|
| 1 | + | 0.28 | $+0.781$ | 0.781 |
| 3 | − | 2.5 | $-0.118$ | 0.898 |
| 5 | − | 6.9 | $-0.298$ | 1.197 |
| 7 | − | 13.5 | $-0.227$ | 1.424 |
| 11 | − | 33 | $-0.140$ | 1.564 |
| 13 | − | 46 | $-0.116$ | 1.680 |
| 15 | + | 62 | $-0.084$ | 1.596 |
| 17, 19, 21, 23 | | | $-0.064, -0.053, -0.045, -0.039$ | 1.707 |
| 29 … 61 | | | $-0.027 \to -0.007$ | $1.73$–$1.76$ |

Target $f = 1.761$: reached to $\pm 0.02$ by $a \approx 30$–$60$ (oscillating with $\mu$). For $5 \le a \le 13$, $T'_a \approx -1.5/a$; beyond, faster decay. At $M = 42322$: $T'_1 = +0.804$ (M-stable; the $a \ge 3$ ladder there was not completed: memory clash with a concurrent job).

Profile of the $a = 1$ non-square dual in $n/x$, $x = \sqrt{pp'}$ (kernel units, `prof_a1_nonsq_M21161.txt`; total $+0.71$, the rest of $T'_1 = 0.78$ is the Euler–Maclaurin difference between the dual continuous part and $\mathrm{mf}_1$):
$[0, 0.02)$: $-0.40$; $[0.02, 0.05)$: $-0.59$; $[0.05, 0.1)$: $+0.47$; $[0.1, 0.2)$: $+1.12$; $[0.2, 0.3)$: $+0.31$; $[0.3, 0.5)$: $-0.25$; $[0.5, 0.7)$: $+0.04$; $\ge 0.7$: $0$.
The dual moduli live at $n \lesssim 0.5x$ (the window: $n \le 1.2\,pp'/M$), i.e. 2–50 times **below** the primes: the orthogonality side, as in F_q[t] where $d = n$ maps to $n - 1$.

HMS comparison ($P_1 \log n/\log x$ for the dual family): not computed (would need the all-moduli normalisation per $a$); left out rather than guessed.

## Verdict

Yes, in the same structural sense, with one difference. As in Theorem 2, the Z self-dual remainder is exactly: (i) the square duals, which give the plateau $-1$ and nothing else — the mean field of the squares cancels identically under Möbius ($\Phi(1/M)$), and the Euler–Maclaurin remainders reproduce the kernel law to $10^{-4}$, so there is no separate "1/q overshoot" in Z (it is inside the exact $-1$; in F_q[t] the $-q/(q-1)$ is the same object evaluated with a finite count of squares); (ii) a Möbius ladder of remainders of the all-non-square-moduli family at scales $M/a^2$, each sitting on the orthogonality side (dual moduli 2–50× below the primes for $a = 1$; direct $p/k = 0.28a^2 \ge 2.5$ for $a \ge 3$), each a deficit ($T'_a < 0$ for $a \ge 3$) entering with $\mu(a) = -1$ for prime $a$: this is the "Heisenberg deficit" term of Theorem 4 ($+3/q$ came from the second moment $2G < n$ one degree below). Unlike F_q[t], where two terms suffice, Z needs the whole ladder to $a \approx 30$–$60$: $f = 0.78$ (a = 1) $+ 0.98$ (a ≥ 3). The $a = 1$ term is M-stable ($0.78$, $0.80$), supporting a k-independent $f$.
