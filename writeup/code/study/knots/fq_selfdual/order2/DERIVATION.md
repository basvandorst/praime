# The self-dual correction beyond leading order: Theorem 2 as a vanishing sum, and the $1/q$-expansion as a readout of the orthogonality regime (fork, 24 Dec 2026)

Notation as in KNOTS 9ee: $n$ odd prime, $I = I_n = (q^n - q)/n$, $\Pi(n, d) = \sum_{g\ \mathrm{sqfree\ monic},\ \deg g = d}[S_g(n)^2 - I_n(g)]$, $\Pi(n, 0) = I^2 - I$, $\#g_d = (q-1)q^{d-1}$ for $d \ge 2$ and $\#g_1 = q$, $\varepsilon_d = \Pi(n, d)/(\#g_d\, I) = V'(n, d) - 1$ for $1 \le d \le n-1$ (no coprimality correction: an irreducible of degree $n$ cannot divide $g$ of degree $d < n$), kernel units $\mathrm{ku}(n,n) = \Pi(n,n)\,q/((q-1)I(I-1))$, $f(n;q) = 1 + \mathrm{ku}(n,n)$.

Checks: `check_order2.py` / `check_order2.log` (sympy, exact closed forms of 9ee Theorems 3, 5 and the $n = 3$ corollary), `perpair_check.py` / `perpair_check.log` (enumeration).

## 1. Theorem 2 is a vanishing sum (Theorem 2')

**Theorem 2'.** For distinct monic irreducibles $f \ne f'$ of degree $n$ and $\chi = \chi_{ff'}$ (even, primitive, conductor degree $2n$),
$$\sum_{g\ \mathrm{sqfree\ monic},\ \deg g \le n}\chi_{ff'}(g) = 0, \qquad\text{hence}\qquad \sum_{d=0}^{n}\Pi(n, d) = 0 .$$

*Proof.* By identity (1) of FQ_QUADRATIC, $\sum_{\deg g = d}\mu^2(g)\chi(g) = [u^d]\,L(u,\chi)(1 - qu^2)(1 - u^{2n})^{-2} = c_d - q\,c_{d-2}$ for $d \le n < 2n$. Summing over $d \le n$: $\sum_{d \le n}c_d - q\sum_{d \le n-2}c_d = p_n - q\,p_{n-2}$, where $L(u,\chi) = (1-u)P(u)$, $P = \sum p_j u^j$ of degree $2n - 2$, $p_j = \sum_{i \le j}c_i$. The functional equation $p_{2n-2-j} = q^{\,n-1-j}p_j$ at $j = n-2$ gives $p_n = q\,p_{n-2}$. $\square$

Equivalence with Theorem 2: in $(q-1)W(n-3) - A(n-2) - A(n-1)$ the coefficient of each $\Pi(n, m)$, $0 \le m \le n-1$, telescopes to $-1$ (for $m \equiv n-1 \bmod 2$: $-q^{(n-1-m)/2}$ from $A(n-1)$ and $(q-1)\sum_{i \le (n-3-m)/2}q^i = q^{(n-1-m)/2} - 1$ from $W$; for $m \equiv n \bmod 2$: $-q^{(n-2-m)/2}$ from $A(n-2)$ and $q^{(n-2-m)/2} - 1$ from $W$), so Theorem 2 reads $\Pi(n,n) = -\sum_{m < n}\Pi(n, m)$.

*Checked:* $\sum_{d \le n}\Pi(n,d) = 0$ on all 10 exact lists ($q = 3$: $n = 3..7$; $q = 5$: $n = 3,4,5$; $q = 7$: $n = 3, 4$), and the per-pair statement by enumeration for $(q, n) = (3,3), (3,4), (3,5), (5,3), (5,4), (7,3)$: $0$ nonzero sums out of $19\,480$ pairs. (It holds for even $n$ too; the rest of this note takes $n$ an odd prime so that $S_g(n) = 0$ for $\deg g \le 2$.)

## 2. Exact readout formula

With $\Pi(n,1) = -qI$, $\Pi(n,2) = -(q^2-q)I$ ($n$ odd prime) and $\Pi(n,d) = (q-1)q^{d-1}I\varepsilon_d$:
$$\boxed{\; f(n; q) = -\frac{1}{q-1} + \frac{q^2}{(q-1)(I-1)} - \frac{1}{I-1}\sum_{d=2}^{n-1} q^{d}\,\varepsilon_d \;}$$
(the three pieces are: the square dual moduli $-q/(q-1)$ plus $1$; the degree-$1$ conductors; the conductors of degree $2 \le d \le n-1$). Verified symbolically equal to the exact $f$ at $n = 3, 5, 7$ (`check_order2.log`: `readout formula == exact f: True` three times).

Since $1/(I-1) = n\,q^{-n}(1 + O(q^{1-n}))$ and the degree-$1$ term is $O(q^{1-n})$, for $n \ge 5$:
$$f(n;q) = -\sum_{j \ge 1}q^{-j} \;-\; n\sum_{j=1}^{n-2}\varepsilon_{n-j}(q)\,q^{-j} \;+\; O(q^{1-n}).$$
**The coefficient of $q^{-j}$ is a readout of the deficit of the orthogonality regime at conductor degree $n - j$:**
$$c_j = -1 - n\,\varepsilon_{n-j}(q)\big|_{\text{expanded}}, \qquad\text{i.e.}\quad c_j = -1 - n\varepsilon^{(0)}_{n-j} - n\sum_{i \ge 1}\varepsilon^{(i)}_{n-j+i}, \quad \varepsilon_d(q) = \sum_i \varepsilon^{(i)}_d q^{-i}.$$

## 3. Leading values and the coefficients

Katz–Sarnak at fixed $n$, $q \to \infty$, for $3 \le d \le n-1$: $L(u,\chi_g)$ has $2G_d = d - 1$ ($d$ odd) or $d - 2$ ($d$ even, trivial zero) nontrivial inverse roots, $n \ge 2G_d$, and the Lemma of 9ee gives $\mathbb E[(\mathrm{tr}\,U^n)^2] = 2G_d$, so
$$\varepsilon^{(0)}_d = \frac{2G_d}{n} - 1 = -\frac{n - d + 1}{n}\ (d\ \mathrm{odd}), \quad -\frac{n - d + 2}{n}\ (d\ \mathrm{even}); \qquad \varepsilon_1 = \varepsilon_2 = -1\ \text{exactly}.$$
Hence, with $d = n - j$ ($d$ even $\Leftrightarrow$ $j$ odd):
$$c^{(0)}_j = -1 + (j + 2) = j + 1\ (j\ \mathrm{odd}), \qquad c^{(0)}_j = -1 + (j+1) = j\ (j\ \mathrm{even}): \qquad f^{(0)} = \frac{2}{q} + \frac{2}{q^2} + \frac{4}{q^3} + \frac{4}{q^4} + \frac{6}{q^5} + \frac{6}{q^6} + \dots$$

- $j = 1$: $c_1 = 2$ (Theorem 4).
- $j = 2$: $c_2 = 2 - n\,\varepsilon^{(1)}_{n-1}$. From the closed forms, $\varepsilon_{n-1}$ has **no** $1/q$ term at $n = 5$ ($\varepsilon_4 = -\tfrac35 + O(q^{-4})$) and $n = 7$ ($\varepsilon_6 = -\tfrac37 - \tfrac{2}{7q^2} + \tfrac{2}{7q^3} + O(q^{-4})$), so $c_2 = 2$ there; at $n = 3$ the dropped term $q^2/((q-1)(I-1)) = 3/q^2 + \dots$ supplies $c_2 = -1 + 3 = 2$ (exact: $f(3;q) = 2/q + 2/q^2 + 5/q^3 + 14/q^4$). **Conjecture:** $c_2 = 2$ for every odd $n$, equivalent to: the family second moment of $\mathrm{tr}\,\Theta_g^n$ over squarefree conductors of degree $n-1$ has no $q^{-1}$ correction to its Heisenberg-time value $n - 3$. (The cross term $-2q^{(1-n)/2}\mathbb E[\mathrm{tr}\,\Theta^n\,\mathrm{tr}\,\Theta]$ and the prime-power/trivial-zero terms in $nS_g = -(q^{n/2}\mathrm{tr}\,\Theta^n - \sqrt q\,\mathrm{tr}\,\Theta)$ are $O(q^{(1-n)/2})$ relative, so they cannot produce a $1/q$ term for $n \ge 5$; what is not proved is the absence of a $1/q$ term in $\mathbb E_g[(\mathrm{tr}\,\Theta_g^n)^2]$ itself.)
- $j = 3$: $c_3 = 4 - n\,\varepsilon^{(1)}_{n-2} - n\,\varepsilon^{(2)}_{n-1}$: $n = 5$: $4$ (both corrections vanish, exact); $n = 7$: $4 - 7\cdot(-\tfrac27) = 6$ (exact: the sextic/quintic genus-2 families have $\varepsilon_{5}, \varepsilon_6 = -\tfrac37 - \tfrac{2}{7q^2} + \dots$); $n = 3$: $5$ (boundary term). So **$c_3$ is $n$-dependent through the $q^{-2}$ correction of the genus-$\tfrac{n-3}{2}$ family moment**, not a universal number; the universal part is $4$.
- Modular terms enter $\varepsilon_d$ at relative order $q^{-5/2}$ and below ($\tau(q)/(5q^2(q^4-1))$ in $\varepsilon_3$ at $n = 5$), hence $f$ at $q^{-7/2}$ and below: they never touch $c_1, c_2, c_3$.

## 4. What is verified, what is not

Verified: Theorem 2' (proof above; 10 exact sums; per-pair enumeration 6 cases); the readout formula (symbolically exact at $n = 3, 5, 7$); the expansions ($n = 5$: $2, 2, 4, 4, 6$; $n = 7$: $2, 2, 6, 4, 4$; $n = 3$: $2, 2, 5, 14$) and their attribution to the $\varepsilon_d$ expansions listed in `check_order2.log`. Not derived: the vanishing of $\varepsilon^{(1)}_{n-1}$ for general $n$ (needed for $c_2 = 2$ beyond $n = 7$) and the values $\varepsilon^{(2)}_{n-1}, \varepsilon^{(1)}_{n-2}$ for general $n$ (needed for $c_3$). The $q = 3$ data at $n = 9, 11$ cannot test the series: at $q = 3$ the terms $c_j 3^{-j}$ with $c_j \sim j$ do not decay fast enough and the modular terms are $O(1)$.
