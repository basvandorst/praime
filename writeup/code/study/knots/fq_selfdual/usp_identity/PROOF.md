# $\mathbb E_{USp(2G)}\big[(\mathrm{tr}\,U^n)^2\big] = 2G$ for every integer $n \ge 2G$

**Setting.** $U \in USp(2G)$ Haar-distributed has eigenvalues $e^{\pm i\theta_1}, \dots, e^{\pm i\theta_G}$, $\theta_j \in [0, \pi]$, and $\mathrm{tr}\,U^n = \sum_{j=1}^G 2\cos(n\theta_j)$. By Weyl's integration formula the joint density of $(\theta_1, \dots, \theta_G)$ on $[0,\pi]^G$ is

$$\rho(\theta) = C_G \prod_{i<j}(\cos\theta_i - \cos\theta_j)^2 \prod_{i=1}^G \sin^2\theta_i .$$

**Step 1 (Weyl denominator, type $C_G$).** $\displaystyle \prod_{i<j}(\cos\theta_i - \cos\theta_j)\prod_i \sin\theta_i = c_G \det\big[\sin(k\theta_i)\big]_{i,k=1}^{G}$ with $c_G = \pm 2^{-G(G-1)/2} \ne 0$.
*Proof.* Both sides are antisymmetric under permutations of the $\theta_i$ and odd under each $\theta_i \mapsto -\theta_i$; $\det[\sin k\theta_i] = \det[(e^{ik\theta_i} - e^{-ik\theta_i})/2i]$ is the alternant $\sum_{w \in W(C_G)}\mathrm{sgn}(w)\,e^{i\,w(\rho)\cdot\theta}$, $\rho = (G, \dots, 1)$, and the Weyl denominator formula for $C_G$ (or a direct induction on $G$: expand the determinant along the last column, note that $\sin(G\theta) = \sin\theta\cdot U_{G-1}(\cos\theta)$ with $U_{G-1}$ the Chebyshev polynomial of degree $G-1$ and leading coefficient $2^{G-1}$, and use the Vandermonde determinant in the variables $\cos\theta_i$) gives the identity; numerically the ratio is constant to $10^{-12}$ for $G \le 5$ (`check.py`). $\square$

Hence $\rho(\theta) = C_G c_G^2 \big(\det[\sin k\theta_i]\big)^2 = C_G c_G^2 \sum_{\sigma, \tau \in S_G}\mathrm{sgn}(\sigma\tau)\prod_{i=1}^G \sin(\sigma(i)\theta_i)\sin(\tau(i)\theta_i)$, and

$$\sin(a\theta)\sin(b\theta) = \tfrac12\big[\cos((a-b)\theta) - \cos((a+b)\theta)\big], \qquad 1 \le a, b \le G .$$

So $\rho$ is a finite sum of products $\prod_i \cos(m_i\theta_i)$ with every $m_i \in \{|\sigma(i) - \tau(i)|,\ \sigma(i) + \tau(i)\}$, in particular $0 \le m_i \le 2G$, and $m_i = 2G$ only when $\sigma(i) = \tau(i) = G$. **(F)**

**Step 2 (orthogonality).** On $[0,\pi]$, $\int_0^\pi \cos(m\theta)\cos(m'\theta)\,d\theta = 0$ for integers $m \ne m'$, $m, m' \ge 0$.

**Step 3.** $(\mathrm{tr}\,U^n)^2 = \sum_j 4\cos^2(n\theta_j) + \sum_{j \ne l} 4\cos(n\theta_j)\cos(n\theta_l) = 2G + \sum_j 2\cos(2n\theta_j) + \sum_{j\ne l}4\cos(n\theta_j)\cos(n\theta_l)$.

*Diagonal term.* $\int \cos(2n\theta_j)\rho\,d\theta$: by (F) and Step 2 each monomial of $\rho$ integrates to zero unless $m_j = 2n$; since $m_j \le 2G$, this needs $2n \le 2G$. For $n > G$ the term vanishes.

*Cross terms.* $\int \cos(n\theta_j)\cos(n\theta_l)\rho\,d\theta$ ($j \ne l$): nonzero only if some monomial has $m_j = n$ and $m_l = n$ simultaneously. If $n > 2G$ this is impossible since $m_i \le 2G$. If $n = 2G$ it needs $\sigma(j) = \tau(j) = G$ and $\sigma(l) = \tau(l) = G$, impossible for a permutation $\sigma$ with $j \ne l$. So the cross terms vanish for $n \ge 2G$.

Since $\int\rho = 1$, $\mathbb E[(\mathrm{tr}\,U^n)^2] = 2G$ for all $n \ge 2G$ (and $G \ge 1$, so $n \ge 2G > G$ covers the diagonal term). $\blacksquare$

**Below the threshold.** For $G < n < 2G$ the diagonal term still vanishes, but cross terms with $m_j = m_l = n = a + b$ ($a \ne b \le G$) or $n = |a - b|$ survive; for $n \le G$ both kinds contribute. The Weyl-integral values (`check.log`): $USp(8)$: $n = 1..13 \mapsto 1, 3, 3, 5, 4, 6, 6, 8, 8, 8, 8, 8, 8$; $USp(6)$: $1, 3, 3, 4, 4, 6, 6, \dots$; $USp(4)$: $1, 3, 2, 4, 4, \dots$; $USp(2)$: $1, 2, 2, \dots$. For $n \le G$ these agree with Diaconis–Shahshahani: $\mathbb E[(\mathrm{tr}\,U^n)^2] = n + \eta_n$ ($\eta_n = 1$ for even $n$, $0$ for odd): $USp(8)$, $n = 1..4$: $1, 3, 3, 5$ ✓. Between $G$ and $2G$ the values are $2G - 2\lfloor (2G - n + 1)/2 \rfloor$-like steps ($USp(8)$: $4, 6, 6$ at $n = 5, 6, 7$); we do not need them.

**Interpretation.** For $n \ge 2G$ the $2G$ eigenvalues of $U^n$ have the pair correlation of $G$ independent uniform conjugate pairs (Rains' theorem for high powers): the variance of $\mathrm{tr}\,U^n$ is the number of eigenvalues. This is the symplectic analogue of $\mathbb E_{U(N)}|\mathrm{tr}\,U^n|^2 = \min(n, N)$.

Status: proved (Steps 1–3; Step 1 is the classical type-$C$ denominator identity, also verified numerically), checked numerically for $G \le 4$, $n \le 2G + 5$ (`check.py`, `check.log`).
