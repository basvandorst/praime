# gapH111: the mixed case of Theorem L. Sparse lattice pieces as free endpoints: the mean over $Y$ is trivial, the deterministic ranges are $p \le Y^{1/18}$ (exponent pairs) and $p \ge Y^{2/3}/M$ (line count), and the middle range for every $Y$ is a Weyl-sum problem whose adversary is Poisson in the data

Loops 749–754, 22:44 UTC, 25 Dec 2026. Files: `THEOREM.md` (this), `hits.py`, `hits_1e8.json`, `hits_1e10.json`. Context: [h110](../h110/THEOREM.md) (Theorem L, Proposition S, the open mixed case), [h105](../h105/THEOREM.md), [h107](../h107/REPORT.md).

## 1. Formalisation of the mixed case

Pieces $Q_i \cap (\Lambda_i + v_i)$, $\Lambda_i$ with Hermite basis $(g_i, s_i), (0, p_i)$; the coset meets the columns $x \equiv x_i \pmod{g_i}$ and there has the heights $y \equiv y_i + s_i\,(x - x_i)/g_i \pmod{p_i}$. Fix $P_0$ and call a piece **dense** if $p_i \le P_0$, **sparse** otherwise. Let $r_x^{\rm d}$ be the cyclotomic rank (h110, Lemma C1) of the dense periods active at column $x$, $\tau := \max_x r_x^{\rm d} + 1 \le P_0(P_0 + 1)/2 + 1$, and $\sigma = \tau + 2$.

**Lemma 1 (column lemma with sparse teeth; proved).** At every column $x$ of the band one of the following holds: (a) some edge of some piece (dense or sparse) has a cut height within $\tau + 1$ of $Y_x = \lfloor Y/x\rfloor$, so its line satisfies $|\ell(x) - Y/x| \le \tau + 2 = \sigma$; (b) some sparse coset has a point $(x, y)$ with $|y - Y_x| \le \tau$ (a **free tooth**). *Proof.* If (b) fails, every sparse comb is zero on $[Y_x - \tau, Y_x + \tau]$ and the identity on the stretch between the nearest cut heights involves the dense combs alone; Lemma C2 of h110 gives a cut height within $r_x^{\rm d} + 1 \le \tau + 1$. $\square$

Columns of type (b) are **free**; let $F(Y) = \sum_{x\ {\rm free}}w(x)$, $w(x) = \min(1, \sqrt Y/(\sqrt\sigma\,x^{3/2}))$, and $W = \sum_{z < x \le A}w(x) \ge (2 - o(1))Y^{1/3}/\sqrt\sigma$ for $z = Y^{1/3}$. Lemma 2 of h105 with slack $\sigma$ (each edge carries weight $\le 18$ over the columns of type (a) it serves) gives

$$E \ \ge\ \frac{W - F(Y)}{18}. \qquad (1)$$

Since every sparse piece costs at least one edge, also $E \ge n_s$. For a coset $C$ let $N_C(Y) = \sum_{x \in C\text{-columns}}w(x)\,\mathbf 1[\exists\,y \in C_x : |y - Y_x| \le \tau]$ be its **weighted hits**. Then $F(Y) \le \sum_{i\ {\rm sparse}}N_{C_i}(Y)$, and with $\Phi(Y) := \sup_C N_C(Y)$ over all cosets of vertical period $> P_0$:

$$E \ \ge\ \min\Bigl(\frac W{36},\ \frac{W}{2\,\Phi(Y)}\Bigr) \ \ge\ \frac{W}{2\max(18, \Phi(Y))}. \qquad (2)$$

(If $n_s \ge W/36$ the first bound; else $F \le n_s\Phi < W\Phi/36$, and if $\Phi \le 18$ then $F \le W/2$ and (1) gives $E \ge W/36$; if $\Phi > 18$, $F \le W/2$ once $n_s \le W/(2\Phi)$, else $E \ge n_s \ge W/(2\Phi)$.) **Everything below is about $\Phi(Y)$**: the best a single sparse coset can do.

## 2. The mean over $Y$ (proved, deterministic in form)

**Lemma M.** For every coset $C$ (period $p$, spacing $g$, any slope and offsets) and every $Y_0$,
$$\frac1{Y_0}\sum_{Y_0 \le Y < 2Y_0}N_C(Y) \ \le\ (2\tau + 1)\Bigl(\frac{W_C}{p} + \frac{2}{g}\Bigr), \qquad W_C = \sum_{x \in C\text{-columns}}w(x) \le \frac{W}{g} + 1 .$$
*Proof.* For fixed $x$ and residue $c$, $\lfloor Y/x\rfloor \equiv c \pmod p$ holds for $Y$ in blocks of $x$ consecutive integers, one block per $xp$ consecutive $Y$; in $[Y_0, 2Y_0)$ at most $Y_0/p + x$ such $Y$. The tooth condition at column $x$ allows $2\tau + 1$ residues. Sum over the $C$-columns with weights $w(x) \le 1$ and use $\sum_{x \le A}x \le A^2 \le 2Y_0 \cdot$ (per class $1/g$). $\square$

So on average $N_C \le (2\tau + 1)(W/(gp) + 3/g)$: a sparse coset serves on average $\ll \tau W/p$ of the weight, and the adversary needs $n_s \gg p/\tau$ pieces, i.e. $E \gg p/\tau$, consistent with Proposition S of h110 at the top of the range.

## 3. Deterministic bounds on $\Phi(Y)$ (Theorem L$''$)

**(i) Large periods, $p \ge Y^{2/3}/M$ (proved).** The heights of the band lie in $[0, Y/z] = [0, Y^{2/3}]$, so a coset of period $p$ meets the band in at most $Y^{2/3}/p + 2 \le M + 2$ lines $y = (s/g)(x - x_i) + y_i + kp$. A free tooth at $x$ means one of these lines passes within $\tau + 1$ of $(x, Y_x)$, hence within $\tau + 2 = \sigma$ of $Y/x$: Lemma 2 of h105 with slack $\sigma$ and the weight $w$ gives $\le 18$ per line. So $N_C \le 18(M + 2)$ and, by (2), $E \ge W/(36(M + 2)) \ge Y^{1/3}/(18(M + 2)\sqrt\sigma)$.

**(ii) Small periods (proved modulo the exponent pair, recalled).** Fix a dyadic block $x \sim X$ inside the band and a coset with $g = 1$ (general $g$: replace $X$ by $X/g$). The free teeth are the $x$ with $\|\varphi(x)\|_{p\mathbb Z} \le \tau + 1$, $\varphi(x) = Y/x - \alpha x - \beta$, i.e. $\{\varphi(x)/p\}$ in a window of length $(2\tau + 2)/p$. Erdős–Turán with $K$ harmonics: hits $\le (2\tau + 3)X/p + X/K + \sum_{k \le K}|S_k|/k$, $S_k = \sum_{x \sim X}e(k\varphi(x)/p)$ (the linear part of $\varphi$ is harmless for the exponential sum of $kY/(xp)$ after it is absorbed into the exponent pair statement for $f(x) = kY/(xp)$ plus a linear term, which leaves the derivatives of order $\ge 2$ unchanged). With $f' \asymp F/X$, $F = kY/(Xp)$, an exponent pair $(\kappa, \lambda)$ gives $|S_k| \ll (F/X)^\kappa X^\lambda = (kY/(X^2p))^\kappa X^\lambda$, so
$$\sum_{k \le K}\frac{|S_k|}k \ll \Bigl(\frac{KY}{X^2p}\Bigr)^{\kappa}X^\lambda\cdot\frac1\kappa .$$
Take $K = p/(\tau + 1)$ (then $X/K = (\tau + 1)X/p$ is of the size of the main term). At $X = Y^{1/3}$ the error is $\ll (Y^{1/3}/\tau)^\kappa Y^{\lambda/3}/\kappa$, and it is below the main term $\tau X/p$ iff
$$p \ \ll\ \kappa\,\tau^{1 + \kappa}\,Y^{(1 - \kappa - \lambda)/3}.$$
With $(\kappa, \lambda) = (1/6, 2/3)$: $p \ll \tau^{7/6}Y^{1/18}$; with Bourgain's $(13/84, 55/84)$: $p \ll \tau^{97/84}Y^{16/252} = Y^{0.0635}$. The weights $w(X) = \sqrt Y/(\sqrt\sigma X^{3/2})$ decrease geometrically along the band, so summing the dyadic blocks costs a constant. Hence for all sparse periods $p \le c\,\tau^{7/6}Y^{1/18}$: $N_C \ll \tau W/p \le 18$ once $P_0 \gg \tau$, and (2) gives $E \gg Y^{1/3}/\sqrt\sigma$.

**Theorem L$''$ (deterministic).** If every sparse period satisfies $p \le c\,\tau^{7/6}Y^{1/18}$ or $p \ge Y^{2/3}/M$, then $E \ge c'\,Y^{1/3}/((M + 2)\sqrt\sigma)$ for every $Y > 4096$ (exact or mod 2). *Label:* proved modulo the exponent pair $(1/6, 2/3)$, which is classical (van der Corput, recalled with high confidence); the constant $c$ is not tracked.

**Why the deterministic range stops there.** The exponent pair bound is far from the truth: the brief's second-derivative estimate gives hits $\ll (Y/p)^{1/3} + \sqrt p$ at $X = Y^{1/3}$ against the true $\approx 2\tau X/p$; the shortfall is $p^{1/3}$. The sums $S_k$ are the sums of the Dirichlet divisor problem with the twist $k/p$; a bound $S_k \ll X^{1/2 + \varepsilon}$ for all $k \le p$ (the exponent-pair conjecture $(\varepsilon, 1/2 + \varepsilon)$) would give $p \le Y^{1/6 - \varepsilon}$, still not the whole middle range. A different idea is needed for $Y^{1/6} \le p \le Y^{2/3 - \varepsilon}$; the geometric route (count the crossings of the curve with the $Y^{2/3}/p$ parallel lattice lines) fails because a transversal crossing with slope difference $> 2\tau + 2$ may or may not capture an integer $x$, and the deterministic bound is one per crossing, $\asymp Y^{2/3}/p$ in all, against the true $\asymp \tau Y^{1/3}/p$.

## 4. Almost every $Y$ (Theorem L$'$): what is proved, what is conditional

The natural statement is: for all but $O(Y_0^{1 - \delta})$ of the $Y \in [Y_0, 2Y_0]$, $\Phi(Y) \le C$, hence $E \ge W/(2\max(18, C))$ **for every representation**, lattice pieces of any index allowed. This needs a tail bound for $N_C(Y)$ uniform over the $\le Y^{7/3}$ cosets that matter (periods $\le Y^{2/3}$, spacings $\le A$, residues), i.e. $\Pr_Y(N_C \ge C) \le Y^{-3}$: a high-moment or exponential-moment statement. What this note establishes:

- **Mean (proved):** Lemma M, uniform in the coset; by Markov, for each fixed coset $\Pr_Y(N_C \ge \lambda(2\tau + 1)(W/(gp) + 3/g)) \le 1/\lambda$. This is Theorem L$'$ for any adversary whose sparse cosets are chosen from a family of $o(\lambda)$ cosets fixed before $Y$ is seen: proved, but not the adaptive adversary.
- **Variance (derived):** $N_C(Y) = \sum_x\xi_x(Y)$ with $\xi_x$ depending on $Y \bmod xp$. Two columns $x, x' = (a/b)x$ (lowest terms) have $\lfloor Y/x\rfloor$ and $\lfloor Y/x'\rfloor$ linked by $\lfloor Y/x\rfloor \approx (a/b)\lfloor Y/x'\rfloor$, so a tooth at $x'$ pins the residue at $x$ to about $b$ candidates out of $p$: covariance $\asymp (\tau/p)/b$. Summing over the $\asymp X/b$ pairs with ratio $a/b$ in a dyadic block and over $b \le X$: $\mathrm{Var} \ll (\tau X/p)\log X = \mathbb E N\cdot\log X$. Chebyshev then gives tails $1/\lambda^2$ per coset, not $Y^{-3}$.
- **Hypothesis H$_m$ (stated):** $\mathbb E_Y(N_C - \mathbb E N_C)^{2m} \le (C_0\,m\,\log Y\cdot\max(\mathbb E N_C, 1))^m$ for $m \le 4\log Y$, uniformly in $C$. Under H$_m$ (Poisson-type moments), Markov at $m = 4\log Y$ gives $\Pr_Y(N_C \ge \lambda\max(\mathbb E N_C, \log^2 Y)) \le e^{-c\lambda\log Y}$, the union over $Y^{7/3}$ cosets closes for $\lambda \ge C$, and **Theorem L$'$ follows: for all but $O(Y_0^{1 - \delta})$ values of $Y$, every lattice-restricted piecewise-linear representation has $E \gg Y^{1/3}/(\sqrt\sigma\,\log^2 Y)$** (the $\log^2$ from the floor $\max(\mathbb EN, \log^2 Y)$ in the tail; with $P_0 \ge \tau\log^2 Y$ the floor is not needed). *Label:* conditional on H$_m$; the $2m$-th moment is an $m$-point correlation of $\lfloor Y/x_i\rfloor \bmod p$ over $Y$, governed by the rational dependencies among the $x_i$ as in the variance computation; it is of the same kind as the moment bounds of the hull variance (log section 133) but for a far simpler function, and may be provable by the block structure of $Y \bmod \mathrm{lcm}$; not done here.

**Open for every $Y$:** the middle range $c\tau^{7/6}Y^{1/18} < p < Y^{2/3}/M$. The exact statement needed is $\Phi(Y) \le C$, i.e. no single coset of period $p$ in that range has more than $C\,p/\tau$ times its share of free teeth, for the given $Y$.

## 5. Numerics (`hits.py`; $X = Y^{1/3}$, columns $[X, 2X]$, $\tau \in \{0, 2\}$, $g = 1$)

**(A) Random cosets** ($\alpha = 0$ or random, 20 random $\beta$): means equal the expected $(2\tau + 1)X/p$ within sampling error at every $p \in \{7, 31, 101, 1009, 10007\}$ and both $Y$ (json).

**(B) The adversary's best coset**: $\max$ over all $(\alpha, \beta) \in \mathbb Z_p^2$ of the hits (so $p^2$ cosets; at $p = 1009$ about $10^6$).

| $Y$ | $p$ | $\tau$ | expected $(2\tau+1)X/p$ | max over $(\alpha, \beta)$ | ratio |
|---|---|---|---|---|---|
| $10^8$ | 7 | 0 | 66.4 | 89 | 1.34 |
| $10^8$ | 31 | 0 | 15.0 | 27 | 1.80 |
| $10^8$ | 101 | 0 | 4.6 | 14 | 3.04 |
| $10^8$ | 1009 | 0 | 0.46 | 6 | 13.0 |
| $10^8$ | 1009 | 2 | 2.30 | 18 | 7.8 |
| $10^{10}$ | 7 | 0 | 308 | 343 | 1.11 |
| $10^{10}$ | 31 | 0 | 69.5 | 94 | 1.35 |
| $10^{10}$ | 101 | 0 | 21.3 | 44 | 2.06 |
| $10^{10}$ | 1009 | 0 | 2.14 | 13 | 6.1 |
| $10^{10}$ | 1009 | 2 | 10.7 | 31 | 2.9 |

The maxima are what the maximum of $p^2$ Poisson variables of the stated mean would give (e.g. mean $2.1$, $10^6$ trials: expected max about $13$; mean $69.5$: about $69.5 + 4\sqrt{69.5} = 103$ against $94$). The best coset for the given $Y$ has no structural advantage over a random one: $\Phi(Y) \approx \mathbb EN + O(\sqrt{\mathbb EN\,\log(p^2)}) + O(\log p)$ in the data, consistent with H$_m$.

**(C) Over $Y$** (400 random $Y' \in [Y, 2Y]$, fixed coset): mean equals $X/p$; $\mathrm{Var}/\mathrm{mean} = 1.43, 2.48, 2.30$ ($10^8$) and $1.61, 2.61, 2.57$ ($10^{10}$) for $\alpha = 0$ at $p = 31, 1009, 10007$, against $0.97, 0.94, 0.97$ and $0.82, 1.17, 0.96$ for $\alpha = 3$: the horizontal coset ($\alpha = 0$) carries the rational-ratio correlations of the variance computation ($x' = 2x$ links $\lfloor Y/x\rfloor$ to $2\lfloor Y/2x\rfloor + \{0, 1\}$ exactly when $\alpha = 0$), a sloped coset is Poisson. Maxima over the 400 $Y$: $32, 10, 5$ at $\alpha = 0$ against means $15, 0.5, 0.06$ (Poisson-tail sized).

## 6. Labels

| statement | label |
|---|---|
| Lemma 1 (free teeth are the only edge-free separators); bound (2) through $\Phi(Y)$ | proved |
| Lemma M: mean of $N_C$ over $Y$ is $\le (2\tau + 1)(W_C/p + 2/g)$, every coset | proved |
| Theorem L$''$ (i): periods $\ge Y^{2/3}/M$ cost $E \ge Y^{1/3}/(18(M+2)\sqrt\sigma)$ | proved |
| Theorem L$''$ (ii): periods $\le c\tau^{7/6}Y^{1/18}$ (or $Y^{0.063}$ with Bourgain's pair) | proved modulo the exponent pair (recalled) |
| variance $\ll \mathbb EN\log X$ by rational-ratio pairs | derived; measured $\mathrm{Var}/\mathrm{mean}$ $1.4$–$2.6$ ($\alpha = 0$), $0.8$–$1.2$ (sloped) |
| Theorem L$'$ (almost every $Y$, adaptive adversary) | conditional on H$_m$ (Poisson-type moments of $N_C$ over $Y$) |
| adversary's best coset is Poisson-sized: $\Phi(Y) \approx \mathbb EN + O(\sqrt{\mathbb EN\log p})$ | computed (two $Y$, four $p$, $p^2$ cosets each) |
| every $Y$, $Y^{1/18} < p < Y^{2/3}$ | open |
