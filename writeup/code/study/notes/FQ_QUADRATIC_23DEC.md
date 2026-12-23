# The variance deficit of real-character sums over irreducibles in $\mathbb F_q[t]$: exact identity, cutoff theorem, tables (23 December 2026, night)

> **In short:** The $\mathbb Z$ finding of [KNOTS_23DEC.md](KNOTS_23DEC.md) (sums of a real character over the primes up to $P$ have variance below the random walk when the conductor lies between $P$ and about $P^{2.5}$, and not for cubic characters) has an exact twin in $\mathbb F_q[t]$. For $g$ monic squarefree of degree $d$ and $S_g(n) = \sum_{f \text{ irreducible}, \deg f = n}(f/g)$, the average of $S_g(n)^2$ over $g$ equals the diagonal plus $\sum_{f \ne f'}\sum_{k \ge 0}(k+1)\,[c_{d-2nk}(ff') - q\,c_{d-2nk-2}(ff')]$, where $c_j(ff')$ is the $j$-th coefficient of the $L$-polynomial of the quadratic character of conductor $ff'$ (proved: reciprocity plus $\sum_g \mu^2(g)\chi(g)u^{\deg g} = L(u,\chi)/L(u^2,\chi^2)$). Since $c_j = 0$ for $j \ge 2n$, the off-diagonal vanishes up to terms bounded by $(4/n)\binom{2n-1}{d-2n}q^{-d/2}/(1 - 1/q)$ once $d \ge 2n+2$: the deficit is confined to conductors of degree $d \le 2n+1$, i.e. below the square of the prime range (theorem). Exact tables ($q = 3$, $n \le 5$, $d \le 8$) and Monte Carlo ($n = 5, 6, 7$, $d$ to $2.6n$) show $V' = 1$ beyond the cutoff and a deficit $1 - V' \approx 1/(n\ln q)$ ($0.7$–$1.2$ in units of $1/(n\ln q)$) for $n + 2 \le d \le 2n$, the twin of the $\mathbb Z$ law $1 - g = c(u)/\ln P$. Below the cutoff the deficit is derived at leading order: the functional equation turns $c_d - q\,c_{d-2}$ into low coefficients of $L^{\ast}$, whose means over the pairs are fixed by the distribution of the irreducibles of degree $n$ modulo polynomials of degree $\le 2n+1-d$; with perfect equidistribution, $1 - V' = (I_n - 1)/q^n \approx 1/n$ for $n+3 \le d \le 2n$ (flat), $V' - 1 = I_n(I_n-1)q^n/D \approx 1/(n(q-1))$ at $d = 2n+1$, and $0$ beyond. Against the exact rationals: $0.7308$ vs $0.7308$ at $(3,5)$, $0.7875$ vs $0.7875$ at $(4,7)$, $1.1058$ vs $1.1059$ at $(4,9)$, and within $0.005$–$0.02$ elsewhere ($0.07$ at $d = n+2$, where the dual moduli reach degree $n-1$). In $\mathbb Z$ the leading term reads $1 - g \approx \pi(P)/P = 1/\ln P$, which is the integrated Legendre-set deficit $1.00/\ln P$; the $u$-dependence of $c(u)$ is the correction from the variance of primes in progressions to the dual moduli $\le P^{2-u}$, not yet computed.

Labels: proved, computed, heuristic, classical (from memory). Code in [fq_quadratic/](../fq_quadratic/): `fqvar.py` (exact enumeration with checks: reciprocity, Euler criterion, orthogonality), `fqvar_mc.py` (uniform sampling of squarefree $g$), `fqvar_exact_n4.py`. Logs next to the code.

## 1. Definitions

$q$ odd prime. Monic $f, g \in \mathbb F_q[t]$. $(f/P) = f^{(|P|-1)/2} \bmod P \in \{\pm1\}$ for $P$ irreducible, $|P| = q^{\deg P}$; $(f/g) = \prod_{P \mid g}(f/P)^{v_P(g)}$. Reciprocity (classical): $(f/g)(g/f) = (-1)^{\frac{q-1}{2}\deg f\deg g}$ for coprime monic $f, g$. $I_n$ = number of monic irreducibles of degree $n$; $I_n(g)$ = those coprime to $g$.

$$S_g(n) = \sum_{\deg f = n,\ f \text{ irr}} (f/g), \qquad V(q;n,d) = \frac{\langle S_g(n)^2\rangle_{g}}{I_n}, \qquad V'(q;n,d) = \frac{\sum_g S_g(n)^2}{\sum_g I_n(g)},$$

$g$ over monic squarefree of degree $d$. $V'$ removes the trivial factor from $g$ sharing a factor with $f$ (for $n \ge 5$, $q = 3$ it is below $0.5$ %); fair signs give $V = V' = 1$.

Dictionary with $\mathbb Z$: $\ln P \leftrightarrow n\ln q$, $\ln m \leftrightarrow d\ln q$, $u = \ln m/\ln P \leftrightarrow d/n$.

## 2. The identity (proved)

$$\sum_{g} S_g(n)^2 = \underbrace{\sum_{g} I_n(g)}_{D(n,d)} + \sum_{f \ne f'}\ \sum_{g}(ff'/g).$$

For $f \ne f'$ irreducible of degree $n$, $ff'$ has even degree $2n$, so reciprocity gives $(ff'/g) = (g/ff') = \chi(g)$ with $\chi$ the quadratic character modulo $ff'$ (primitive, even). Then

$$\sum_{\deg g = d}\mu^2(g)\chi(g) = [u^d]\ \frac{L(u,\chi)}{L(u^2,\chi^2)}, \qquad L(u^2,\chi^2) = L(u^2,\chi_0) = \frac{(1-u^{2n})^2}{1-qu^2},$$

because $\mu^2(g) = \sum_{k^2 \mid g}\mu(k)$ and $\chi^2 = \chi_0$ is the principal character modulo $ff'$ (zeta of $\mathbb F_q[t]$, $1/(1-qu)$, with the two Euler factors at $f, f'$ removed). Hence, with $c_j(ff') = [u^j]L(u,\chi) = \sum_{\deg h = j}\chi(h)$,

$$\sum_{g}(ff'/g) = \sum_{k \ge 0}(k+1)\left[c_{d-2nk}(ff') - q\,c_{d-2nk-2}(ff')\right].\tag{1}$$

$L(u,\chi)$ is a polynomial of degree $2n-1$ (Weil): $c_j = 0$ for $j \ge 2n$, $c_0 = 1$, and $|c_j| \le \binom{2n-1}{j}q^{j/2}$ (inverse roots of modulus $\sqrt q$, one of them $1$).

Check against the exact table: $n = 1$, $d = 4$, $q = 3$: (1) gives $3 - 2q = -3$ per ordered pair, 6 pairs, $-18$; $D = 3\cdot(54 - 14) = 120$; $V = 102/(54\cdot3) = 17/27$, the enumerated value.

## 3. Cutoff theorem (proved)

For $d \ge 2n+2$ the $k = 0$ term of (1) vanishes ($d, d-2 \ge 2n$), and the $k \ge 1$ terms are bounded by Weil. With $D(n,d) \ge I_n\,q^{d}(1-1/q)(1 - q^{-n})$:

$$|V'(q;n,d) - 1| \le \frac{\sum_{f\ne f'}\sum_{k\ge1}(k+1)\big(|c_{d-2nk}| + q|c_{d-2nk-2}|\big)}{D} \le \frac{4}{n}\,\frac{\binom{2n-1}{d-2n}\,q^{-d/2}}{(1-1/q)(1-q^{-n})}\,(1 + o(1)),$$

using $I_n \le q^n/n$ and that the $k = 1$ term dominates. So the off-diagonal is exponentially small in $d$ beyond $2n+2$: **for conductors beyond $q^2$ times the square of the prime range the variance is the random-walk value.** (Computed check: $V'(3;3,8) = 1.000$, $V'(3;2,6) = V'(3;2,7) = V'(3;2,8) = 1.000$; the raw $V$ differ from 1 only by the coprimality factor.) For $q = 3$ the bound is weak at $d = 2n+2$ because of the binomial; the exact means of the coefficients (symplectic equidistribution gives $\langle c_{2j}\rangle \approx q^j$, which cancels between $c_{d-2n}$ and $q\,c_{d-2n-2}$) make the actual value much smaller, as the tables show.

Below the cutoff ($d \le 2n - 1$) only $k = 0$ survives: the off-diagonal is $\sum_{f\ne f'}[c_d(ff') - q\,c_{d-2}(ff')]$, a first moment of $L$-coefficients over the family of curves $y^2 = ff'$. By reciprocity it equals $W(d) - qW(d-2)$ with $W(j) = \sum_{\deg h = j}[T_h^2 - I_n(h)]$, $T_h = \sum_f (f/h)$ over all monic $h$ (not only squarefree): the identity is self-dual and does not evaluate the deficit; it locates it.

## 4. Exact table, $q = 3$ (computed; `q3_table.log`)

$V(3;n,d)$, exact rationals; $I_n = 3, 3, 8, 18, 48$ for $n = 1..5$.

| $n \backslash d$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| 3 | 0 | 0 | 19/18 | 19/18 | 19/27 | 55/81 | 265/243 | 701/729 |
| 4 | 2/9 | 2/9 | 22/27 | 139/162 | 139/162 | 205/243 | 7/9 | 1687/2187 |
| 5 | 0 | 0 | 1/3 | 1/3 | 19/18 | 19/18 | 22/27 | 22/27 |

Readings: $d \le n-1$ is the orthogonality regime ($V$ small, the irreducibles equidistribute modulo $g$); at $d = n, n+1$ a value above 1 ($19/18$ at $(3,3), (3,4), (5,5), (5,6)$: the mean $\langle S\rangle$ is nonzero there, the prime-square term); for $n+2 \le d \le 2n+1$ values of $0.70$–$0.86$; at $d = 2n+2$ back to $1$ up to the coprimality factor ($(3,8)$: $701/729 = 0.9616$ against the coprimality fraction $0.9616$). Equalities $V(n,d) = V(n,d+1)$ at $(3,3),(4,4),(5,5),(5,7)$ come from (1): for odd $d - n$ the $c_d - qc_{d-2}$ term has the same mean as at $d+1$ (not derived in general).

## 5. Monte Carlo, $q = 3$, larger $n$ (computed; `mc_q3_n*.log`)

$V$ from 3000–4000 uniform squarefree $g$ per $d$ (standard errors $0.017$–$0.024$; the coprimality factor is below $0.002$ here).

| $n$ | $d$ | $u = d/n$ | $V$ | $(1-V)\,n\ln q$ |
|---|---|---|---|---|
| 6 | 7 | 1.17 | $0.893 \pm 0.017$ | 0.71 |
| 6 | 8 | 1.33 | $0.857 \pm 0.017$ | 0.94 |
| 6 | 9 | 1.50 | $0.859 \pm 0.018$ | 0.93 |
| 6 | 12 | 2.00 | $0.821 \pm 0.018$ | 1.18 |
| 6 | 15 | 2.50 | $0.991 \pm 0.022$ | 0.06 |
| 7 | 8 | 1.14 | $1.042 \pm 0.022$ (mean $S = -5.4$, bias$^2$ = 0.09) | $-0.32$ |
| 7 | 9 | 1.29 | $0.897 \pm 0.022$ | 0.79 |
| 7 | 11 | 1.57 | $0.840 \pm 0.021$ | 1.23 |
| 7 | 14 | 2.00 | $0.855 \pm 0.022$ | 1.12 |
| 7 | 18 | 2.57 | $0.967 \pm 0.024$ | 0.25 |

So in $\mathbb F_q[t]$: a deficit of $0.10$–$0.18$ for $n+2 \le d \le 2n$, i.e. $(1 - V)\,n\ln q = 0.7$–$1.2$, roughly flat in $u$; none at $d \ge 2n+2$ (theorem). In $\mathbb Z$ at $\ln P = 10.75$: $(1-g)\ln P = 2.7, 1.8, 0.5, 0.85, 0.46, 0$ at $u = 1.3, 1.6, 1.9, 2.2, 2.4, 3.0$. Same structure (deficit between the prime range and the square of it, scale $1/\ln(\text{prime size})$), different profile; the frozen "universality" prediction that the $\mathbb Z$ profile $c(u)$ transfers with $\ln P \to n\ln q$ **failed** (it predicted $V = 0.59$–$0.75$ at $u \le 1.6$ against $0.84$–$0.90$). The $\mathbb F_q[t]$ deficit is about $1/(n\ln q)$, the $\mathbb Z$ one $1$–$3$ times $1/\ln P$ and $u$-dependent.

## 6. What is proved, what is open

- Proved: identity (1); the cutoff $d \ge 2n+2$ with the explicit Weil bound; $V' = 1$ exactly at $(2, 6..8)$ and to $10^{-3}$ at $(3, 8)$ by enumeration.
- Computed: the tables; the deficit for $n+2 \le d \le 2n$ at $q = 3$.
- Open (the theorem we want): the first moment $\sum_{f \ne f'}[c_d(ff') - q\,c_{d-2}(ff')]$ over pairs of irreducibles, for $n+2 \le d \le 2n-1$, at fixed $q$. In the $q \to \infty$ limit (Katz–Sarnak for the family $y^2 = ff'$, symplectic of genus $n-1$) the two terms cancel at leading order ($\langle c_{2j}\rangle \to q^j$), so the deficit is a fixed-$q$ term, like the $1/\ln P$ term in $\mathbb Z$. Rudnick's exact evaluation of the first moment of traces over the full hyperelliptic ensemble is the model for the computation; the family here is the thin one with both factors irreducible of the same degree.
- Prediction for $\mathbb Z$ from the cutoff (heuristic): the deficit should end at $m \approx C\,P^2$ with $C$ of order the square of a typical small prime factor scale, smeared by the spread of prime sizes; the measured end between $u = 2.4$ and $3$ is consistent.

## 7. Leading-order derivation below the cutoff (proved modulo the equidistribution input; `predict.py`, `predict.log`)

Write $L(u,\chi_{ff'}) = (1-u)L^{\ast}(u)$ with $L^{\ast}$ of degree $2n-2$ and the functional equation $c^{\ast}_{2n-2-j} = q^{\,n-1-j}c^{\ast}_j$, $c^{\ast}_j = \sum_{i \le j}c_i$. For $n+2 \le d \le 2n+1$ only $k = 0$ (and $k = 1$ with $c_0 = 1$ when $d - 2n \in \{0, 1\}$) survives in (1), and the functional equation expresses $c_d - q\,c_{d-2}$ through $c^{\ast}_j$ with $j \le 2n+1-d$, i.e. through character sums over $h$ of degree $i \le 2n+1-d$:

$$\sum_{f \ne f'}c_i(ff') = \sum_{\deg h = i}\big[T_h^2 - I_n(h)\big],\qquad T_h = \sum_{f}(f/h).$$

If the irreducibles of degree $n$ are equidistributed among the residue classes modulo every $h$ of degree $i \le 2n+1-d$ ($T_h = 0$ for non-square $h$, $T_h = I_n$ for square $h$), then $\langle c_i\rangle = q^{i/2}[i\ \text{even}] - (q^i - q^{i/2}[i\ \text{even}])/(I_n - 1)$. Inserting this in (1) gives, with $D \approx I_n\,q^d(1-1/q)$:

- $d = 2n+1$: $\sum_g(ff'/g) = -q\,c_{2n-1} = q^n$ exactly (top coefficient), so $V' = 1 + I_n(I_n-1)q^n/D$: **exact**, no equidistribution needed. $q = 3$: $1.1058$ predicted, $1.1059$ enumerated at $n = 4$; $1.097$ vs $1.088 \pm 0.023$ at $n = 5$.
- $d = 2n$: $-q^n + q^{n-1}c^{\ast}_1 + 2$ per pair, $V' - 1 \approx -(I_n - 1)/q^n$.
- $n + 3 \le d \le 2n - 1$: the leading terms telescope to $-q^{d-n-1}(1 - 1/q)$ per pair, again $V' - 1 \approx -(I_n-1)/q^n \approx -1/n$, **flat in $d$**.

| $(n, d)$ | predicted $V'$ | enumerated or MC $V'$ |
|---|---|---|
| (3,5) | 0.7308 | 0.7308 (exact) |
| (3,6) | 0.7030 | 0.7051 (exact) |
| (3,7) | 1.1303 | 1.1325 (exact) |
| (4,6) | 0.7875 | 0.8542 (exact; $d = n+2$, dual degree $n-1$) |
| (4,7) | 0.7875 | 0.7875 (exact) |
| (4,8) | 0.7766 | 0.7810 (exact) |
| (4,9) | 1.1058 | 1.1059 (exact) |
| (5,7), (5,8) | 0.8058 | 0.8182 (exact) |
| (5,9), (5,10), (5,11) | 0.806, 0.802, 1.097 | $0.828, 0.789, 1.088$ ($\pm 0.02$) |
| (6,8), (6,9), (6,12) | 0.842, 0.842, 0.841 | $0.858, 0.860, 0.822$ ($\pm 0.018$) |
| (7,9), (7,11), (7,14) | 0.858, 0.858, 0.857 | $0.897, 0.841, 0.855$ ($\pm 0.022$) |

So the deficit below the cutoff is, at leading order, the density of irreducibles $I_n/q^n$: the variance of a real-character sum over the primes of size $P$ at a conductor between $P$ and $P^2$ is below the random walk by the density of the primes themselves. The residual differences ($0.00$–$0.02$, $0.07$ at $d = n+2$) are the failure of perfect equidistribution of the irreducibles modulo the dual moduli: the $\mathbb F_q[t]$ Hooley–Montgomery–Soundararajan variance, which grows with the dual degree $2n+1-d$, i.e. it is largest at small $d$ (small $u$). This is the mechanism behind the $u$-dependence of $c(u)$ in $\mathbb Z$ (section 5), and it is computable: it needs only characters of degree $\le 2n+1-d$.

Status: identity, cutoff and the $d = 2n+1$ value are proved; the flat $-1/n$ law is proved given the equidistribution input and checked on exact rationals; the correction term is the next computation.

## Rerun
```
cd writeup/code/study/fq_quadratic
(ulimit -v 1200000; timeout 1200 nice ../../../../.venv/bin/python3 fqvar.py 3 5 8)          # exact table, 10 min
(ulimit -v 1200000; timeout 2400 nice ../../../../.venv/bin/python3 fqvar_mc.py 3 6 4000 7,8,9,12,15)
(ulimit -v 1200000; timeout 2400 nice ../../../../.venv/bin/python3 fqvar_mc.py 3 7 3000 8,9,11,14,18)
```
