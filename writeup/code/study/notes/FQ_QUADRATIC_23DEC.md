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

## 8. Exact values from the dual side and closed forms (proved by exact computation; `exact_dual.py`, logs `dual_*.log`, `enum_q5.log`)

Identity (1) needs, for $n + 2 \le d$, only the dual sums $W(i) = \sum_{\deg h = i}[T_h^2 - I_n(h)]$ for $i \le n-1$ ($T_h = \sum_f (f/h)$ over all monic $h$, $W(0) = I_n(I_n-1)$): the functional equation $c^{\ast}_{2n-2-j} = q^{n-1-j}c^{\ast}_j$ supplies the high coefficients. With $D(n,d) = I_n A(d)$, $A(d) = \mathrm{Sq}(d) - A(d-n)$ (squarefree of degree $d$ coprime to a fixed irreducible of degree $n$), this gives $V'(q;n,d)$ as an exact rational without enumerating $g$. **Check:** it reproduces every enumerated value of sections 4–5 and of `exact_n4.log` digit for digit, and at $q = 5$ the independent enumeration gives $V'(5;4,6) = 813/1040$, $V'(5;4,7) = 475/624$, equal to the dual values.

Exact $V'(3; n, d)$ (float, exact rationals in the logs):

| $n$ | $d = n+2$ | $n+3$ | $\dots$ | $2n-2$ | $2n-1$ | $2n$ | $2n+1$ | $2n+2$ |
|---|---|---|---|---|---|---|---|---|
| 5 | 0.8182 | 0.8182 | | 0.8182 | 0.8058 | 0.8020 | 1.0971 | 0.99997 |
| 6 | 0.8686 | 0.8475 | 0.8475 | 0.8420 | 0.8420 | 0.8409 | 1.0790 | 0.999997 |
| 7 | 0.8757 | 0.8630 | 0.8592, 0.8592 | 0.8577 | 0.8577 | 0.8572 | 1.0711 | 1.000000 |
| 8 | 0.9074 | 0.8792 | 0.8811, 0.8770, 0.8770 | 0.8767 | 0.8767 | 0.8765 | 1.0617 | 1.000000 |

$q = 5$: $n = 4$: $0.7817, 0.7612, 0.7607, 1.0597, 0.999996$ for $d = 6..10$; $n = 5$: $0.8033, 0.8033, 0.8006, 0.8003, 1.0499, 1.0000000$ for $d = 7..12$.

Closed forms read off the rationals and then verified on every case:

- **$d = 2n-1$:** $V'(q;n,2n-1) = 1 - \dfrac{I_n - 1}{q^n - 1}$ exactly, in all nine cases ($q = 3$, $n = 3..8$: $19/26$, $63/80$, $195/242$, $613/728$, $1875/2186$, $5751/6560$; $q = 5$, $n = 4, 5$: $475/624$, $2501/3124$). Proof from (1): the off-diagonal at $d = 2n-1$ is $-q^{n-1}W_0 - q^{n-1}(W_0 + W_1) + q^{n-2}(W_0 + W_1 + W_2)$ and $D = I_n(q-1)q^{n-2}(q^n - 1)$, so the closed form is equivalent to $W_2 = qW_0 + (q-1)W_1$, which holds exactly in all nine cases (a relation between the distribution of the irreducibles of degree $n$ modulo polynomials of degree 1 and 2; the characters involved have trivial $L$-functions, so each case is a finite Moebius computation, and a general proof is the next step).
- **$d = 2n$:** off-diagonal $= -q^nW_0 + q^{n-1}(W_0 + W_1) + 2W_0$: exact given $W_1$ (the value distribution of irreducibles at the $q$ points of $\mathbb F_q$, explicit by Moebius inversion since $L(u,\chi) = 1$ for characters modulo a linear polynomial; e.g. $T_a = -2$ for $n = 4$, $0$ for $n = 3, 5, 7$ at $q = 3$).
- **$d = 2n+1$:** $V' = 1 + I_n(I_n-1)q^n/D$ exactly (section 7).
- **$d \ge 2n+2$:** $1$ up to $10^{-5}$ (section 3).
- Equalities $V'(n, 2n-3) = V'(n, 2n-2)$ for $n = 5, 6, 7, 8$ (and $(3,3) = (3,4)$, $(4,4) = (4,5)$): a further relation among $W_0..W_4$, not yet written down.

Reading: at the square of the prime range the law is exact and transparent, $1 - V' = (I_n - 1)/(q^n - 1)$: the deficit is the number of the other primes divided by the number of nonzero residues. Its $\mathbb Z$ translation, conductor $m \approx P^2$: $1 - g \approx (\pi(P) - 1)/(P - 1) \approx 1/\ln P$. For $d$ below $2n-1$ the exact values rise slowly ($0.8577 \to 0.8757$ at $n = 7$, $0.8767 \to 0.9074$ at $n = 8$ from $d = 2n-1$ down to $n+2$): the dual sums $W_i$ with $i \ge 3$ enter, i.e. the variance of the irreducibles modulo polynomials of degree $3$ and more, which is the $\mathbb F_q[t]$ Hooley–Montgomery–Soundararajan quantity. In $\mathbb Z$ the corresponding motion is the measured $c(u)$ rising from $0.5$ at $u = 1.9$ to $2.7$ at $u = 1.3$ (the opposite direction in $V$: in $\mathbb Z$ the deficit grows toward small $u$, in $\mathbb F_q[t]$ at $q = 3$ it shrinks; the sign of the $W_{i \ge 3}$ corrections differs between the two settings at these sizes, to be understood).

## 9. Proof of $W_2 = qW_0 + (q-1)W_1$ for $n \ge 3$, hence of the closed form at $d = 2n-1$ (proved)

For $h$ of degree $\le 2$ every character modulo $h$ has an $L$-polynomial of degree $\le 1$, so $T_h = \sum_{\deg f = n}(f/h)$ is explicit. Write $A_\chi(m) = \sum_{\deg g = m}\Lambda(g)\chi(g)$ and, for quadratic $\chi$, $A_\chi(m) = \sum_{k \mid m,\ k\ \mathrm{odd}}\tfrac mk T_\chi(m/k) + E_\chi(m)$, $E_\chi(m) = \sum_{k \mid m,\ k\ \mathrm{even}}\tfrac mk I'_\chi(m/k)$, where $T_\chi(j)$ is the sum of $\chi$ over irreducibles of degree $j$ and $I'_\chi(j)$ counts those coprime to the modulus. Moebius inversion over the odd divisors gives
$$T_\chi(n) = \frac1n\sum_{k \mid n,\ k\ \mathrm{odd}}\mu(k)\,[A_\chi(n/k) - E_\chi(n/k)].$$
Three types of $h$ of degree $\le 2$ (for $n \ge 3$ every $f$ is coprime to $h$, so $I_n(h) = I_n$):
- $h = t + a$: $\chi_h(c) = \chi_2(c)$ for constants, an odd character, $L(u,\chi_h) = 1$, so $A \equiv 0$; $I'(1) = q - 1$, i.e. $E_a(m) = E_0(m) - [m\ \mathrm{even}]$ with $E_0$ built from the plain $I_j$.
- $h = (t+a)(t+b)$, $a \ne b$: even character, $L = 1 - u$, $A \equiv -1$; $I'(1) = q - 2$: $E_{ab}(m) = E_0(m) - 2[m\ \mathrm{even}]$.
- $h = P$ irreducible quadratic: even, $L = 1 - u$, $A \equiv -1$; $I'(2) = I_2 - 1$: $E_P(m) = E_0(m) - 2[4 \mid m]$.
- $h = (t+a)^2$: $\chi_h = \chi_0$ on coprime $f$, $T_h = I_n$.

*Odd $n$.* No even $k$ divides $n$, so $E \equiv 0$ and $T_a(n) = 0$, $T_{ab}(n) = T_P(n) = -\tfrac1n\sum_{k\mid n}\mu(k) = 0$ for $n > 1$. Hence $W_1 = -qI_n$ and $W_2 = q\,I_n(I_n - 1) + \binom q2(-2I_n) + \tfrac{q^2-q}2(-2I_n) \cdot$ (the $q(q-1)/2$ irreducible quadratics) $= qW_0 - q(q-1)I_n = qW_0 + (q-1)W_1$.

*Even $n$.* With $S_0 = -\tfrac1n\sum_{k\ \mathrm{odd}}\mu(k)E_0(n/k)$ and $\sigma = \tfrac1n\sum_{k \mid n,\ k\ \mathrm{odd}}\mu(k) = [n = 2^j]/n$: $T_a = S_0 + \sigma$, $T_{ab} = S_0 + \sigma$ (the $-1$ of $A$ and the $+2$ of $E_{ab}$ combine to $+1$), $T_P = S_0 - \sigma + 2\sigma[4 \mid n]$. For $4 \mid n$ all three are equal; for $n \equiv 2 \pmod 4$, $n > 2$, $\sigma = 0$ and again all three are equal. So $T_a = T_{ab} = T_P =: T$ for every $n \ge 3$, and $W_1 = q(T^2 - I_n)$, $W_2 = qW_0 + \big[\binom q2 + \tfrac{q^2-q}2\big](T^2 - I_n) = qW_0 + (q-1)W_1$. $\square$

Check: $n = 8$, $q = 3$: $E_0(8) = 4I_4 + 2I_2 + I_1 = 81$, $T = -81/8 + 1/8 = -10$, $W_1 = 3(100 - 810) = -2130$, as computed. $n = 4$: $T = -(2I_2 + I_1)/4 + 1/4 = -2$.

**Theorem.** For $n \ge 3$ and odd $q$,
$$V'(q;n,2n-1) = \frac{\sum_{g}S_g(n)^2}{\sum_g I_n(g)} = 1 - \frac{I_n - 1}{q^n - 1},$$
$g$ over monic squarefree of degree $2n-1$. Proof: identity (1) at $d = 2n-1$ reduces to $W_2 = qW_0 + (q-1)W_1$ (section 8), now proved. The theorem holds exactly in the nine computed cases.

Consequence for $\mathbb Z$ (heuristic translation, registered as a test in [knots/square_test.py](../knots/square_test.py)): for primes in a fixed residue class up to $P$, $N$ of them, and a real character of conductor just below $P^2$, the variance of the prime sum should be $(1 - N/P)\,N$: the deficit is the density of the primes being summed. The Legendre-set bins at $u = 1.9$ gave $0.949$–$0.955$ at $\ln P = 10$–$11.5$, against $1 - N/P = 0.950$–$0.957$. **Registered fresh test** (`square_test.log`; $P = 199961$, $N = 8977$, 6000 independent moduli $m = pp'$ per $u$; prediction $1 - N/P = 0.9551$): $u = 1.80$: $0.902 \pm 0.017$ (fail, $-3.3$ se; the alternative $1 - 2N/P = 0.910$ fits there); $u = 1.90$: $0.928 \pm 0.017$ (pass, $-1.6$ se); $u = 1.95$: $0.975 \pm 0.018$ (pass, $+1.1$ se; $1$ at $-1.4$ se). Overall rule: fail (one of three). Reading: in $\mathbb Z$ the deficit at $u = 1.8$ is already twice the $\mathbb F_q[t]$ value at $d = 2n-1$ and it falls steeply toward $u = 2$; the exact $\mathbb F_q[t]$ law pins the order of magnitude ($N/P$) but not the profile, which in $\mathbb Z$ varies between $u = 1.8$ and $2$ where $\mathbb F_q[t]$ has only two degrees. The $\mathbb Z$ profile needs the dual sums of higher degree (the $W_{i \ge 3}$ analogue) before a sharper prediction is registered.

## 10. The dual sums of degree 3 and 4 are elliptic-curve moments; Ramanujan's $\tau$ enters the variance at $d = 2n-2$ (proved for $n = 5$ given Birch's moments; checked exactly at $q = 3, 5, 7$)

**Structure (checked, `w3_structure.log`, `w4_structure.log`).** For prime $n \ge 3$ and squarefree monic $h$ of degree 3, $\chi_h$ is odd and $L(u,\chi_h) = 1 - a_1 u + q u^2$ is the $L$-polynomial of the elliptic curve $y^2 = \varepsilon h(t)$, $\varepsilon = (-1)^{(q-1)/2}$, so $a_1 = (-1)^{(q+1)/2}\sum_t \chi_2(h(t))$. Writing $a_m = \alpha^m + \bar\alpha^m$, the prime sums are $\sum_{\deg f = m}\Lambda(f)\chi_h(f) = -a_m$ and Moebius inversion gives $nT_h = -(a_n - a_1)$. Non-squarefree cubics have $T_h = 0$ ($h = l^2 m$: $\chi_h = \chi_m$ on $f$ coprime to $l$, and $T_m = 0$ for odd $n$ by section 9). Hence
$$W_3 + q^3 I_n = \frac{1}{n^2}\sum_{h\ \mathrm{sqfree},\ \deg h = 3}\big(a_n(h) - a_1(h)\big)^2,$$
exact in the ten cases $(q, n) \in \{3,5,7,11\} \times \{3,5,7\}$ with $q^n \le 2\cdot 10^5$. For squarefree quartic $h$ the character is even, $L(u,\chi_h) = (1-u)(1 - b u + q u^2)$ with $b = -1 - \sum_t \chi_2(h(t))$ (the genus-1 curve $y^2 = h$ with two points at infinity), the same $nT_h = -(b_n - b_1)$ holds, and $W_4$ equals the squarefree-quartic sum plus the known non-squarefree part: PASS in six cases ($q = 3, 5, 7$).

**Birch's moments in this normalisation (fitted exactly on the primes $3..23$, checked on $29, 31$; `moments.log`).** With $\# = q^2(q-1)$ squarefree monic cubics and $M_{2k} = \sum_h a_1(h)^{2k}$:
$$\frac{q M_{2k}}{\#} = P_{2k}(q):\quad P_2 = q^2 - 1,\ P_4 = 2q^3 - 3q - 1,\ P_6 = 5q^4 - 9q^2 - 5q - 1,\ P_8 = 14q^5 - 28q^3 - 20q^2 - 7q - 1,$$
$$P_{10} = 42q^6 - 90q^4 - 75q^3 - 35q^2 - 9q - 1 - \tau(q).$$
(Catalan leading terms; $P_4/q = 2q^2 - 3 - 1/q$ is Birch's fourth moment; the $\tau$ coefficient came out as exactly $-1$. Literature: Birch 1968, He–McLaughlin, Kaplan–Petrow; the fits are a rediscovery, used here as input.)

**Theorem (for $n = 5$, $d = 2n - 2 = 8$; `tau_theorem.py`).** From identity (1), $\mathrm{off} = C(8) - qC(6)$ with $C^{\ast}(8-j) = q^{4-j}C^{\ast}(j)$, $W_1 = -qI_5$, $W_2 = qW_0 + (q-1)W_1$ (section 9), $W_3$ from the display above with $a_5 = a^5 - 5qa^3 + 5q^2a$ expanded into $M_2, \dots, M_{10}$, and $D = I_5(q^8 - q^7 - q^3 + q^2)$:
$$1 - V'(q; 5, 8) = \frac{q^9 - 2q^6 - 2q^5 - 5q^4 + q^2 + 5 + \tau(q)}{5\,(q^4 - 1)(q^5 - 1)}.$$
Checks: $q = 3$ ($\tau = 252$): $9/11$; $q = 5$ ($\tau = 4830$): $32623/40612$; both equal to the enumerated values. **Independent test:** the formula predicts $V'(7; 5, 8) = 6734/8403$ with $\tau(7) = -16744$; the exact dual computation at $q = 7$ (`dual_q7_n5.log`, not used in any fit) gives $6734/8403$. Without the $\tau$ term the value at $q = 7$ would be $0.801297$ instead of $0.801380$.

Reading. The leading term is $1/5 = 1/n$, the flat law of section 7. The first correction is $-2q^{-3}$, then $\tau(q)/(5q^9) \sim q^{-7/2}/5$: the variance of real-character sums over the irreducibles of degree $n$, at conductor degree $2n - 2$, contains the Hecke eigenvalue of the weight-12 cusp form. The mechanism is transparent: the conductor-degree-$2n-2$ term is the Fourier dual of the cubic moduli (degree $3 = 2n + 1 - d$), the prime sums modulo a cubic are elliptic-curve traces over $\mathbb F_{q^n}$, and their second moment over the family is Birch's moment, which carries $\operatorname{Tr} T_q$ on $S_{12}$. For general prime $n$ the same chain gives $1 - V'(q; n, 2n-2)$ as $1/n$ plus a polynomial correction plus Hecke traces on $S_{2j}$, $j \le n+1$ (for $n = 7$: weight 16 enters; fit of $M_{12}, M_{14}$ running). At $d = 2n - 3$ the quartic family enters through $W_4$. The $\mathbb Z$ counterpart: prime sums modulo a cubic modulus have no elliptic curve behind them, so this part of the $\mathbb F_q[t]$ law has no direct translation; in $\mathbb Z$ the analogous term is the Hooley–Montgomery–Soundararajan variance of primes to moduli $\le P^{2-u}$.

Status: computed (exact in three primes, derivation from Birch's moments which are literature; a gate is owed on whether the $\tau$-dependence of this variance is in print; the Birch-moment polynomials above are fits verified on two held-out primes, their proof is Birch's).

## 11. The theorem for every prime $n \ge 5$ at $d = 2n-2$: Hecke traces of weight $2n+2$ (derived; exact at $(q,n) = (3,5), (5,5), (7,5), (3,7)$)

**Family sums (checked exactly on the primes $3..31$, two held out; `am_sums.log`, `am_sums2.log`).** With $A_m(q) = \sum_h a_m(h)$ over the $q^2(q-1)$ squarefree monic cubics and $S_k(q) = \operatorname{Tr}(T_q \mid S_k(\mathrm{SL}_2(\mathbb Z)))$:
$$A_m(q) = q(q-1)\big[q - 1 - S_{m+2}(q) + q\,S_m(q)\big] \quad (m \ge 4\ \text{even}),\qquad A_2(q) = -q(q-1)(1 + q^2).$$
This is the Ihara–Birch form of the Eichler–Selberg trace formula for this family (literature); here it is used as input, verified for $m \le 20$. (The even moments of section 10 follow from it; e.g. the $-11q\tau$ in $M_{12}$ and the $-77q^2\tau - a_{16}$ in $M_{14}$, `moments_more.log`.) The quartic family has the same normalised moments ($N_{2k}/\#_4 = M_{2k}/\#$, $k \le 5$, `moments_more.log` and `w4_structure.log`).

**Derivation (`general_theorem.py`).** At $d = 2n-2$ only $W_0, \dots, W_3$ enter identity (1): $\mathrm{off} = q^{n-1}W_0 - q^{n-2}(W_0 + W_1) - q^{n-2}(W_0 + W_1 + W_2) + q^{n-3}(W_0 + \dots + W_3)$, $D = I_n(q^{2n-2} - q^{2n-3} - q^{n-2} + q^{n-3})$. With $W_1 = -qI_n$, $W_2 = qW_0 + (q-1)W_1$ (section 9), $W_3 = -q^3 I_n + n^{-2}\sum_h (a_n - a_1)^2$ (section 10) and $(a_n - a_1)^2 = a_{2n} - 2a_{n+1} - 2q\,a_{n-1} + a_2 + 2q^n + 2q$, the family sums give, for every prime $n \ge 5$,
$$1 - V'(q; n, 2n-2) = \frac{q^{2n-1} - 2q^{n+1} - 2q^n - n\,q^{n-1} + q^2 + n + c_n(q)}{n\,(q^{n-1} - 1)(q^n - 1)},$$
$$c_n(q) = S_{2n+2}(q) - q\,S_{2n}(q) - 2\,S_{n+3}(q) + 2q^2\,S_{n-1}(q).$$
For $n = 5$: $c_5 = \tau(q)$ (section 10); $n = 7$: $c_7 = a_{16}(q)$, the eigenvalue of $\Delta E_4$; $n = 11$: $c_{11} = S_{24}(q) - q\,a_{22}(q)$; $n = 13$: $c_{13} = S_{28}(q) - q\,S_{26}(q) - 2a_{16}(q) + 2q^2\tau(q)$. The polynomial part is the same for all $n$; its leading term gives the flat $1/n$ law of section 7, the next term $-2q^{-(n-2)}$, and the modular part is of relative size $q^{-(n-2)/2}$ (Deligne).

**Checks.** $n = 5$: $q = 3, 5, 7$ exact (section 10). $n = 7$ (`n7_theorem.log`): the formula gives $1 - V'(3; 7, 12) = 4001/28418$, i.e. $V' = 24417/28418$, the enumerated exact value of section 8; $q = 5$: formula $200915/234372$, exact $200915/234372$; $q = 7$: formula $576724853/672833814$, exact $576724853/672833814$ (`dual_w3only.log`). $n = 11$, $q = 3$ (needs $S_{24}(3) = 339480$, $S_{22}(3) = -128844$; Hecke traces computed from $q$-expansions in `hecke_trace.py`): predicted $V' = 108060201/118864966$ (`predictions_n11_13.log`, written before the run), exact $108060201/118864966$. $n = 13$, $q = 3$ ($S_{28}(3) = -1286280$, $S_{26}(3) = -195804$): predicted $3760153857/4073492710$, exact $3760153857/4073492710$ (`dual_w3only_n11_13.log`). The modular term moves the ninth digit at $n = 11$ and $13$, the fourth at $n = 5$; all exact rationals agree.

Status: theorem for prime $n \ge 5$, conditional on the Ihara–Birch family-sum formula in the normalisation above (literature; verified here for $m \le 20$ on ten primes); every other step is proved in this note. Prior-art gate owed for the statement itself.

## 12. $d = 2n-3$ equals $d = 2n-2$: the relation $W_4 = q\,(W_3 + W_2 - qW_1)$ (proved given the quartic-family identity)

The exact tables show $V'(n, 2n-3) = V'(n, 2n-2)$ for every computed $n$ (sections 4, 8). Solving this equality for $W_4$ in identity (1) gives the relation $W_4 = q(W_3 + W_2 - qW_1)$, which holds exactly for all six computed $W_4$ values, even $n$ included (`w4_relation.log`). Proof: write a monic $h$ of degree $i$ uniquely as $h = s^2 r$ with $r$ squarefree; the Jacobi symbol modulo $s^2$ is trivial on $f$ coprime to $s$, so $T_h = T_r$ for $n > i$. Hence $W_i = \sum_j q^j W^{\mathrm{sf}}_{i-2j}$ with $W^{\mathrm{sf}}_m = \sum_{r\ \mathrm{sqfree},\ \deg r = m}(T_r^2 - I_n)$. The squarefree quartic family has exactly $q$ times the sums of the cubic family, $B_m = qA_m$ for all even $m \le 20$ and primes $q \le 19$ (`quartic_family.log`; the two families parametrise the same genus-1 curves with a marked point, in the ratio $q$), so $W^{\mathrm{sf}}_4 = qW^{\mathrm{sf}}_3$. With $W^{\mathrm{sf}}_2 = (q-1)W_1$ (section 9) and $W^{\mathrm{sf}}_3 = W_3 - qW_1$ this is $W_4 = q(W_3 - qW_1) + q(q-1)W_1 + q^2 W_0 = qW_3 + qW_2 - q^2 W_1$ by the $W_2$ relation. $\square$ (modulo $B_m = qA_m$, checked, not proved here.)

Consequently (`general_2n3.py`, symbolic): $1 - V'(q; n, 2n-3) = 1 - V'(q; n, 2n-2)$, the formula of section 11, for every prime $n \ge 5$. The staircase in the exact tables (pairs of equal values) is explained: conductor degrees $2n-2$ and $2n-3$ see the same arithmetic (genus 1), and the next step down, $d = 2n-4$, brings the quintic moduli, genus 2, where the Siegel modular forms of degree 2 should enter (Faber–van der Geer, Bergström); family sums for the quintics in `genus2_family.py`.

**Prior-art gate (two web searches, 24 Dec 2026):** no source found stating the variance of character sums over irreducibles in terms of Hecke traces; nearest: Birch 1968 and Ihara for the family sums (input), Kaplan–Petrow for Hecke traces in moments of curves with prescribed torsion, Andrade et al. (arXiv 1807.06347) for moments of quadratic $L$-functions over irreducibles in $\mathbb F_q[T]$ (different statistic), Bergström (math/0611813) and van der Geer (1409.6090) for genus-2 point counts and Siegel forms. Status stays "gate: not found", not "new".

## 13. Genus 2: the quintic moduli ($d = 2n-4$) and the first results on their family sums (computed)

For squarefree monic quintic $h$ the character is odd and $L(u,\chi_h) = P_C(u) = 1 + c_1u + c_2u^2 + qc_1u^3 + q^2u^4$ is the $L$-polynomial of the genus-2 curve $y^2 = \varepsilon h$; with $s_k$ the power sums of its four Frobenius eigenvalues, $nT_h = -(s_n - s_1)$ for prime $n \ge 7$. Non-squarefree quintics $h = s^2 r$ have $T_h = T_r$, so $W_5 = W_5^{\mathrm{sf}} + qW_3^{\mathrm{sf}} + q^2W_1^{\mathrm{sf}}$; at $(q, n) = (3, 7)$: $-27216 + 3(-3600) + 9(-936) = -46440$, the logged value, and $\sum_{h\ \mathrm{sqfree}} T_h^2 = 23328$ both from the Jacobi symbols directly and as $\frac1{49}\sum_h (s_7 - s_1)^2$ (`genus2_check.log`, `genus2_family.log`). The $s_k$ come from point counts over $\mathbb F_q$ and $\mathbb F_{q^2}$ and Newton's identities; `genus2_fast.py` reduces the $q^5$ quintics to $3q^3$ by the affine action (translation slice $c_4 = 0$, scaling classes of $c_3$), reproducing the full enumeration at $q = 3, 7, 11$.

Family sums $G_m = \sum_h s_m(h)$ over the $\# = q^4(q-1)$ squarefree quintics, exact on held-out primes among $3..19$ (`genus2_fit2.log`):
$$\frac{G_2}{\#} = -q + 1 - \frac1q + \frac1{q^2},\quad \frac{G_4}{\#} = -q^2 - q + 1 - \frac2q - \frac1{q^3},\quad \frac{G_6}{\#} = \Big(1 - \frac1q\Big)^2,\quad \frac{G_8}{\#} = 2 - \frac1q - \frac1{q^3},$$
$$\frac{G_{10}}{\#} = \Big(1 - \frac1q\Big)^2 + \tau(q)\,\frac{q+1}{q^3}.$$
The leading terms $-q, -q^2, 0, 0, 0$ are the $\mathrm{USp}(4)$ averages $q^{m/2}\,\mathbb E[\operatorname{Tr}U^m]$ ($-1$ for $m = 2, 4$, $0$ beyond $2g$); the first cusp form enters at $m = 10$ (weight 12, as the elliptic part of the genus-2 local system of weight 10), with coefficient $q(q^2-1)$ in $G_{10}$. For $m \ge 12$ more primes are needed (running to $q = 43$); the Siegel cusp form $\chi_{10}$, a Saito–Kurokawa lift of $\Delta E_6$ with spinor eigenvalue $a_{18}(q) + q^8 + q^9$, is expected from weight 14 on, which is exactly where $H_7 = \sum_h (s_7 - s_1)^2$ (the $n = 7$ variance at $d = 10$) lives.

## 14. $d = 2n-4$ in terms of the genus-2 sum, and the first parameter-free $\mathbb Z$ translation (computed; translation rejected)

**$d = 2n-4$ (`general_2n4.py`).** With $W_5 = W_5^{\mathrm{sf}} + qW_3^{\mathrm{sf}} + q^2W_1$ and $W_5^{\mathrm{sf}} = H_n/n^2 - I_nq^4(q-1)$, $H_n = \sum_{h\ \mathrm{sqfree\ quintic}}(s_n(h) - s_1(h))^2$, identity (1) gives for prime $n \ge 7$
$$1 - V'(q; n, 2n-4) = \frac{q^{2n} + 2q^{n+4} - 2q^{n+2} - 2q^{n+1} - nq^n - q^5 + q^4 + q^3 + nq - q(q^2-1)\,c_n(q) - H_n(q)/(q-1)}{n\,q\,(q^{n-1}-1)(q^n-1)},$$
$c_n$ as in section 11. Check at $(3, 7)$ with $H_7(3) = 1143072$: $V' = 24525/28418$, the exact table value. So the genus-2 content of the $d = 2n-4$ variance is exactly the family sum $H_n$; its modular decomposition (Saito–Kurokawa lifts for $n \le 13$, hence elliptic traces of weight $2n+4$) is being fitted on the primes to 73 (`genus2_fast.log`).

**$\mathbb Z$ translation of the top step (`knots/ztwin_predict.py`, `ztwin_predict.log`).** The $d = 2n-1$ theorem says each pair of primes contributes $-1/|f| = -1/\sqrt{|f||f'|}$ to the variance when the conductor is below their product. Literal translation: $1 - g(u) = \Phi(u)\,(\sum_{p \le P} p^{-1/2})^2/N$ with $\Phi(u)$ the $p^{-1/2}p'^{-1/2}$-weighted fraction of pairs with $pp' > P^u$ (sharp cutoff), no free constant. The scale is right: $(\sum p^{-1/2})^2/N = 2.80, 2.77, 2.67$ in units of $1/\ln P$ at $P = 10^5, 2\cdot 10^5, 1.2\cdot 10^6$, matching the measured top value $c(1.3) \approx 2.7$–$3.0$ and the $1/\ln P$ scaling. The shape is wrong: against the eleven registered measurements the prediction is too weak everywhere ($z = -2.0, -1.2, -0.5, -2.8, -1.4, +0.3$ at $P = 10^5$, $u = 1.3..3.0$; $-1.1, -1.1$ at $1.2\cdot 10^6$; $-2.4, -3.1, -1.1$ at $2\cdot 10^5$, $u = 1.8, 1.9, 1.95$), $\chi^2 = 34.9$ for 11 points: rejected. The measured deficit exceeds the sharp model by about $0.04$ uniformly from $u = 1.3$ to $2.4$, i.e. the $\mathbb Z$ kernel is soft with a tail past $u = 2$ and shows no sign of the $\mathbb F_q[t]$ overshoot at $d = 2n+1$. Next: the fine profile $g(u)$, $u = 1.0..3.0$ step $0.1$ (`knots/fine_profile.py`, running), then the $\mathbb Z$ twin of identity (1) with the squarefree sieve, the functional equation and the Hooley–Montgomery–Soundararajan input for the dual moduli $k \le P^{2-u}$.

## Rerun
```
cd writeup/code/study/fq_quadratic
(ulimit -v 1200000; timeout 1500 nice ../../../../.venv/bin/python3 exact_dual.py 3 7 17)   # exact V' for n = 7 from the dual sums, 1 min
(ulimit -v 1200000; timeout 1200 nice ../../../../.venv/bin/python3 fqvar.py 3 5 8)          # exact table, 10 min
(ulimit -v 1200000; timeout 2400 nice ../../../../.venv/bin/python3 fqvar_mc.py 3 6 4000 7,8,9,12,15)
(ulimit -v 1200000; timeout 2400 nice ../../../../.venv/bin/python3 fqvar_mc.py 3 7 3000 8,9,11,14,18)
```

## 15. Can the moment tower reconstruct the irreducibles? (24 Dec 2026, negative)

Question (the step from a law to a principle): is the set $S^{\ast}$ of irreducibles of degree $n$ determined, among subsets of the monic polynomials of degree $n$ of the same size, by the conductor moments $M_{k,d}(S) = \sum_{g \text{ sqfree}, \deg g = d} S_g(S)^k$, $S_g(S) = \sum_{f \in S}\chi_g(f)$?

Test at $q = 3$, $n = 5$ ($243$ monics, $48$ irreducibles; conductors of degree $6, 7, 8$: $486, 1458, 4374$; $k = 2, 3, 4$), `fq_quadratic/det_local.py`, log `det_local.log`:

- Jacobian of the moment map at $S^{\ast}$ with respect to the $243$ membership weights: rank $= $ number of moments ($3, 6, 9$), nowhere near $243$. So there is a $234$-dimensional manifold of real weightings with the same nine moments. Aggregated statistics, however many, cannot pin the set down: each law is one number per degree.
- Even the full per-conductor Gram matrices $J_d^{\mathsf T}J_d$ have rank $232, 231, 235$ of $243$ for $d = 6, 7, 8$.
- Among $0/1$ sets: no single swap ($0$ of $9360$) and no double swap ($0$ of $3{,}007{,}485$) preserves the nine moments exactly. That is integer rigidity, not a principle; a simulated-annealing search (`det_test.py`) found neither $S^{\ast}$ nor any other exact match and was stopped.

Conclusion (computed): the variance and moment laws of sections 8–14 are consequences of what the irreducibles are, not a characterisation. A reconstruction principle must be a functional of the whole character-sum vector $(S_g)_g$, for instance an extremal property (next: is $S^{\ast}$ the minimiser of the small-conductor energy $\sum_{\deg g \le D} S_g^2$ among sets of its size?).

## 16. Extremality (24 Dec 2026, negative, with a crossover)

Question: is $S^{\ast}$ the minimiser of the small-conductor energy $E_D(S) = \sum_{1 \le \deg g \le D} S_g(S)^2$ among sets of its size? `fq_quadratic/extremal.py`, logs `extremal_D4.log`, `extremal_D6.log` ($q = 3$, $n = 5$):

| energy | $E(S^{\ast})$ | random sets: mean, sd | $z$ of $S^{\ast}$ | swaps lowering $E$ | greedy descent from $S^{\ast}$ |
|---|---|---|---|---|---|
| squarefree $g$, $\deg \le 4$ | 1152 | 2247, 357 | $-3.1$ | 1254 of 9360 | 246 after 17 swaps, overlap 34/48 |
| same, weight $1/\#\{g\}$ | 32.0 | 107.6, 26.9 | $-2.8$ | 450 | 6.6, overlap 32/48 |
| squarefree $g$, $\deg \le 6$ | 33984 | 22126, 1873 | $+6.3$ | 6672 | 8620, overlap 9/48 |
| all monic $g$, $\deg \le 6$ | 127296 | 72241, 4287 | $+12.8$ | 8496 | 34398, overlap 0/48 |

Reading. $S^{\ast}$ is nowhere a local minimiser: in every energy, swaps lower it and a greedy descent reaches a set with a quarter of the energy. What *is* true is a crossover: for conductors of degree below $n$ the irreducibles are markedly more equidistributed than a random set of the same size ($z \approx -3$: the prime number theorem in progressions beats chance), and as soon as conductors of degree $\ge n$ enter they are rougher than random ($z = +6$ to $+13$), because there $S_g = -(a_n(g) - a_1(g))/n$ is a Frobenius trace of size up to $(d-1)q^{n/2}/n$ rather than a sum of $|S^{\ast}|$ random signs. Neither the moment tower (section 15) nor an energy characterises the set; the crossover profile per conductor degree (`crossover.py`) is the one structural signal and is recorded next. Status: computed at $q = 3$, $n = 5$ only.

## 17. The top step is sampling without replacement; the crossover profile (24 Dec 2026)

**Proposition (proved, algebra on the theorem of section 9).** Let $N_0 = q^n$ be the number of monic polynomials of degree $n$ and $m = I_n$ the number of irreducibles among them. For a uniformly random $m$-subset $S$ of the monics, sampled without replacement, and any conductor $g$ of degree $d \ge n+1$ (so that $\sum_f \chi_g(f) = 0$ over all monics $f$ of degree $n$),
$$\mathbb E\, S_g(S)^2 = \frac{m(N_0 - m)}{N_0 - 1}.$$
The theorem $V'(q;n,2n-1) = 1 - (I_n - 1)/(q^n - 1)$ says $\sum_g S_g(S^{\ast})^2 / \#\{g\} = m\,(1 - (m-1)/(N_0-1)) = m(N_0-m)/(N_0-1)$: **at conductor degree $2n-1$ the irreducibles have exactly the variance of a random subset of their size.** The deficit $(I_n-1)/(q^n-1)$ is the finite-population correction, nothing more. Checked numerically for $n = 4, 5, 6$ at $q = 3$ (`fq_quadratic/crossover.log`, header lines: $14.1750$, $38.6777$, $97.6758$ on both sides).

Consequently the prime-specific content of the staircase sits entirely in the lower steps $d \le 2n-2$, where the Hecke traces (sections 10–14) enter: that is the fingerprint of the irreducibles against a random set. Over $\mathbb Z$ the same split appears in section 9 of KNOTS_23DEC.md: the term $-1/\sqrt{pp'}$ per pair is a Poisson boundary term valid for any set of squarefree integers $\equiv 1 \pmod 4$, and the primes enter through $W^2/N$ and the $u$-profile.

**Crossover profile** (`crossover.py`, exact; ratio $R(d) = E_d(S^{\ast})/\mathbb E\,E_d(\text{random})$, random baseline exact for sampling without replacement, including the mean term for $d \le n$):

| $d$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|
| $n = 4$ | 0.42 | 0.42 | 1.40 | 1.50 | 1.08 | 1.17 | 0.95 | 0.98 | |
| $n = 5$ | 0.00 | 0.00 | 0.56 | 0.57 | 1.77 | 1.61 | 1.10 | 1.18 | 1.00 |
| $n = 6$ | 0.25 | 0.25 | 0.93 | 0.96 | 1.24 | 1.49 | 1.18 | 1.19 | 1.07 |

Reading: genus $0$ conductors ($d = 1, 2$): the irreducibles are far more equidistributed than random (for odd $n$ exactly, $S_g = 0$); genus $1$–$2$ ($d = 3$–$6$): rougher than random, up to $1.8\times$, because $S_g$ is a Frobenius trace; the ratio relaxes to $1$ at $d = 2n-1$ by the proposition. This profile is a function of the genus of $y^2 = g$ relative to $n$, and it is the quantity to translate to $\mathbb Z$ next (conductors below $P$: $S_k$ is governed by the zeros of $L(s, \chi_k)$, the "rougher than random" regime; conductors above $P^2$: random).

### 13b. Genus-2 family sums on 19 primes (24 Dec 2026)

`fq_quadratic/genus2_fit3.py` on primes $3, 7, 11, \dots, 73$ (`genus2_fast_big.log` holds $q = 47$–$73$): the closed forms for $G_2, G_4, G_6, G_8$ and $G_{10}/\# = (1 - 1/q)^2 + \tau(q)(q+1)/q^3$ are exact with $13$–$16$ held-out primes each. $G_{12}, G_{14}, G_{16}, G_{18}$: no exact fit in the basis of Laurent monomials, $\tau$, $a_{16}$, $a_{18}$ and their products with powers of $q$. Expected (Bergström–Faber–van der Geer): genuine genus-2 Siegel cusp-form traces enter here. Open; the data are in the logs for a later attempt with the Siegel traces as inputs. The $d = 2n-4$ theorem of section 14 therefore stays in terms of $H_n$, exact only at $(3,7)$.

## 18. Reconstruction by quadratic characters: unique, but equal to the sieve (24 Dec 2026, night)

Setting: the matrix $A = (\chi_g(f))$ with rows the squarefree monic conductors $g$, $1 \le \deg g \le D$, and columns the monic $f$ of degree $n$. Note $\#\{g : \deg g \le n\} = q^n$, so $D = n$ gives a square system. `fq_quadratic/square_system.py`, `kernel.py` (logs alongside), $q = 3$, $n = 4, 5, 6$ and $q = 5$, $n = 4$:

| | $q=3,n=4$ | $q=3,n=5$ | $q=3,n=6$ | $q=5,n=4$ |
|---|---|---|---|---|
| rank at $D = n$ / $D = n+1$ (of $q^n$) | 77 / 78 (81) | 232 / 235 (243) | 702 / 705 (729) | 603 / 615 (625) |
| kernel dimension (saturated) | 3 | 8 | 24 | 10 |
| kernel support | 6 non-squarefree $f$ only | 15, non-squarefree only | 42, non-squarefree only | 20, non-squarefree only |
| rank on squarefree columns at $D = n$ | $54 = q^n - q^{n-1}$ | $162$ | $486$ | $500$ |
| least squares on squarefree columns | recovers the irreducibles to $10^{-14}$ | same | same | same |

**Computed (4 cases):** the quadratic characters of squarefree conductors of degree $\le n$ have full rank on the squarefree monics of degree $n$, exactly at $D = n$, and their common kernel on all monics lives on polynomials with a square factor. Hence the indicator of the irreducibles of degree $n$ is the unique function on the squarefree monics of degree $n$ with the prescribed character sums $t_g = \sum_{f \text{ irr}} \chi_g(f)$, $\deg g \le n$.

**What the right-hand sides need.** $-a_k(g) = \sum_{\deg f \mid k} \deg f \cdot \chi_g(f)^{k/\deg f}$ (Frobenius trace of $y^2 = g$ over $\mathbb F_{q^k}$), so $t_g$ is $a_n(g)$ plus terms over irreducibles of degree $d \mid n$, $d < n$; and $a_n(g)$ follows from $a_1(g), \dots, a_{\gamma}(g)$ with $\gamma = \lfloor(\deg g - 1)/2\rfloor \le \lfloor (n-1)/2 \rfloor$ by the Weil polynomial. So the information used is: irreducibles of degree $\le \lfloor (n-1)/2 \rfloor$ and of degree dividing $n$, plus the Weil structure. For prime $n$ that is $\lfloor n/2 \rfloor$, the depth of the sieve of Eratosthenes; for composite $n$ the divisor terms bring the same. **Conclusion:** the reconstruction is exact and unique, but its information content equals the sieve; Weil's polynomial structure together with the quadratic characters is a reformulation of Eratosthenes, not a step beyond it. The one new-looking statement is the linear-algebra fact itself (full rank on squarefree $f$ at $D = n$, kernel on the squares); gate owed before calling it new.

## 19. Which sets obey the top-step law? (24 Dec 2026, night, loops 3–4)

Normalisation first. The theorem of section 9 is about $V'(S) = \sum_g S_g(S)^2 / \sum_g m_g(S)$ with $m_g(S) = \#\{f \in S : \gcd(f,g) = 1\}$, and says $V'(S^{\ast}) = \mathrm{fp}(m) := (N_0 - m)/(N_0 - 1)$ at $d = 2n-1$. A uniformly random $m$-subset of a *balanced* population (every nontrivial character summing to zero over it) has $\mathbb E \sum S_g^2 / \mathbb E \sum m_g = \mathrm{fp}(m)$ exactly. The monics of degree $n$ are not balanced for $\deg g > n$ (they are $q^n$ of $q^{\deg g}$ residues), and a random quintic shares a factor with a random squarefree nonic with probability $0.27$, so random subsets of the monics give $R' := V'/\mathrm{fp} = 1.37 \pm 0.17$ (40 samples), not $1$. `fq_quadratic/top_char.py` ($q = 3$, $n = 5$, $d = 9$, exact):

| set | $\lvert S \rvert$ | $R'$ |
|---|---|---|
| irreducibles, type $(5)$ | 48 | $1.00000$ |
| $S_1$ (no linear factor) $= (5) \cup (2,3)$ | 72 | $1.00057$ |
| type $(2,3)$ | 24 | $1.030$ |
| type $(1,4)$ | 54 | $0.971$ |
| types with a linear factor | 18–48 | $2.1$–$5.4$ |
| $f(0) = 1$; $f(0) = 0$ | 81 | $1.42$; $3.33$ |
| irreducibles with one random swap | 48 | $1.004 \pm 0.012$ |

Reading: the law $V' = \mathrm{fp}$ holds exactly for the irreducibles alone among factorization types; it is a necessary condition that a nearby sieved set almost meets and a single swap already breaks at the $1\%$ level. The irreducibles behave as a random sample from a balanced population; this is the content of the theorem, not a characterisation of the set (sections 15–16). `sieve_flow.py` gives the full profile $R_k(d)$ of the sieve flow $S_k$ for $n = 5, 6$ (log alongside): the crossover is present from $k = 1$ on, i.e. it measures sieve depth.

**Idea 2 of the plan (Hecke traces as a fingerprint in $\mathbb Z$), closed by argument:** the traces in sections 10–14 arise from Birch's moments of $a_n$ over all elliptic curves at fixed $q$ (Eichler–Shimura on the cohomology of the moduli space). The $\mathbb Z$ counterpart of that average is Birch's theorem over $\mathbb F_p$ itself, not a prime-sum variance; the dual moduli in $\mathbb Z$ give the symplectic one-level density of the quadratic family (Özlük–Snyder, Hooley), which is the $u$-profile already in KNOTS section 9. Nothing new to measure there.

## 20. The Legendre graph of irreducible quadratics is a signed finite upper half plane (24 Dec 2026, night)

For monic irreducible quadratics $f, g$ over $\mathbb F_q$ with roots $z, w \in \mathbb F_{q^2} \setminus \mathbb F_q$: $f(w)$ has norm $\mathrm{Res}(f,g)$, and the quadratic character of $\mathbb F_{q^2}$ is the $\mathbb F_q$-character of the norm, so $(f/g) = \chi_q(\mathrm{Res}(f,g))$. With $z = x + y\sqrt\delta$, $w = u + v\sqrt\delta$ and the Terras distance $d(z,w) = N(z-w)/(yv)$ one has $N(z - \bar w) = N(z-w) - 4\delta y v$, hence
$$(f/g) = \chi_q\big(d\,(d - 4\delta)\big), \qquad d = d(z,w).$$
Checked exactly for $q = 13, 17, 29, 37$ (`fq_quadratic/spectrum_n2.py`): the symbol is a function of the distance pair alone and equals $\chi(d(d-4\delta))$ on every class. Consequently $L = \sum_d \chi(d(d-4\delta))\,A_d$ is a $\mathrm{PGL}_2(\mathbb F_q)$-invariant operator on $H_q/\mathrm{conj}$ and its eigenvalue multiplicities are the irreducible dimensions $1, q-1, q, q+1$ (observed: $q = 37$: $1, 36 \times 9, 38 \times 7, 75 = 37 + 38$; $q = 29$: $1, 28, 29, 30 \times 6, 56 = 2 \cdot 28$; $q = 17$: $1, 16 \times 4, 17, 18 \times 3$). Largest $|\lambda| \approx q$ (signed sum over $\approx q$ distance classes, each $(q+1)$-regular).

Consequences. Two-point sums are exact polynomials: $\sum_{f<g}(f/g) = -q(q^2-1)/8$ (irreducible pairs), $-q(q-1)(q-3)/8$ (reducible squarefree pairs), $-q(q-1)^2/2$ (all squarefree pairs); triangle sum over all squarefree quadratics $-q(q-1)(q-5)/6$; all exact for $q \le 47$ (`triangles2.log`). The triangle sum over irreducible quadratics alone is $\mathrm{Tr}\,L^3/6 = \frac16\sum_\pi \dim\pi\,\lambda_\pi^3$, a cubic moment of Soto-Andrade-type spherical sums: not polynomial, of size $q^4$ with a bounded erratic factor ($\lvert c \rvert \le 0.24$ for $q \le 47$), and not a single modular form (exact fits with 26 elliptic curves, weight 3/4 eta products and symmetric squares: no hit on 7 held-out primes, `tri_fit.py`). For degree $n \ge 3$ no transitive group acts; odd $n$ gives zero exactly (scaling involution, loop 5); the effect fades with $n$ and is absent in $\mathbb Z$ (`knots/triangles_Z.log`). Status: computed; the identification with Terras' graphs is standard once stated (gate owed), the triangle statistics appear not to be in print.

## 21. Why the genus-2 step needs level 2 (24 Dec 2026, parked)

The quintic family $\{y^2 = h\}$, $h$ monic squarefree of degree 5, is the moduli of genus-2 curves *with a marked rational Weierstrass point*, weighted by $1/\#\mathrm{Aut}(C, W)$ and the factor $q(q-1)$: $\sum_h F(C_h) = q(q-1)\sum_C w(C)F(C)/\#\mathrm{Aut}(C)$ with $w(C)$ the number of rational Weierstrass points. Since $w(C) = 1 + \mathrm{tr}(\mathrm{Frob} \mid s[5,1])$ on the six Weierstrass points, the family sums $G_m$, $H_n$ are the $s[6] + s[5,1]$ isotypic part of the cohomology of $\mathcal A_2[2]$ (level-2 structure, $S_6 \cong \mathrm{Sp}(4, \mathbb F_2)$) in the local systems $V_{a,b}$, $a + b \le m$. By Bergström–Faber–van der Geer (arXiv 0803.0917, Thms 4.2/4.4 and Conjectures 6.2, 7.4, 7.6, since proved in the regular range), the $s[5,1]$ part contains newforms of $\Gamma_0(2)$ and $\Gamma_0(4)$ of weights $a+b+4$ and $a-b+2$, Yoshida-type lifts, and genuine level-2 vector-valued Siegel forms, none of which are in the level-1 basis. This is why the level-1 fits of $G_{12}, G_{14}$ fail (`genus2_fit4.log`: all variants "no") although every level-1 Siegel space with $a + b = 12$ is zero (checked against the Bergström–Faber–van der Geer database, `writeup/data/study/siegel/`, which also holds the level-1 traces for $(6,8), (4,10), (8,8), (12,6), (2,14)$ up to $q = 199$). $G_2, \dots, G_{10}$ are elliptic-only because the level-2 contributions vanish there (first level-2 Siegel cusp forms at $(j,k) = (2,5), (6,4)$ etc., first $\Gamma_0(2)$ newform at weight 8). Completing $d = 2n-4$ in closed form needs the $\Gamma_0(2)$, $\Gamma_0(4)$ newform traces at $q \le 73$ and the $S_6$ bookkeeping of their paper: a day's work, parked. Status: identified, not closed.

## 22. Genus 2 closed per local system: the Weierstrass-marked family is Eisenstein + product locus + $\Gamma_0(2)$ motives (24 Dec 2026)

> **State at 02:00 UTC, 24 Dec (read this first; Results B–E below are superseded by E').** For $a > b \ge 0$, $a + b \le 22$: $E_{a,b}(q)/(q(q-1)) = \mathrm{Eis}_{a,b} - [Y_0(2)\times A_1]^{\rm tw}_{a,b} + \mathrm{Endo}_{a,b} + \mathrm{Lift}_{a,b} - \sum \lambda^{s[6], s[5,1]}_{(a-b,b+3)}$, exact with zero remainder on 22–23 primes in all 59 systems (Results A, E', J). Reading: $E_{a,b}/(q(q-1)) = e_c(A_2[2], V_{a,b})^{S_5} - e_c(Y_0(2)\times A_1, V_{a,b})$; Bergström–Faber–van der Geer's Cor. 4.5 and Conj. 8.1 restricted to $S_5$-invariants, with the Tate twist in the product locus. BFvdG checked traces for $l + m \le 10$ and dimensions for $l + m \le 20$; this is a trace-level confirmation to $l + m = 22$ (26 running). The $a = b$ case (excluded from their Conj. 8.1, $l \ne m$) carries an empirical $c_b(\mathbb L^{b+1} + \mathbb L^{b+2}) - 1$. Independent check by a proved theorem: Result G (Petersen). Consequences for the prime sums: Results F, I (n = 7), J (n = 11). Fact 2102.

**Setup.** Instead of the power sums $G_m$ (section 13b, which mix all local systems), take for each $(a,b)$, $a \ge b \ge 0$, $a+b$ even,
$$E_{a,b}(q) = \sum_{h} \operatorname{Tr}\big(\mathrm{Frob}_q \mid V_{a,b}(C_h)\big)$$
over the monic squarefree quintics $h$ ($C_h: y^2 = h$), computed exactly from the weighted histogram of $(a_1, a_2)$ (coefficients of the $L$-polynomial; `fq_quadratic/genus2_hist.py`, 19 primes $3 \le q \le 73$, $q \ne 5$) and the $\mathrm{Sp}(4)$ characters as integer polynomials in $(a_1, a_2, q)$ (`sp4_chars.py`, all 36 weights with $a + b \le 14$, dimensions checked). Data: `writeup/data/study/fq_quadratic/genus2_local_E.json`.

**Dictionary (proved up to the identification of the stack).** Each $(C, W)$ with $W$ a rational Weierstrass point arises from exactly $q(q-1)/\#\mathrm{Aut}(C, W)$ monic quintics (affine substitutions $x \mapsto c^2 x + d$, $y \mapsto \pm c^5 y$), so $E_{a,b}/(q(q-1)) = \sum_{(C,W)} \operatorname{Tr}/\#\mathrm{Aut} = \operatorname{Tr}(\mathrm{Frob}_q \mid e_c(\mathcal M_2(w_1), V_{a,b}))$, the compactly supported Euler characteristic of the moduli of genus-2 curves with one marked Weierstrass point, and
$$e_c(\mathcal M_2(w_1), V_{a,b}) = e_c(\mathcal A_2(w_1), V_{a,b}) - e_c(\mathcal A_{1,1}(w_1), V_{a,b}),\qquad \mathcal A_{1,1}(w_1) = Y_0(2) \times \mathcal A_1 .$$
Product locus by Künneth and the branching $V_{a,b}|_{\mathrm{Sp}_2 \times \mathrm{Sp}_2} = \sum m_{ij} V_i \boxtimes V_j$ (computed from the characters; all $m_{ij} \in \{0, 1\}$ in the range): $e_c(Y_0(2), V_i) = -S[\Gamma_0(2), i+2] - 2$ for $i > 0$ even (one Eisenstein class per cusp; $i = 0$: $\mathbb L - 1$; $i$ odd: $0$), $e_c(\mathcal A_1, V_j) = -S[j+2] - 1$ ($j = 0$: $\mathbb L$), with $S[\Gamma_0(2), k]$ the full space ($= $ new $+ 2 \cdot$ level 1; traces from PARI, `pari_traces.py`, weights $2$–$24$, $q \le 113$).

**Result A (exact, $b = 0$, $a = 2, 4, \dots, 14$).** With the Eisenstein part of $\mathcal A_2(w_1)$ from Bergström–Faber–van der Geer (arXiv 0803.0917, Cor. 4.5) and the $s[6] + s[5,1]$ part of their expanded endoscopy (Conj. 8.1),
$$e_c(\mathcal A_2(w_1), V_{a,0}) = \dim S_{a+2}(\Gamma_0(2)) - \dim S_{a+4}(\Gamma_0(2))\,\mathbb L - 2\mathbb L \;-\; \mathbb L\big[\tau_{1,a+4} S[\Gamma_0(2), a+2]^{\rm new} + \tau^-_{a+4} S^+[\Gamma_0(2), a+2]^{\rm new} + \tau^+_{a+4} S^-[\Gamma_0(2), a+2]^{\rm new} + (2\tau_{1,a+4} + \tau_{2,a+4}) S[1, a+2]\big],$$
the measured $E_{a,0}/(q(q-1))$ agrees **exactly on all 19 primes** for every $a \le 14$ (`w1_theory.py`, `w1_theory_ncusp2.log`: "dictionary exact" for $(2,0), \dots, (14,0)$). For $(14,0)$ this involves the weight-18 forms of level 1 and 2 and the weight-16 forms; no genuine Siegel form (consistent with the database: no $s[6]$ or $s[5,1]$ forms in $S_{a,3}(\Gamma_2[2])$). The two-cusp count was forced by the data: with $-1$ instead of $-2$ a term $-\tau(q)$ survived at $(12,0)$ and $(14,0)$.

**Result B (exact, $b \ge 1$, $a + b \le 10$).** The remainder $T_{a,b} = E/(q(q-1)) + \text{product} - \text{Eis} - \text{endoscopy}$ is a polynomial for $(3,1), (5,1), (4,2), (3,3), (6,2), (5,3), (4,4), (6,4), (5,5)$ and a polynomial plus $\Gamma_0(2)$ motives of weight $8$ and $10$ for $(7,1)$: $t_8(q^2 - q)$; $(9,1)$: $t_8(1 - q) + t_{10}(q^2 - q)$; $(8,2)$: $t_8(1 - 2q + q^3)$; $(7,3)$: $t_8(1 - q)$ (`genus2_fit7.py`, `genus2_fit7.log`, exact with $\ge 12$ held-out primes). Reading: for $b \ge 1$ the endoscopic motive $S[\Gamma_0(2), a-b+2]$ enters with $\mathbb L^{b}$ where Conj. 8.1 has $\mathbb L^{b+1}$ (the $t_8(q^2 - q)$ at $(7,1)$ is exactly $-\mathbb L^2 \to -\mathbb L$), and the Eisenstein polynomial of the marked stack differs from Cor. 4.5 by small explicit polynomials ($(3,1)$: $3q^2 - 4q + 1$; $(5,1)$: $3(q-1)^2$); the extra $t_8$ pieces at $(9,1), (8,2), (7,3)$ are weight $a + b - 2$, i.e. $S[\Gamma_0(2), b + 2]$-type and $S[\Gamma_0(2), a + 3]$-type terms with the two-cusp Eisenstein bookkeeping of $Y_0(2)$ inside the boundary of the marked stack. Every coefficient is an integer and every term a motive of $\Gamma_0(2)$: **no family statistic of the quintic family up to $a + b = 10$ needs anything beyond level 2 elliptic motives and polynomials.** Status: computed (exact on 19 primes, $\ge 12$ held out per fit); the $b \ge 1$ bookkeeping is read off, not derived.

**Why the power sums failed (section 13b, 21).** $G_{12}$ is a sum over all $(a,b)$ with $a + b \le 12$ of the $E_{a,b}$ with $\mathrm{USp}(4)$ coefficients; the product-locus Künneth terms $t_{i+2}^{(2)}\, t_{j+2}^{(1)}$ and the $\mathbb L$-shifted motives all enter at once, and a Laurent basis in $\tau, a_{16}, a_{18}$ cannot see $\Gamma_0(2)$ forms. One local system at a time, each sum has one or two cusp terms.

**$a + b = 12, 14$:** running (`genus2_fit7_1214.log`); the level-2 Siegel traces with characters $s[6], s[5,1]$ (database, `writeup/data/study/siegel/level2/`) are in the basis for the genuine forms at $(4,7)$, $(2,9)$, $(8,6)$, $(6,7)$, $(10,5)$, $(4,8)$.

**Result C (registered loop 10, first case).** At $(8,4)$ the theory remainder is
$$T_{8,4} = 17 - 7q - 6q^2 - 4q^3 - 3q^4 + 3q^5 + t_8(q)\,(2 - q - q^2) \;-\; \lambda^{s[5,1]}_{(4,7)}(q),$$
exact on all 19 primes (8 held out), with $\lambda^{s[5,1]}_{(4,7)}$ the Hecke trace of the one genuine level-2 vector-valued Siegel cusp form of weight $(4,7)$ with $S_6$-character $s[5,1]$ (database `writeup/data/study/siegel/level2/L2_j4_k7.json`, e.g. $\lambda(3) = -504$, $\lambda(7) = -1554224$). Coefficient $-1$ and no $\mathbb L$-shift, as registered before the fit (PLAN log, loop 10): **the quintic family sees the genuine level-2 Siegel forms, one copy each, in odd degree.** $(7,5)$ and $(6,6)$: no Siegel term (none exists with these characters), remainder polynomial $+ t_8(1 - q)$ resp. pure polynomial. The remaining registered cases and the $b \ge 1$ bookkeeping at $a + b \ge 12$ (where $\tau$ enters with an extra $-(q-1)$) are being fitted.

**Result D ($a + b = 12$, $b = 1, 2$; `fit_111.log`, `linfit.py`).** $T_{11,1} = 9 - 12q + 3q^2 + \tau(q)(3q^2 - 4q + 1) + t_{10}(q)(1 - q) + t_8(q)(1 - q)$ (exact, 19 primes, 9 held out) and $T_{10,2} = 15 - 11q - 7q^2 + 3q^3 + t_8(q)(2 - q - q^2) + t_{10}(q)(q^3 - 2q + 1)$ (19 primes, 1 held out, all coefficients integers). Together with Result B the $b \ge 1$ bookkeeping reads: the endoscopic motive of weight $a - b + 2$ carries $\mathbb L^{b+1} - \mathbb L$ relative to Conj. 8.1 (i.e. it enters with $-\mathbb L$), and the $\Gamma_0(2)$ motives of the lower weights $a + b - 2, a + b - 4$ (and $S[1, a+b]$) enter with $(1 - \mathbb L)$ or $(1 - \mathbb L)(2 + \mathbb L)$; a derivation from the boundary strata of $\mathcal M_2(w_1)$ is still to be done. $(9,3)$ and the $a + b = 14$ systems with $b \ge 1$ need more primes than 19 (unknowns $\ge 19$); histograms for $q = 79$–$103$ are being computed.

**Validation (second, separate script).** `fq_quadratic/validate_E.py` enumerates all $q^5 - q^4$ monic squarefree quintics directly (no affine slice, no histogram), counts points over $\mathbb F_q$ and $\mathbb F_{q^2}$ by evaluation, and sums the trace polynomials: at $q = 7$ the values $E_{7,1}, E_{11,1}, E_{10,2}, E_{8,4}, E_{14,0}$ agree with the histogram pipeline to the last digit (`validate_E_7.log`); at $q = 11$ likewise for $E_{12,0}, E_{11,1}, E_{10,2}, E_{8,4}, E_{14,0}$ (`validate_E_11.log`).

**The quintic variance sum $H_5$ in closed form (`h5_fit.py`, `h5_fit.log`).** $H_n = \sum_h (s_n(h) - s_1(h))^2$ (section 14) from the same histograms: $H_5(3) = 205200$, and exactly on the 19 primes (4 held out)
$$H_5(q) = q(q-1)\big[4q^8 + 2q^7 + 2q^6 + 4q^5 + q^4 + 2q^3 + q^2 + (q+1)\,\tau(q)\big].$$
The $\Gamma_0(2)$ motives of weight 8 and 10 that occur in the individual $E_{a,b}$ cancel in this combination; only $\tau$ survives, with the same factor $(q+1)$ as in $G_{10}$ (section 13b). $H_7(3) = 1143072$ reproduces the value used in section 14; its closed form (which must contain $\lambda^{s[5,1]}_{(4,7)}$ through $E_{8,4}$) needs the primes beyond 73.

**Result E (loop 10 closed, 24 Dec 01:10 UTC; `linfit.py` with `RULE=1 RULE3=1 ENDO=plain`, `rule_final.log`, 21 primes $3 \le q \le 83$).** Every local system $V_{a,b}$ with $a + b \le 14$ is now exact. For $b \ge 1$ the theory remainder $T_{a,b}$ has the form
$$T_{a,b} = P_{a,b}(q) + c_{a,b}(q)\,\tau(q) + (\mathbb L^{b+1} - \mathbb L)\big[E^{\rm pl}_{a,b} + (1 - \tau_{1,k})E^{\pm}_{a,b}\big] + \sum_{r \ge 1} \Big[\sum_{e=1}^{\min(b,\,r,\,a+2-w)} (1 - \mathbb L^e)\Big] S[\Gamma_0(2), w]^{\rm new}\Big|_{w = a+b-2r} - \lambda^{s[5,1]}_{(a-b,\,b+3)},$$
with $k = a+b+4$, $k' = a-b+2$, $E^{\rm pl} = \tau_{1,k} S[\Gamma_0(2),k']^{\rm new} + (2\tau_{1,k} + \tau_{2,k}) S[1,k']$ (the part of Conj. 8.1 without sign split), $E^{\pm} = \tau^-_k S^+[k'] + \tau^+_k S^-[k']$ (the sign-split part), $\lambda$ the trace of the genuine level-2 Siegel form with character $s[5,1]$ (present at $(8,4), (12,2), (11,3), (10,4), (9,5), (8,6)$, coefficient $-1$ in all six, as registered), $P_{a,b}$ an integer polynomial of degree $\le b + 3$ with leading coefficient $3$ for $b \ge 1$, $a > b$ ($2$ for $a = b$), and $c_{a,b} \in \{0, 1 - \mathbb L, 4(1 - \mathbb L), (1-\mathbb L)(5 + \mathbb L)\}$ at $(11,1), (13,1)/(11,3), (12,2)$, else $0$. Reading: relative to Conj. 8.1 the plain endoscopic part enters with $\mathbb L$ instead of $\mathbb L^{b+1}$, the sign-split part keeps $\mathbb L^{b+1}$ exactly when $S_k(\mathrm{SL}_2(\mathbb Z)) \ne 0$ (both agree for $b = 0$, where Result A holds verbatim), and the boundary of the marked stack adds the $(1 - \mathbb L^e)$ ladder of lower-weight $\Gamma_0(2)$ newforms. Held out: 7–13 primes per system; all coefficients integers. Status: **computed, exact on 21 primes**; the $b \ge 1$ rule is read off and awaits a derivation from the boundary strata; the $b = 0$ formula is Bergström–Faber–van der Geer's (Cor. 4.5 + Conj. 8.1 restricted to $s[6] + s[5,1]$) plus the product-locus term, so the exactness is an independent check of their conjecture in 7 local systems up to weight 14.

| $(a,b)$ | $P_{a,b}(q)$ | $\tau$ | Siegel |
|---|---|---|---|
| (7,1) | $3q^2 - 8q + 5$ | | |
| (9,1) | $3q^2 - 10q + 7$ | | |
| (11,1) | $3q^2 - 12q + 9$ | $(1-q)\tau$ | |
| (13,1) | $3q^2 - 14q + 11$ | $4(1-q)\tau$ | |
| (8,2) | $3q^3 - 5q^2 - 9q + 11$ | | |
| (10,2) | $3q^3 - 7q^2 - 11q + 15$ | | |
| (12,2) | $3q^3 - 9q^2 - 13q + 19$ | $(5 - 4q - q^2)\tau$ | $-\lambda_{(10,5)}$ |
| (7,3) | $3q^4 - 3q^3 - 4q^2 - 9q + 13$ | | |
| (9,3) | $3q^4 - 5q^3 - 6q^2 - 11q + 19$ | | |
| (11,3) | $3q^4 - 7q^3 - 8q^2 - 13q + 25$ | $4(1-q)\tau$ | $-\lambda_{(8,6)}$ |
| (6,4) | $3q^5 - q^4 - 2q^3 - 4q^2 - 5q + 9$ | | |
| (8,4) | $3q^5 - 3q^4 - 4q^3 - 6q^2 - 7q + 17$ | | $-\lambda_{(4,7)}$ |
| (10,4) | $3q^5 - 5q^4 - 6q^3 - 8q^2 - 9q + 25$ | | $-\lambda_{(6,7)}$ |
| (7,5) | $3q^6 - q^5 - 2q^4 - 4q^3 - 2q^2 - 7q + 13$ | | |
| (9,5) | $3q^6 - 3q^5 - 4q^4 - 6q^3 - 4q^2 - 9q + 23$ | | $-\lambda_{(4,8)}$ |
| (8,6) | $3q^7 - q^6 - 2q^5 - 4q^4 - 2q^3 - 4q^2 - 5q + 15$ | | $-\lambda_{(2,9)}$ |
| (6,6) | $2q^7 - 2q^4 - q^2 - q + 3$ | | |
| (7,7) | $q^9 + 3q^8 - 2q^5 - 2q^3 + q^2 - 3q + 5$ | | |

The polynomials themselves are regular in $a$ for fixed $b$ (for $b = 1$: $3q^2 - (a+1)q + (a-2)$; for $b = 2$: $3q^3 - (a-3)q^2 - (a+1)q + (2a-5)$; and so on), i.e. the marked stack's Eisenstein polynomial is linear in $a$, as Cor. 4.5 is.

**Result F: the $d = 2n-4$ variance for $n = 7$ in closed form (`h7_closed.py`, `h7_symbolic.py`, `v710.log`; 22 primes $q \le 89$).** The assembled closed forms $E_{a,b}$ (Results A–E as code, `h7_closed.py`, re-verified against the data for all 25 systems on 22 primes, `h7_verify.log`) give $H_7 = \sum_h (s_7 - s_1)^2$ exactly: $(s_7 - s_1)^2$ decomposes into the characters with $c_{0,0} = q(4q^6+1)$, $c_{2,0} = 2q^3 + 1$, $c_{1,1} = 1$, $c_{4,2} = -2q$, $c_{8,0} = -2$, $c_{6,2} = 2$, $c_{4,4} = -2q^3$, $c_{10,0} = -q^2$, $c_{6,4} = 2q^2$, $c_{11,1} = q$, $c_{7,5} = -2q$, $c_{14,0} = 1$, $c_{13,1} = -1$, $c_{7,7} = 2$ (no free parameter), and
$$\frac{H_7(q)}{q(q-1)} = q^2(q+1)(4q^7 - 4q^6 + 2q^5 - q + 1) - q^3\,\tau(q) + a_{16}(q) - 2a_{18}(q) + q^2\,t^{+}_{14}(q) - q\,t^{+}_{16}(q),$$
with $a_k$ the trace of $T_q$ on $S_k(\mathrm{SL}_2(\mathbb Z))$ and $t^+_k$ on the $w_2 = +1$ newforms of $S_k(\Gamma_0(2))$ (weights 14 and 16, one form each). **No genuine Siegel form and no $\Gamma_0(2)$ form of weight 8 or 10 survives in $H_7$**: the local systems that carry $\lambda^{s[5,1]}$ ($(8,4)$ etc.) have coefficient $0$ in the decomposition. Hence, by section 14,
$$1 - V'(q;7,10) = \frac{q^{14} - 2q^{11} - 4q^8 - 7q^7 + q^4 + 7q + q^4\tau(q) - q^3 a_{16}(q) + 2q\,a_{18}(q) - q^3 t^+_{14}(q) + q^2 t^+_{16}(q)}{7q\,(q^6-1)(q^7-1)},$$
which reproduces the exact table value $V'(3;7,10) = 24525/28418$. Reading: the variance of the real-character sums of the degree-7 irreducibles at conductor degree $10 = 2n - 4$ is $1/7$ plus a rational correction plus five Hecke traces, of level 1 (weights 12, 16, 18) and of $\Gamma_0(2)$ (weights 14, 16): the genus-2 conductors bring level-2 elliptic motives, not Siegel forms, into the prime-sum variance. Status: computed (every ingredient exact on 22 primes; the only non-derived step is the read-off $b \ge 1$ rule inside the $E_{a,b}$). This completes the chain $d = 2n-1$ (theorem), $2n-2 = 2n-3$ (theorem given the Hecke-trace moments), $2n-4$ (now explicit for $n = 7$; $n = 5$ has $d = 6 = n+1$ outside identity (1)).

**Result E' (correction of Results B–E, 24 Dec 01:00 UTC; `clean_twist.log`, `h7_verify.log`).** The product-locus term of the dictionary was missing a Tate twist: the summand $V_i \boxtimes V_j$ of $V_{a,b}|_{\mathrm{Sp}_2 \times \mathrm{Sp}_2}$ carries the multiplier power $\nu^{(a+b-i-j)/2}$, so its contribution is $e_c(Y_0(2), V_i)\, e_c(A_1, V_j)\, \mathbb L^{(a+b-i-j)/2}$, not the untwisted product (`branch_test.py`: the untwisted branching fails the character identity for every $b \ge 1$, e.g. $V_{1,1} = V_1 \boxtimes V_1 + \mathbb L$, not $+1$; for $b = 0$ all summands have $i + j = a$ and no twist occurs, which is why Result A was unaffected). With the twist, the dictionary
$$\frac{E_{a,b}(q)}{q(q-1)} = \mathrm{Eis}_{a,b} - \big[Y_0(2) \times A_1\big]^{\rm tw}_{a,b} + \mathrm{Endo}_{a,b} + \mathrm{Lift}_{a,b} - \lambda^{s[5,1]}_{(a-b,\,b+3)}(q) + \delta_{a=b}\,\big(c_b(\mathbb L^{b+1} + \mathbb L^{b+2}) - 1\big)$$
holds **with zero remainder** for every $a > b \ge 1$, $a + b \le 14$ (21 systems, 10–15 primes held out, 22 primes $3 \le q \le 89$), where $\mathrm{Eis}$ is Bergström–Faber–van der Geer Cor. 4.5, $\mathrm{Endo}$ is their Conj. 8.1 ($s[6] + s[5,1]$ part) **verbatim, with $\mathbb L^{b+1}$**, $\mathrm{Lift}$ the $a = b$ lift term of `w1_theory.py`, and $c_b = 0, 1, 2$ for $b \le 2$, $3 \le b \le 6$, $b = 7$ (empirical; the $a = b$ case needs the level-2 Saito–Kurokawa bookkeeping, not derived). The "rules" of Results B–E (the $\mathbb L$ versus $\mathbb L^{b+1}$ endoscopy, the $(1 - \mathbb L^e)$ ladder, the $\tau$ patterns, the polynomials $P_{a,b}$) were exact descriptions of the missing twist $\sum c_{ij}\, e_i e_j (\mathbb L^{(a+b-i-j)/2} - 1)$ and are withdrawn; the six Siegel coefficients $-1$ stand (the twist is a combination of elliptic motives and cannot produce a Siegel trace). `h7_closed.py` now assembles every $E_{a,b}$ from this dictionary alone and reproduces all 25 systems on 22 primes and $H_7$ (Result F unchanged). Status: **computed, exact on 22 primes; the formula is BFvdG's conjecture, so this is an independent check of Cor. 4.5 + Conj. 8.1 in 28 local systems up to weight 14, with the $s[5,1]$ forms confirmed at coefficient $-1$ in six of them.** Lesson (FINDINGS): an exact integer fit with read-off rules can be an artefact of a missing normalisation; it was caught by a second family and an independent theorem (Result G).

**Result G: $M_2$ from the two families equals Petersen's theorem (`m2_check.py`, `m2_check.log`, `a11_fit.py`, `a11_verify.log`; sextic histograms `sextic_hist.py`, brute-force checked at $q = 3, 7$).** Let $E^{(6)}_{a,b}(q) = \sum_{r\ \mathrm{monic\ sqfree\ sextic}} \mathrm{Tr}(\mathrm{Frob} \mid V_{a,b}(y^2 = r))$. Every squarefree binary sextic form is $(q-1)$ twists of a monic sextic or quintic, and $V_{a,b}$ ($a+b$ even) is twist-invariant, so
$$e_c(M_2, V_{a,b})(q) = \frac{E^{(6)}_{a,b}(q) + E^{(5)}_{a,b}(q)}{q\,(q^2 - 1)}$$
(the group is $\mathrm{GL}_2 \times \mathbb G_m$ modulo the diagonal, order $q(q-1)(q^2-1)$; check $(0,0)$: $q^3$). Petersen's theorem (Faber–van der Geer conjecture) gives $e_c(A_2, V_{a,b}) = -S[a-b, b+3] - s_{a+b+4} S[a-b+2]\mathbb L^{b+1} + s_{a-b+2} - s_{a+b+4}\mathbb L^{b+1} - S[a+3] + S[b+2] + \tfrac12(1 + (-1)^a)$, and $e_c(A_{1,1}, V_{a,b})$ was computed by brute force over elliptic curves over $\mathbb F_q$ and $\mathbb F_{q^2}$ (the twisted sector: Frobenius composed with the swap, char. polynomial $x^4 - t_{q^2}x^2 + q^2$). Result: $e_c(M_2)$ from the data equals $e_c(A_2) - e_c(A_{1,1})$ for **all 35 systems $(a,b) \ne (0,0)$, $a + b \le 14$, at all 7 primes $q \le 23$**, provided $S[0,10]$ is read as the Saito–Kurokawa motive $S[18] + \mathbb L^8 + \mathbb L^9$ (the alternative $0$ fails at $(7,7)$ by exactly that amount). This is an independent confirmation of the (a1, a2) conventions, the Sp(4) characters and the normalisations of both families, by a proved theorem. Along the way the brute-force $A_{1,1}$ values were matched exactly (36 systems, 7 primes) by
$$e_c(A_{1,1}, V_{a,b}) = \sum_{i > j} m_{ij}\, e_1(i) e_1(j)\, \mathbb L^{\frac{a+b-i-j}{2}} + \sum_i m_{ii}\, \mathbb L^{\frac{a+b}{2} - i}\, \tfrac12\big(e_1(i)^2 + (-1)^b \psi^2 e_1(i)\big),$$
$e_1(i) = e_c(A_1, V_i)$, $\psi^2$ the Adams operation (Frobenius at $q^2$; $\mathrm{Tr}\,T_{q^2}$ from PARI, `pari_tr2.json`): $\Lambda^2$ of the motive $S[i+2] + 1$ for $b$ even, $\mathrm{Sym}^2$ for $b$ odd (literature: this is the shape of Petersen's $A_{1,1}$ formula; not claimed new).

**Result H: the sextic family is closed by theorem (corollary of G and E').** $E^{(6)}_{a,b} = q(q^2 - 1)\,[e_c(A_2, V_{a,b}) - e_c(A_{1,1}, V_{a,b})] - E^{(5)}_{a,b}$ with the right side explicit; together with E' every family sum of both genus-2 families up to weight 14 is a finite sum of Hecke traces of levels 1 and 2 and six level-2 Siegel forms. The $d = 2n - 5$ step of section 14 (sextic conductors) follows in Result I. With $q = 29, 31$ added (`sextic_hist2.log`) the $M_2$ test holds at 9 primes.

**Result I: $d = 2n-5$ closed for $n = 7$; the step from $d = 10$ to $d = 9$ is two Atkin–Lehner-plus newforms (`general_2n5.py`, `sextic_check.py`, `h6_symbolic.py`, `v79.log`).** For a squarefree sextic $r$ (two rational points at infinity) $L(u, \chi_r) = (1-u)P_C(u)$, and for prime $n$ the degree-$n$ sum is again $nT_r = -(s_n - s_1)$ (checked by Jacobi symbols at $q = 3$, $n = 7$: $\sum_r T_r^2 = 87264 = H^{(6)}_7(3)/49$). Hence $W_6 = W_6^{\rm sf} + qW_4^{\rm sf} + q^2W_2^{\rm sf} + q^3W_0$ with $W_6^{\rm sf} = H^{(6)}_n/n^2 - I_n q^5(q-1)$, $H^{(6)}_n = \sum_{r}(s_n - s_1)^2$, and identity (1) at $d = 2n-5$ gives (symbolic, `general_2n5.log`)
$$1 - V'(q; n, 2n-5) = \frac{N_{\rm free}(q,n) - H_n + H^{(6)}_n/(q-1)}{n\,(q^n - q)(q^n - 1)},$$
checked against the exact table at $(3, 7, 9)$: $V' = 24885/28418$. The sextic sum has the closed form (from Result H with the same decomposition coefficients $c_{ab}$ as $H_7$; checked against the sextic histograms at all 9 primes $q \le 31$)
$$\frac{H^{(6)}_7}{q(q-1)} = q^3(q+1)(4q^7 - 4q^6 + 2q^5 - q + 1) - q^4\tau + q\,a_{16} - 2q\,a_{18} - q^2 t^+_{14} + q\,t^+_{16} = q\cdot\frac{H_7}{q(q-1)} - 2q^2 t^+_{14} + 2q\,t^+_{16},$$
i.e. the sextic family is $q$ times the quintic family except for the two $w_2 = +1$ newforms of $\Gamma_0(2)$ (weights 14 and 16), whose sign flips. Consequently
$$1 - V'(q;7,9) = \frac{q^{13} - 2q^{10} - 4q^7 - 7q^6 + q^3 + 7 + q^3\tau(q) - q^2 a_{16}(q) + 2a_{18}(q) + q^3 t^+_{14}(q) - q^2 t^+_{16}(q)}{7\,(q-1)(q^6-1)(q^7-1)},\qquad
\big(1 - V'(q;7,9)\big) - \big(1 - V'(q;7,10)\big) = \frac{q\,(q\,t^+_{14}(q) - t^+_{16}(q))}{7\,(q-1)^2\,(q^2-q+1)(q^2+q+1)(q^6+q^5+\dots+1)}.$$
Reading: in genus 1 the two conductor degrees $2n-2$ and $2n-3$ give the same variance (section 12); in genus 2 the degrees $2n-4$ and $2n-5$ differ, and the whole difference is carried by the level-2 newforms with Atkin–Lehner sign $+1$ (the odd-weight-free part of the sign-split endoscopy). Status: computed (all ingredients exact on 9–22 primes; the formula reproduces the independent exact value at $q = 3$). The $n = 7$ staircase of the exact table (0.8757, 0.8630, 0.8592, 0.8592 at $d = 9, 10, 11, 12$) is now explained term by term: $d = 11 = 12$ by genus 1, $d = 10$ by the five Hecke traces of Result F, $d = 9$ by the same five with the two plus-forms flipped.

**Result J: the dictionary to weight 22, and $n = 11$ in closed form (`fit22.py`, `fit22.log`; `hn_closed.py`, `hn_symbolic.py`, `h6n_symbolic.py`, `vn.py`, `v11.log`; 23 primes $q \le 97$ for the quintic family, 9 primes $q \le 31$ for the sextic family).** Registered before the fit (docstring of `fit22.py`): for $a > b$ the remainder of the twisted dictionary is minus the sum of the traces of *all* genuine level-2 Siegel forms of weight $(a-b, b+3)$ with $S_6$-character $s[6]$ or $s[5,1]$, nothing else. Outcome: **38 of 38 systems with $16 \le a+b \le 22$ pass with $T \equiv 0$ on 23 primes**, including systems with several $s[6]$ and $s[5,1]$ forms at once (`fit22.log` lists the characters present at each weight; the forms with the other $S_6$-characters never enter). For $a = b$: $T = -1 + c_b(\mathbb L^{b+1} + \mathbb L^{b+2})$ with $c_8, \dots, c_{11} = 1, 2, 2, 3$ (empirical table; the level-2 lift bookkeeping is not derived). Reading: $E_{a,b}/(q(q-1)) = e_c(A_2[2], V_{a,b})^{S_5} - [Y_0(2) \times A_1]^{\rm tw}_{a,b}$, the marked Weierstrass point being the $S_5 \subset S_6 = \mathrm{Sp}(4, \mathbb F_2)$ symmetry; the conjecture of Bergström–Faber–van der Geer restricted to $S_5$-invariants is confirmed through weight $a+b+4 = 26$ in 68 local systems (status: computed; the quintic point counts are our own, the formula is theirs).

With this the full machine runs for $n = 11$: the decomposition of $(s_{11} - s_1)^2$ has the same fifteen local systems as $n = 7$, with the regular law (checked for $n = 7, 11$; conjectured for all prime $n \ge 7$)
$$c_{0,0} = q(4q^{n-1} + 1),\ c_{2,0} = 1\ (+2q^3 \text{ when } n = 7),\ c_{1,1} = 1,\ c_{n-5,0} = 2q^3,\ c_{n-3,2} = -2q,\ c_{n+1,0} = -2,\ c_{n-1,2} = 2,\ c_{n-3,n-3} = -2q^3,\ c_{2n-4,0} = -q^2,\ c_{n-1,n-3} = 2q^2,\ c_{2n-3,1} = q,\ c_{n,n-2} = -2q,\ c_{2n,0} = 1,\ c_{2n-1,1} = -1,\ c_{n,n} = 2,$$
and $H_{11}$, $H^{(6)}_{11}$ are exact on all primes (23 resp. 9). The variance at $d = 2n - 4 = 18$ and $d = 2n-5 = 17$ (`v11.log`; the same code reproduces both $n = 7$ table values):
$$1 - V'(q;11,18) = \frac{N_{18}}{11\,(q-1)(q^{10}-1)(q^{11}-1)},\quad N_{18} = (q+1)R_{18}(q) + q^3 a_{20} + q^2(q-2)a_{22} - q(q-2)a_{24} + 2a_{26} + q\,\lambda_{(18,4)} - \lambda_{(20,4)} + 2q^2\lambda_{(2,11)} - 2q\,\lambda_{(2,12)} + 2q^3 t^-_{10} - 2q\,t^-_{14} + q^3 t_{20} - 2q^3 t^-_{20} - q^3 t^+_{20} - q^2 t^-_{22} - 2q^2 t^+_{22} + 2q\,t^+_{24},$$
with $R_{18}$ an explicit integer polynomial of degree 20 (`v11.log`), $\lambda_{(j,k)}$ the trace of $T_q$ on the genuine level-2 Siegel forms of weight $(j,k)$ with character in $\{s[6], s[5,1]\}$, $t_k$, $t^\pm_k$ the $\Gamma_0(2)$-newform traces; and $1 - V'(q;11,17)$ with the same seventeen terms and coefficients $q^3, 3q^3, -3q^2, 2, -q^2, q, -2q^3, 2q^2, -2q^4, 2q^2, -q^4, 2q^4, q^4, q^3, 2q^3, -2q^2$ and a different polynomial. **For $n = 11$, unlike $n = 7$, four genuine Siegel modular forms of degree 2 survive in the variance of the prime sums**: the forms of weight $(2n-4, 4)$, $(2n-2, 4)$, $(2, n)$, $(2, n+1)$ (for $n = 7$ these spaces have no $S_5$-invariant genuine form, which is why Result F has none). Status: computed ($H_{11}$ and $H^{(6)}_{11}$ exact on the data; no independent exact table exists for $n = 11$, the identity-(1) machinery is validated by the $n = 7$ values).

**Database note (from Result G at $a+b \le 22$).** With Petersen's theorem, the level-1 genuine forms and the SK lifts (for $b$ odd), $e_c(M_2)$ from the two families matches in every system $(a,b) \ne (0,0)$, $a+b \le 22$, at every prime $q \le 31$, except $(14,6)$ at $q = 19$ alone, where data $-$ prediction $= 1584071007510160 = 2 \times 792035503755080 = 2\lambda_{(8,9)}(19)$: the trace of $T(19)$ on $S_{8,9}(\mathrm{Sp}_4(\mathbb Z))$ listed at smf.compositio.nl has the wrong sign (should be $-792035503755080$). All other 59 traces of that form, and all other forms, agree.

**Reading for $\mathbb Z$ (`zsize.py`-style check in `zsize.log`).** In $1 - V'(q; n, d)$ the modular part is of relative size $q^{-n/2}$: for $n = 7$, $d = 10$ it is $4\,\%$ of the total at $q = 3$, $10^{-3}$ at $q = 7$, $10^{-7}$ at $q = 101$, while the rational part tends to $1/n$ (the flat law $(I_n - 1)/q^n$) with the $d$-dependence entering at relative order $q^{-3}$ ($1 - V'(q;7,10) \approx \tfrac17(1 - 2q^{-3} - 4q^{-6} - \dots)$). Translated to $\mathbb Z$ ($n\ln q \leftrightarrow \ln P$): the Hecke traces and Siegel forms are the square-root-cancellation level $P^{-1/2}$ of the statistic itself, below any measurable law; what is measurable in $\mathbb Z$ is the rational part, and its $q \to \infty$ limit is flat in $d$. So the $u$-dependence of $c(u)$ in KNOTS section 9 cannot come from the fixed-$q$ fine structure found here; it must come from the terms that survive $q \to \infty$ at fixed $u = d/n$, i.e. from the distribution of the irreducibles modulo the dual moduli of degree $\le 2n + 1 - d$ (the correction already identified in the In short). Conclusion for the project: the $\mathbb F_q[t]$ dictionary is complete and exact, but its content beyond the leading term is arithmetic noise of modular origin, not a principle that reconstructs the primes; the next lever for $\mathbb Z$ is the equidistribution correction, not more modular forms.

**Result K: $n = 13$ (`fit26.log`, `hn_closed13.log`, `hn_symbolic13.log`, `h6n_symbolic13.log`, `v13.log`; 24 primes $q \le 101$ quintic, 9 primes sextic).** The registered prediction P1 holds at $a + b = 24, 26$ as well (25/25, $T \equiv 0$), so the dictionary is exact in all 84 systems $a > b$, $a+b \le 26$; the $M_2$ test (Result G) extends to all 104 systems $a+b \le 26$ with the Saito–Kurokawa motive $S[2k-2] + s_{2k-2}(\mathbb L^{k-2} + \mathbb L^{k-1})$ and the genuine level-1 forms (the database's (8,9) sign at $q = 19$ remains the only disagreement). The decomposition law of Result J holds for $n = 13$ (and, with the expected overlaps of indices, for $n = 3, 5$; `decomp_law.log`). $H_{13}$ and $H^{(6)}_{13}$ are exact on all primes, and
$$1 - V'(q;13,22),\quad 1 - V'(q;13,21)$$
are explicit (`v13.log`): six level-1 traces ($a_{12}, a_{16}, a_{24}, a_{26}, a_{28}, a_{30}$), the $\Gamma_0(2)$ newforms of weights $10^-, 16^+, 24, 26, 28$, **seven genuine level-2 Siegel forms** of weights $(0,16), (10,5), (22,4), (24,4), (26,3), (2,13), (2,14)$, and, at $d = 21$ only, **two genuine level-1 Siegel forms** of weights $(24,4)$ and $(2,14)$ (they enter through the sextic family, i.e. through $e_c(A_2)$ itself; the quintic family never sees level-1 genuine forms, their $S_5$-invariant part being zero). Pattern across $n = 7, 11, 13$ for $d = 2n-4$: level-1 weights $\{2n-2, 2n, 2n+2, 2n+4\}$ plus, for $n = 13$, the low weights 12 and 16 through $c_{n-5,0}$ and $c_{n-3,2}$; level-2 Siegel weights $(2n-4,4), (2n-2,4), (2,n), (2,n+1)$ together with $(0, n+3)$, $(n-3, 5)$, $(2n, 3)$ when those spaces have $S_5$-invariant genuine forms. Status: computed ($n = 13$ has no exact table; the machinery is the one that reproduces the four $n = 7$ values).

**Result L: the decomposition law is a theorem (`brauer_law.py`, `brauer_law.log`).** Write $s_k = \sum_i(x_i^k + x_i^{-k})$ for the normalised Frobenius eigenvalues $x_i = \alpha_i/\sqrt q$ of a genus-2 curve, so that the unnormalised trace is $\mathrm{Tr}(\mathrm{Frob}^k) = q^{k/2}s_k$ and $(\mathrm{Tr}\,\mathrm{Frob}^n - \mathrm{Tr}\,\mathrm{Frob})^2 = q^ns_n^2 - 2q^{(n+1)/2}s_ns_1 + qs_1^2$. Each of the three products is a sum of $W$-orbits of monomials $x^\mu$ with $\mu \in \{(\pm 2n,0), (\pm n,\pm n), (\pm(n+1), 0), (\pm n, \pm 1), (\pm 2, 0), (\pm 1,\pm 1), (0,0)\}$ (with multiplicities), and Brauer's formula $\sum_{\mu \in W\lambda}x^\mu = \sum_{\mu \in W\lambda}A_{\mu+\rho}/A_\rho$ with $\rho = (2,1)$ straightens every orbit into a signed sum of Weyl characters $\chi_{a,b}$; since $\mathrm{Tr}(\mathrm{Frob}\mid V_{a,b}) = q^{(a+b)/2}\chi_{a,b}$, the result is exactly a decomposition $\sum c_{a,b}(q)\,\mathrm{Tr}(\mathrm{Frob}\mid V_{a,b})$ with $c_{a,b} \in \mathbb Z[q]$. The script performs this (exact symbolic in $q$) and reproduces the computed law of Results J and K term by term for $n = 3, 5, 7, 11, 13$: the fifteen systems $(0,0), (2,0), (1,1), (n-5,0), (n-3,2), (n+1,0), (n-1,2), (n-3,n-3), (2n-4,0), (n-1,n-3), (2n-3,1), (n,n-2), (2n,0), (2n-1,1), (n,n)$ with coefficients $q(4q^{n-1}+1), 1, 1, 2q^3, -2q, -2, 2, -2q^3, -q^2, 2q^2, q, -2q, 1, -1, 2$. For $n \ge 8$ no straightening coincidence occurs (all $\mu + \rho$ have distinct nonzero absolute coordinates), so the list is uniform in $n$; $n = 7$ ($c_{2,0} = 1 + 2q^3$, the orbit $(n-5, 0) = (2,0)$ merges) and $n = 3, 5$ are the degenerate cases, also reproduced. Status: **proved** (a formal identity of Weyl characters; point counts play no role). Consequence: $H_n = \sum_h(\mathrm{Tr}\,\mathrm{Frob}^n_h - \mathrm{Tr}\,\mathrm{Frob}_h)^2 = \sum c_{a,b}(q)E_{a,b}(q)$ for every $n$, and with the dictionary (Result E') the variance $V'(q;n,2n-4)$, $V'(q;n,2n-5)$ is explicit for every odd prime $n$ once the Siegel traces of weights $(a-b, b+3)$ for the fifteen systems are known: level-1 $S_{2n-2}, S_{2n}, S_{2n+2}, S_{2n+4}$, $S_{n+5}, S_{n+9}$ (through $(n-5,0)$ and $(n-3,2)$), and level-2 Siegel weights $(2n-4,4), (2n-2,4), (2,n), (2,n+1), (0,n+3), (n-3,5), (2n,3), (2n-6,3), (2n-4,3), (2n+2,3), (2n-2,3), (0,n), (2,3), (0,3), (0,4)$. For a fixed-$q$, $n \to \infty$ statement the growth of these spaces (dimension $\sim n^3$) is the obstacle; for fixed $n$, $q \to \infty$ the modular terms are $O(q^{-n/2})$ relative (Reading for $\mathbb Z$ above) and $1 - V' \to 1/n$.

**Result M: the $a = b$ term is Bergström–Faber–van der Geer's Conjecture 8.3 (`ab_term.log`; source: arXiv 0803.0917v2, Section 8, read on 24 Dec 02:50 UTC).** Their Conjecture 8.3 states for $l = m$, $k := 2m + 4$, that the expanded endoscopic part of $e_c(A_2[2], V_{m,m})$ is $\mathbb L^{m+1}(\mathbb L + 1)\cdot[\tau^+_k s[1^6] + \tau_{4,k}s[3^2] + \tau^-_k s[5,1]]$ for $m$ odd and $\mathbb L^{m+1}(\mathbb L+1)\cdot[(\tau^-_k + \tau_{1,k})s[2^3] + (\tau^+_k + \tau_{1,k})s[4,2] + \tau_{1,k}s[6]]$ for $m$ even, with $\tau_{N,k} = \dim S_k(\Gamma_0(N))^{\rm new}$ and $\tau^\pm_k$ the $w_2$-eigenspaces of $S_k(\Gamma_0(2))^{\rm new}$. The $S_5$-invariant part (restriction $S_6 \to S_5$: only $s[6]$ and $s[5,1]$ contain the trivial representation, once each) is $\tau^-_{2b+4}$ for $b$ odd and $\tau_{1,2b+4}$ for $b$ even. In our bookkeeping the level-1 Saito–Kurokawa lifts for $b$ odd are already subtracted inside the lift term ($-a_k - s_k(\mathbb L^{b+2} + \mathbb L^{b+1})$ with $s_k = \tau_{1,2b+4}$), so the empirical table must equal $c_b = \tau^-_{2b+4} + \tau_{1,2b+4}$ ($b$ odd) and $c_b = \tau_{1,2b+4}$ ($b$ even): this holds for all $b = 0, \dots, 13$ (14 values, including the three zeros). The constant $-1$ is their convention for the non-regular case $l = m$: "$\dim S_2(\Gamma(2)) := -1$ for $l = m$" in the first term of the Eisenstein formula (Cor. 4.5: $\dim S_{l-m+2}(\Gamma_0(2))$, which our implementation takes as $0$). Status: the dictionary now has **no empirical term left**: every piece is a formula of BFvdG (Cor. 4.5, Conj. 7.1/8.1/8.3, the $l = m$ convention) restricted to $S_5$-invariants, plus the Künneth product locus with Tate twist and the genuine Siegel forms of the database, and it is exact with zero remainder in all 104 systems $a + b \le 26$. Their own verification was traces for $l+m \le 10$, dimensions for $l + m \le 20$; this is a trace-level verification of Conj. 8.1 and 8.3 ($S_5$ part) to $l + m = 26$, weight $k = 30$.

