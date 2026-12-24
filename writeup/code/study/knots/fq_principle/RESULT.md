# The two-input principle behind the $\mathbb F_q[t]$ Legendre matrix (fork, 24 Dec 2026, 17:00–17:15 UTC)

Files: `principle.py` (exact $\Pi(n,d)$ by point counts + Haar prediction), `predict.py` (prediction only), `sym_split.py` (symbolic split of the closed forms), `PREDICTION.txt` (registered 17:00:57 UTC), logs `val_*.log` (validation on the known tables), `new_*.log` (new entries), `sym_split.log`.

## 1. The principle (theorem schema)

Setting as in 9ee: $n$ odd prime, $g$ monic squarefree of degree $d$, $S_g(n) = \sum_{\deg f = n}(f/g)$, $\Pi(n,d) = \sum_g [S_g(n)^2 - I_n(g)]$, $G = \lfloor (d-1)/2 \rfloor$, $\varepsilon_d = 1$ for even $d$, else $0$.

**(I) Exact FE/Möbius part** *(proved)*. Let $N_m(g) = \sum_{\deg f = m}\Lambda(f)\chi_g(f) = -\varepsilon_d - q^{m/2}\operatorname{tr}U_g^m$ (explicit formula; $L(u,\chi_g) = (1-u)^{\varepsilon_d}P_g(u)$, $\deg P_g = 2G$, $U_g \in USp(2G)$ the unitarised Frobenius). For odd prime $n$ the only prime powers of degree $n$ are $f^n$ with $\deg f = 1$ and $\chi_g(f^n) = \chi_g(f)$, so
$$ n\,S_g(n) = N_n(g) - N_1(g) = q^{1/2}\operatorname{tr}U_g - q^{n/2}\operatorname{tr}U_g^{\,n}. $$
The trivial zero cancels exactly between $N_n$ and $N_1$. The diagonal is the Möbius count $D(n,d) = \sum_g I_n(g) = \#g\,I_n - I_n\,c(d-n)$ with $c(m) = [u^m]\,(1-qu^2)/((1-qu)(1+u^n))$ ($c(0) = 1$, $c(1) = q$, $c(2) = q^2 - q$). Hence, exactly,
$$ \Pi(n,d) = \frac1{n^2}\sum_g\bigl(q^{1/2}\operatorname{tr}U_g - q^{n/2}\operatorname{tr}U_g^{\,n}\bigr)^2 - D(n,d). $$
Theorems 1, 2, 2$'$, 7 are consequences of the functional equation of $P_g$ applied inside this sum (they need no input (II)).

**(II) Haar part**. Replace the family average by the Haar average over $USp(2G)$:
$$ \Pi^{\rm Haar}(n,d) = \frac{\#g}{n^2}\Bigl(q^n M_{nn} - 2q^{(n+1)/2}M_{n1} + q\,M_{11}\Bigr) - D(n,d),\qquad M_{ab} = E_{USp(2G)}[\operatorname{tr}U^a\operatorname{tr}U^b]. $$
With $n \ge 2G$ in all cases met here: $M_{nn} = 2G$, $M_{11} = 1$, $M_{n1} = -1$ if $n = 2G+1$ (i.e. $d = n$ or $n+1$) and $0$ otherwise (Weyl grid; the values are exact integers).

**Error** *(proved by citation; rate computed)*. By Katz–Sarnak (monodromy $Sp(2G)$ for the squarefree family, $d \ge 3$) and Deligne, $|E_g[F(U_g)] - E_{\rm Haar}[F]| \le C(F,d)\,q^{-1/2}$ for the fixed polynomial $F = (q^{1/2}\operatorname{tr}U - q^{n/2}\operatorname{tr}U^n)^2/q^n$, so $\sum_g S_g^2$ is predicted to relative $O(q^{-1/2})$. The exact closed forms show the true rate is $O(1/q)$ with rational coefficients and modular terms at relative $q^{-3/2}$ and beyond (no $q^{-1/2}$ term exists).

## 2. Validation of (I) *(computed)*

`principle.py` computes $S_g(n)$ from point counts $t_m = \sum_{x\in\mathbb F_{q^m}}\eta_m(g(x))$, $m \le G$ ($N_m = s^m t_m$, $s = (-1)^{d(q-1)/2}$), Newton identities and the functional equation. It reproduces every logged exact value: $q = 3$: $n = 3$ ($d = 1..6$), $n = 5$ ($d = 3..7$), $n = 7$ ($d = 3..8$); $q = 5$: $n = 3$ ($d = 2..5$), $n = 5$ ($d = 3..6$); $q = 7$: $n = 3$ ($d = 3, 4$), $n = 7$ ($d = 3..7$, including $\Pi(7,7) = -7754074848$). 30/30 integers equal.

## 3. Two-input prediction against the exact tables *(computed)*

Kernel units $\mathrm{ku} = \Pi q^n/(\#g\,I_n(I_n - 1))$. Residual $= \Pi - \Pi^{\rm Haar}$.

| regime | examples (exact ku / Haar ku) | residual |
|---|---|---|
| $d \le 2$ ($G = 0$) | all: $-q^n/(I_n - 1)$ exactly | $0$ exactly |
| orthogonality $3 \le d \le n-2$ | $q=7,n=7,d=3$: $-5.490/-5.000$; $d=5$: $-3.103/-3.000$; $q=5,n=5,d=3$: $-3.318/-3.005$ | relative $O(1/q)$ with an $n$-dependent constant ($\lvert$resid$\rvert/D \cdot q = 0.2$–$0.5$ for $n = 5, 7$); at $n = 3$, $d = 3$: $+1/q^3$ exactly |
| $d = n-1$ | $q=7,n=7,d=6$: $-3.017/-3.000$; $q=3,n=7,d=6$: $-2.985/-3.007$ | small ($\lvert$resid$\rvert/D \le 0.003$) |
| self-dual $d = n, n+1$ | $q=3,n=5$: $+0.319/-0.705$; $q=5,n=5$: $-0.403/-0.913$; $q=7,n=7$: $-0.654/-0.994$; $q=11,n=5$: $-0.768/-0.983$ | **the whole fixed-$q$ law**: $2/q + \dots$ (below) |
| plateau $d = n+2$ | $q=3,n=5,d=7$: $-0.936/-0.948$; $q=7,n=5,d=7$: $-0.9937/-0.9983$; $q=11,n=3,d=5$: $-1.0000/-0.9831$ | $\le 0.017$ in ku |

Observed in passing *(computed, 4/4)*: for $n = 3$ the plateau is exact, $\Pi(3,5) = -(q-1)\,q\,I_3(I_3 - 1)$ (ku $= -1.0000$ at $q = 3, 5, 7, 11$).

**Symbolic split of the closed forms** (`sym_split.log`, exact rational functions, series in $1/q$):

| case | Haar ku | residual ku (exact $-$ Haar) |
|---|---|---|
| Corollary $n = 3$, $d = 3$ | $-1 + 2/q + 2/q^2 + 4/q^3 + 14/q^4$ | $q^2/((q-1)(q+1)(q^3-q-3)) = 1/q^3 + \dots$; no modular term |
| Theorem 3, $\Pi(5,3)$ | $-3 + O(q^{-5})$ | $-2/q^4 - \tau q^3/(\dots) = -2/q^4 - \tau/q^7 + \dots$ |
| Theorem 3, $\Pi(5,5)$ | $-1 + 2/q^2 + 4/q^4$ | $2/q + 4/q^3 + \tau/q^7 + \dots$ |
| Theorem 5, $\Pi(7,7)$ | $-1 + 2/q^3$ | $2/q + 2/q^2 + 4/q^3 + 4/q^4 + (q^3\tau + 2a_{18})\,q/(\dots)$ |

So the closed forms split exactly as "two-input prediction $+$ rational correction $+$ modular term", and the rational correction is **not** small at the self-dual point: it carries the leading $2/q$ of Theorem 4. The Haar input gives $f$'s even-order terms at $n = 5$ ($2/q^2 + 4/q^4$) and only $2/q^3$ at $n = 7$: the split between Haar and residual is $n$-dependent, the sum (the universal series $2/q + 2/q^2 + 4/q^3 + 4/q^4 + \dots$) is not. Theorem 4 is consistent with this: it never used Haar at $d = n$; it used Haar at $d \le n-1$ (where the error is relatively $O(1/q)$ of a term that is itself $O(1/q)$ of $D(n,n)$) and the sum rule.

**Verdict on the principle.** (I) + (II) with Haar used *everywhere* reproduces the floors exactly, the orthogonality side and the plateau to relative $O(1/q)$, and misses the self-dual value by the fixed-$q$ law itself. (I) + (II) with Haar used only on the orthogonality side, plus the sum rule (Theorem 2$'$), gives the leading $2/q$ (Theorem 4). The coefficients $c_2 = 2$, $c_3$, and the modular terms are the *rate* of equidistribution of the hyperelliptic family (Birch-type point-count moments, Hecke traces), not Haar. In this precise sense the self-dual law is "FE $+$ equidistribution rate", with Haar alone insufficient beyond the first order.

## 4. Registered predictions and results (`PREDICTION.txt`, 17:00:57 UTC)

| id | entry | prediction | exact (new) | verdict |
|---|---|---|---|---|
| P1 | $q=7, n=5, d=6$ | $7\,\Pi(5,5) = -46240320$ (Thm 1 + Thm 3) | $-46240320$ | pass |
| P2 | $q=7, n=5, d=7$ | Haar $-473231396$, $\lvert\Delta\mathrm{ku}\rvert \le 0.02$, $\lvert$resid$\rvert/D \le 0.004$ | $-471058560$; $\Delta\mathrm{ku} = 0.0046$, resid$/D = 0.0009$ | pass |
| P3 | $q=11, n=3, d=3,4,5$ | $-139920$, $-1539120$ exact; $d=5$: Haar ku $-0.9831$, $\lvert\Delta\rvert \le 0.033$ | $-139920$, $-1539120$; $d=5$: $-21247600$, ku $-1.0000$, $\Delta = 0.017$ | pass |
| P4 | $q=11, n=5, d=6$ | $11\,\Pi(5,5) = -7970701728$ (Thm 1 + Thm 3, $\tau(11) = 534612$) | $-7970701728$ | pass |
| P5 | $q=7, n=7, d=8$ | $7\,\Pi(7,7) = -54278523936$ (Thm 1) | $-54278523936$ | pass |

Five registered entries, five passes; the three FE-only predictions hit the exact integers ($1.6\cdot10^6$ and $4.9\cdot10^6$ moduli enumerated for P4, P5).

## 5. The $\mathbb Z$ statement *(conjecture, precise)*

Correspondence: (I) $\leftrightarrow$ Theorem 7Z and the class of exact-zero weights of 9kk (Mellin transform $\zeta(2s)\Gamma_{\mathbb R}(s)g(s)$, $g$ odd about $1/2$), which are the functional equation of $L(s,\chi_{pp'})$ plus Möbius over squares; (II) $\leftrightarrow$ the family statistics of the zeros of $L(s,\chi_k)$ at the scale where the primes sit, i.e. the near-field column variance $V_A(r)$ of 9jj, which 9kk showed is the only non-FE input (44 free modes on $[0.3, 7]$).

**Conjecture (two-input law in $\mathbb Z$).** Let $V_A(r)$ be the column-variance profile of the Legendre matrix for all primes in a cell $[x_1, x_2)$ against odd squarefree moduli $k \approx r\,x_c$. Then (a) for $r \le 0.15$ (orthogonality side) $V_A(r) = -1 + \dfrac{\log(r x_c)}{\log x_c}\bigl(1 + O(1/\log x_c)\bigr)$, the saturation law of 9ii, the analogue of Haar on $d \le n-2$; (b) for $r \ge 7$ (plateau) $V_A(r) \to$ the kernel law of 9b, the analogue of Haar on $d \ge n+2$; (c) the near field $0.3 < r < 7$ is **not** given by Haar/USp with the Katz–Sarnak density: its integral against every exact-zero weight is fixed by (a), (b) and the trivial term (the readout formula of 9kk), but its shape (the dip at $r \in [1.2, 2]$, the excess at $[4.2, 7]$) is the $\mathbb Z$ analogue of the equidistribution *rate*, i.e. of the lower-order terms of the one- and two-level densities of the quadratic family at support near $1$ (Fiorilli–Parks–Södergren regime), with the sign and size fixed by the dual sum over $\chi_k(p)\chi_k(p')$ at $pp' \approx k^2$ (the $\mathbb Z$ twin of the $N_n - N_1$ cross term). The testable statement: $V_A(r)$ on $[0.3, 7]$ equals the ratios-conjecture (Conrey–Snaith) two-level prediction for the symplectic family with the arithmetic factor of $\chi_k$ over the cell primes, to within the measured errors ($0.01$ per bin at $N \approx 800$ primes); the Haar (Katz–Sarnak-only) prediction fails by an $O(1)$ amount in kernel units, as it does in $\mathbb F_q[t]$ at $d = n$ by $2/q + \dots$.

What is proved, computed, conjectured: (I) proved; the $O(q^{-1/2})$ error proved by citation; the tables and the $O(1/q)$ rate computed; the symbolic split exact; P1–P5 registered and passed; the $\mathbb Z$ conjecture is a conjecture.
