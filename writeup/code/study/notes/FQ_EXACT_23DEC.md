# The variance of primes in short intervals of $\mathbb F_q[t]$, exactly: zero side and sieve side (round 221, 23 December 2026)

Question. Over the integers the sieve layer (Hardy–Littlewood pair counts) and the zero layer (explicit formula) of the variance law (facts 2050, 2075, 2086, 2090) are matched heuristically. Over $\mathbb F_q[t]$ every $L$-function is a polynomial and the Riemann hypothesis is a theorem. What does the matching look like there, for fixed $q$, with everything enumerated?

Files: registration [`round221.txt`](../../../data/study/preregister/round221.txt) (commit `e5638436`, before the enumeration); code [`r221.py`](../r221.py), independent check [`r221_check.py`](../r221_check.py); data [`r221_tools.json`](../../../data/study/r221_tools.json), [`r221_theory.json`](../../../data/study/r221_theory.json), [`r221_run.json`](../../../data/study/r221_run.json), [`r221_check.json`](../../../data/study/r221_check.json), log [`r221_check_output.txt`](../../../data/study/r221_check_output.txt).

Status labels: **theorem** (proof below), **identity** (proved below and verified by complete enumeration), **quoted** (known theorem, from memory, not verified), **conjecture**. No literature search was made in this round; nothing is claimed as new.

## 1. Conventions

$q = p$ prime ($2, 3, 5$ in the data). $M_n$: monic polynomials of degree $n$; $|f| = q^{\deg f}$. $\Lambda(f) = \deg P$ if $f = P^k$ is monic, $k \ge 1$; else $0$. $\sum_{f \in M_n}\Lambda(f) = q^n$ exactly. Interval $I(A, h) = \{f : \deg(f - A) \le h\}$, $A \in M_n$, $0 \le h \le n - 1$; $H = q^{h+1}$ its size; $m = n - h$. All $f$ in an interval are monic.

$$\nu(A; h) = \sum_{f \in I(A,h)}\Lambda(f), \qquad \mathrm{Var}(n,h) = q^{-n}\sum_{A \in M_n}(\nu(A;h) - H)^2, \qquad v(n,h) = \mathrm{Var}/H .$$

$C(g) = q^{-n}\sum_{f \in M_n}(\Lambda(f) - 1)(\Lambda(f+g) - 1)$ for any polynomial $g$ of degree $< n$ (non-monic and $0$ included). $L_2(n) = \sum_{M_n}\Lambda^2 = \sum_{d \mid n} d^2\pi_q(d)$, $\varepsilon_n = n - L_2(n)/q^n$ (about $\tfrac n2 q^{-n/2}$ for even $n$), $C(0) = n - 1 - \varepsilon_n$.

Even characters mod $t^m$: characters of $(\mathbb F_q[t]/t^m)^{\ast}$ trivial on $\mathbb F_q^{\ast}$; there are $q^{m-1}$, they are the characters of $G_m = \{r \bmod t^m : r(0) = 1\}$. $f^{\ast} = t^{\deg f}f(1/t)$. For $\chi$ even, non-principal, of conductor $t^c$ ($c \ge 2$; there are $(q-1)q^{c-2}$ such $\chi$):

$$L(u,\chi) = \sum_{f\ \mathrm{monic}}\chi(f)u^{\deg f} = (1 - u)\prod_{j=1}^{c-2}(1 - \alpha_j u), \qquad |\alpha_j| = \sqrt q \quad\text{(Weil; quoted)} .$$

$T_n(\chi) = 1 + \sum_{f \in M_n}\Lambda(f)\chi(f) = -\sum_j \alpha_j^n$ for $n \ge 1$, $T_n(\chi_0) = q^n$. Checked: one trivial zero per character, $||\alpha_j| - \sqrt q| \le 7\cdot10^{-15}$ for all characters with simple zeros mod $t^{10}$ ($q = 2$), $t^7$ ($q = 3$), $t^5$ ($q = 5$); $2.3\cdot10^{-8}$ at the $8 + 2$ characters whose zeros coincide (`np.roots` loses digits there).

## 2. The zero side (identity)

**Theorem A.** For $0 \le h \le n-1$, $m = n - h$:

$$\nu(A;h) = q^{-(m-1)}\sum_{\chi\ \mathrm{even\ mod}\ t^m}\bar\chi(A^{\ast})\,T_n(\chi), \qquad \mathrm{Var}(n,h) = q^{-2(m-1)}\sum_{\chi \ne \chi_0}|T_n(\chi)|^2 = q^{-2(m-1)}\sum_{\chi\ne\chi_0}\Big|\sum_j\alpha_j(\chi)^n\Big|^2 .$$

*Proof.* For monic $f$ of degree $n$ with $f(0) \ne 0$ put $g = f^{\ast}/f(0)$: a bijection of $\{f \in M_n : f(0) \ne 0\}$ onto itself with $\Lambda(g) = \Lambda(f)$. $\deg(f - A) \le h$ is $f^{\ast} \equiv A^{\ast} \bmod t^m$, that is $g \equiv cA^{\ast}$ with $c = 1/f(0)$. Orthogonality mod $t^m$ ($\varphi(t^m) = (q-1)q^{m-1}$) and $\sum_{c}\bar\chi(c) = (q-1)[\chi\ \mathrm{even}]$ give $\sum_{f \in I, f(0)\ne0}\Lambda(f) = q^{-(m-1)}\sum_{\chi\ \mathrm{even}}\bar\chi(A^{\ast})\sum_{g \in M_n}\Lambda(g)\chi(g)$. The remaining $f = t^n$ ($\Lambda = 1$) lies in $I(A,h)$ iff $A^{\ast} \equiv 1$, which is $q^{-(m-1)}\sum_\chi\bar\chi(A^{\ast})$: it adds the $1$ in $T_n$ and cancels the trivial zero. As $A$ runs over $M_n$, $A^{\ast} \bmod t^m$ runs over $G_m$, each element $H$ times; orthogonality on $G_m$ gives the variance. $\square$

(The reduction to even characters mod $t^{n-h}$ is Keating–Rudnick's; quoted. The exact bookkeeping of $t^n$ and of fixed $q$ is done here.)

**Theorem B (diagonal).** Split $|\sum_j\alpha_j^n|^2 = (c-2)q^n + \sum_{j\ne k}(\alpha_j\bar\alpha_k)^n$. Then

$$v(n,h) = D_q(n,h) + \mathrm{Off}(n,h)/H, \qquad D_q(n,h) = (n-h-2) - \frac{1}{q-1} + \frac{q^{h+2-n}}{q-1},$$

$\mathrm{Off} = q^{-2(m-1)}\sum_\chi\sum_{j \ne k}(\alpha_j\bar\alpha_k)^n$. *Proof.* $q^{-2(m-1)}q^n\sum_{c=3}^m (q-1)q^{c-2}(c-2)$ and $\sum_{k=1}^{K}kq^k = q(Kq^{K+1} - (K+1)q^K + 1)/(q-1)^2$. $\square$

Consequences, all exact: $\mathrm{Var}(n, n-1) = \mathrm{Var}(n, n-2) = 0$; $\mathrm{Var}(n, n-3) = H(1 - 1/q)$ (one zero per character, no off-diagonal term); for fixed $m$ the mean over $n$ of $\mathrm{Off}/H$ is $q^{-(m-1)}\sum_\chi\sum(\mathrm{mult}^2 - \mathrm{mult}) \ge 0$, zero iff every $L(u,\chi)$ has simple zeros. This is fact 2050 in $\mathbb F_q[t]$: the mean over $n$ replaces the mean over $\ln X$, $m$ replaces $\ln(1/\delta)$ ($\delta = H/q^n$), and $D_q$ replaces $\mathfrak D(\delta)$: $\ln(1/\delta) \leftrightarrow n - h$, the constant $-\gamma - \ln2\pi + 1 \leftrightarrow -2 - 1/(q-1)$, the smooth part vanishing with $\delta$ $\leftrightarrow q\delta/(q-1)$. Double zeros do occur: mod $t^5$ over $\mathbb F_3$ two characters have coinciding zeros and the mean of $\mathrm{Off}/H$ over $n \le 4000$ is $0.0489$ against $4/81 = 0.0494$.

**Theorem E (ramp).** For $c \ge n + 2$ the mean of $|T_n(\chi)|^2$ over the primitive even characters of conductor $t^c$ is exactly $L_2(n) = q^n(n - \varepsilon_n)$. *Proof.* Mod $t^c$ with $c \ge n+1$ the classes of Theorem A contain one $f$ each, so $\sum_{\chi\ \mathrm{mod}\ t^c}|T_n|^2 = q^{c-1}L_2(n)$; subtract $c - 1$ from $c$. $\square$

So the family of matrices of size $N = c - 2$ has form factor $n - \varepsilon_n$ exactly for $n \le N$ (the primes' diagonal), $N$ in the mean over $n$ (the zeros' diagonal), and all of the interval statistics lie beyond the Heisenberg time: $n = N + 2 + h$.

## 3. The sieve side

**Identity.** $v(n,h) = \sum_{\deg g \le h}C(g)$ ($g = 0$ included): expand the square; $A + g$ runs over $M_n$.

Singular series (the Hardy–Littlewood constant for $f, f+g$): $\mathfrak S(g) = \prod_P (1 - 1/|P|)^{-2}(1 - \nu_P/|P|)$, $\nu_P = 1$ if $P \mid g$, else $2$. With $d = \deg P$, $v = qu$:

$$\sum_{g\ \mathrm{monic}}\mathfrak S(g)u^{\deg g} = \frac{G(v)}{1 - v}, \qquad G(v) = \prod_P\Big(1 + \frac{v^d - 1}{(|P| - 1)^2}\Big),$$

the image of $\zeta(s)\prod_p(1 + (p^{1-s} - 1)/(p-1)^2)$ of fact 2075. $T_1(k) := \sum_{\deg g = k}(\mathfrak S(g) - 1) = (q-1)q^k(G_0 + \dots + G_k - 1)$ (all $g$ of degree $k$).

**Theorem C (sum rule for $K = 1$).** $E(v) := (1 - v/q)G(v) = \prod_P(1 - (v/q^2)^d)(1 + (v^d-1)/(|P|-1)^2)$ is analytic in $|v| < q^{3/2}$, and $E(q) = 1$, $E'(q) = 0$. Hence

$$\sum_{k=0}^{h}T_1(k) = -(h+1) - \frac{1}{q-1} + \tau_h, \qquad \tau_h = O_r\big((q/r)^{h}\big)\ \text{for every}\ r < q^{3/2} .$$

*Proof.* Each factor of $E$ is $1 + O(|v|^d|P|^{-3} + |v|^{2d}|P|^{-4})$ and there are $\le q^d/d$ primes of degree $d$: absolute convergence for $|v| < q^{3/2}$. At $v = q$ the factor is $(1 - |P|^{-1})(1 + 1/(|P|-1)) = 1$ and its derivative is $-\tfrac dq\tfrac{1}{|P|-1} + \tfrac dq\tfrac{1}{|P|-1} = 0$. From $G_i = \sum_{j \le i}E_jq^{j-i}$: $T_1(k) = -E(q) + \sum_{j>k}E_j(q^j - q^{k+1})$, and $\sum_{k \ge 0}\sum_{j > k}E_j(q^j - q^{k+1}) = qE'(q) - \tfrac{q}{q-1}(E(q) - E(1)) = -\tfrac{1}{q-1}$ since $E(1) = 1 - 1/q$. $\square$

**Neutrality (identity).** $\sum_{\deg g < n}C(g) = 0$ (it is $v(n, n-1)$). The singular series sums to $C(0) - n - \tfrac1{q-1} = -\tfrac{q}{q-1} - \varepsilon_n$ instead, so the pair density must carry a background of total mass $q/(q-1)$: $q^{-n}\cdot q/(q-1)$ per shift if it is uniform.

**Conjecture HL (fixed $q$).** $C(g) = \mathfrak S(g) - 1 + \tfrac{q}{q-1}q^{-n} + $ (a remainder whose sum over $\deg g \le h$ is $o(1)$). Summed:

$$v_{\rm pred}(n,h) = C(0) + \sum_{k \le h}T_1(k) + \frac{q^{h+2-n}}{q-1} = D_q(n,h) + \tau_h - \varepsilon_n .$$

**The matching (theorem, from B and C).** The two sides have the same main term $n - h - 2$, the same constant $-1/(q-1)$ and the same background $q^{h+2-n}/(q-1)$. On the zero side the constant is the count of zeros by conductor; on the sieve side it is $E(q) = 1$, $E'(q) = 0$. No character "carries" the singular series: all primes $P$ enter $\mathfrak S$, only conductors $t^c$ enter the zero side, and the two meet because the sum of $\mathfrak S - 1$ over a ball of shifts telescopes to a constant. What is left is exactly

$$\textbf{HL} \iff \mathrm{Off}(n,h)/H = \tau_h - \varepsilon_n + o(1),$$

and in terms of single families: the form factor of the primitive characters of conductor $t^{N+2}$ is $N + 1 - C_2 - \varepsilon_n$ at $n = N+1$ and $N + \kappa_h - \varepsilon_n$ at $n = N + 2 + h$, $\kappa_h = (q\tau_h - \tau_{h+1})/(q-1)$, $C_2 = G(0) = \prod_P(1 - (|P|-1)^{-2})$. The singular series is the arithmetic correction to the plateau just after the Heisenberg time; it depends on the excess time $h$ only. This is $e(H)$ of fact 2090 (crossover at $H \sim 1$), here with $\tau_h = O(H^{-1/2+o(1)})$.

Numbers (Euler products, 60 digits; own check of $T_1(k)$ by factoring every shift to $6.9\cdot10^{-15}$):

| $q$ | $C_2$ | $\tau_0$ | $\tau_1$ | $\tau_2$ | $\tau_3$ | $\kappa_0$ | $\kappa_1$ |
|---|---|---|---|---|---|---|---|
| 2 | 0 | 1.000000 | 0.000000 | 0.331514 | $-$0.005459 | 2.000000 | $-$0.331514 |
| 3 | 0.396104 | 0.292209 | 0.045460 | 0.021358 | 0.013320 | 0.415583 | 0.057511 |
| 5 | 0.709544 | 0.088177 | 0.009359 | 0.002791 | 0.000758 | 0.107882 | 0.011002 |

## 4. The corners: pairs $(f, Kf + J)$

$K$ monic, $\kappa = \deg K \ge 1$. $\mathfrak S_K(J) = [\gcd(J,K) = 1]\,\mathfrak S(JK)$, $\mathfrak S_K(0) = 0$ (local count: at $P \mid K$ the form $Kf + J$ is $\equiv J$). $P_K(n,h) = \sum_{\deg J \le h}\sum_{f \in M_n}\Lambda(f)\Lambda(Kf + J)$, $J = 0$ included.

**Theorem D (zero side; identity).** For $0 \le h < n$, $m = n + \kappa - h$:

$$P_K(n,h) = q^{n+h+1} + q^{-(m-1)}\sum_{\chi\ne\chi_0}\bar\chi(K^{\ast})T_{n+\kappa}(\chi)\overline{T_n(\chi)} = q^{n+h+1} - q^n\Lambda(K) + q^{h+1} + \mathrm{Off}_K ,$$

$\mathrm{Off}_K = q^{-(m-1)}\sum_\chi\bar\chi(K^{\ast})\sum_{j\ne k}\alpha_j^{n+\kappa}\bar\alpha_k^{\,n}$ (real, since $T_n(\bar\chi) = \overline{T_n(\chi)}$). *Proof.* $P_K = \sum_f\Lambda(f)\nu(Kf; h)$; Theorem A in degree $n + \kappa$ with $(Kf)^{\ast} = K^{\ast}f^{\ast}$, and $\sum_{f \in M_n}\Lambda(f)\bar\chi(f^{\ast}) = \overline{T_n(\chi)}$ (the bijection $f \mapsto f^{\ast}/f(0)$ again, $t^n \mapsto 1$). The diagonal $j = k$ is $q^n\sum_j\alpha_j^\kappa = -q^nT_\kappa(\chi)$, and by Theorem A in degree $\kappa$ with $m > \kappa$ (the interval is the single point $K$): $\sum_{\chi}\bar\chi(K^{\ast})T_\kappa(\chi) = q^{m-1}\Lambda(K)$; the principal character contributes $q^\kappa$. $\square$

So the covariance $c(K;n,h) = P_K/q^n - q^{h+1}$ carries the mass $-\Lambda(K)$ on the line $g = Kf$ **as the diagonal term of the zero sum**: the explicit formula evaluated at the single polynomial $K$. For $n \le h < n + \kappa$ the same computation gives the diagonal $-q^n\sum_{K' \in I(K, h-n)}(\Lambda(K') - 1)$: every line $K'$ near $K$ with its mass, minus the mean of the masses. The background $+q^{h+1-n}$ is that mean: fact 2086 (i), "$1/n$ is the mean of the line term", is an identity here.

**Theorem F (sieve side; sum rule).** With $G_K(v) = \prod_{P\mid K}\frac{|P| - v^d}{|P| - 1}\prod_{P\nmid K}\big(1 + \frac{v^d-1}{(|P|-1)^2}\big)$ and $T_K(k) = \sum_{\deg J = k}(\mathfrak S_K(J) - 1) = (q-1)q^k(G_{K,0} + \dots + G_{K,k} - 1)$:

$$\sum_{J}(\mathfrak S_K(J) - 1) = -1 + \sum_{k \ge 0}T_K(k) = -\Lambda(K)$$

(all $J$, $0$ included; absolutely convergent by shells, tail $O((q/r)^h)$, $r < q^{3/2}$): $-\deg P$ for $K = P^a$, $0$ for $K$ with two distinct prime factors. *Proof.* $E_K = (1 - v/q)G_K$ is analytic in $|v| < q^{3/2}$ with $E_K(q) = 0$ (the factor at $P \mid K$ vanishes), $E_K(1) = 1 - 1/q$; as in Theorem C, $\sum_{k\ge0}T_K(k) = qE_K'(q) + 1$. For $K = P^a$: $E_K'(q) = \frac{d}{dv}\big[(1 - (v/q^2)^d)\frac{|P| - v^d}{|P|-1}\big]_{v=q} = -d/q$; two distinct primes give a double zero. $\square$ Numerically $-1 + \sum_{k<60}T_K(k) = -\Lambda(K)$ to $10^{-12}$ for the twelve $K$ of the run.

This is fact 2075's sum rule with a complete proof: the "contour shift" of the integer case is the statement that $E$ converges absolutely for $|v| < q^{3/2}$, that is $\Re s > -\tfrac12$. Note on wording: the convergent sum over $J \ne 0$ is $1 - \Lambda(K)$; $-\Lambda(K)$ needs $J = 0$ with $\mathfrak S_K(0) = 0$. The same holds over the integers: the mean of the partial sums $\sum_{j \le J}(\mathfrak S_k(j) - 1)$ over $J \in (5\cdot10^5, 10^6]$ is $0.158, -0.045, -0.300, 0.505$ for $k = 2, 3, 5, 6$ against $(1 - \Lambda(k))/2 = 0.153, -0.049, -0.305, 0.5$; `r202.py` computes $\sum w\,\mathfrak S_k - J\!\int\! w$, which is $-\Lambda(k)/2$. The sentence of fact 2075 "$\sum_{j\ne0}w(j/J)(\mathfrak S_k(j) - 1) \to -\Lambda(k)w(0)$" should read "sum over all $j$ with $\mathfrak S_k(0) = 0$", or "$\sum_{j \ne 0} w\,\mathfrak S_k - J\!\int\! w$".

**Conjecture HL for the pair.** $c_{\rm pred}(K;n,h) = -1 + \sum_{k\le h}T_K(k) + q^{h+1-n} + J_0/q^n$, $J_0 = \sum_f\Lambda(f)\Lambda(Kf) = d^2$ if $K$ is a power of $P$, $\deg P = d \mid n$, else $0$. Again both sides share the line mass and the background, and HL is $\mathrm{Off}_K/q^n = -(\text{tail of the sum rule}) + o(1)$.

## 5. Results of the enumeration

Data: $\Lambda$ for all monic $f$ of degree $\le 22$ ($q = 2$), $13$ ($q = 3$), $9$ ($q = 5$); all even characters mod $t^{18}$, $t^{11}$, $t^8$. Pairs: $q = 2$, $n = 8..18$, $K \in \{t, t+1, t^2, t^2+1, t^2+t+1, t^2+t\}$; $q = 3$, $n = 5..10$, $K \in \{t, t+1, t^2, t^2+1, t^2+t, t^2+2\}$. The weights are $\Lambda$ (prime powers included), not indicator counts of irreducibles: the identities are exact only so.

| rule | content | outcome |
|---|---|---|
| R1 | $S_2(n,n-1) = S_2(n,n-2) = 0$, $S_2(n,n-3) = (q-1)q^{n-1}$ (integers) | PASS |
| R2 | Theorem A, 283 cells | PASS, scaled difference $3.9\cdot10^{-14}$ |
| R3 | Theorem E, 97 cells; $L_2 = \sum d^2\pi_q(d)$ | PASS, $8.1\cdot10^{-14}$ |
| R4 | Theorem D, 1110 cells | PASS, $6.1\cdot10^{-16}$ |
| R5 | blind: $v$ against $v_{\rm pred}$, $\mid z\mid \le 5$, rms $\le 2$ | **FAIL**: $q = 2$: max $4.45$, rms $1.19$ (187 cells, pass); $q = 3$: max $6.61$, rms $1.96$ (55 cells); $q = 5$: max $9.86$, rms $3.72$ (21 cells) |
| R6 | control: diagonal alone fails at $h = 0$; $v - D_q = \tau_0 - \varepsilon_n$ | PASS: $0.99461$ / $0.99461$ ($q = 2$, $n = 22$, 55 $\sigma$); $0.29435$ / $0.29219$ ($q = 3$, $n = 13$, 15 $\sigma$); $0.11366$ / $0.08779$ ($q = 5$, $n = 9$, 8 $\sigma$) |
| R7 | blind: pairs against $c_{\rm pred}$ | PASS: $q = 2$: 770 cells, max $4.28$, rms $1.013$; $q = 3$: 222 cells, max $3.44$, rms $1.016$ |
| R8 | control: no line mass | PASS, fails in all 68 cells with $10\sigma < \Lambda(K)$ |
| R9a–d | own $\Lambda$, own pair counts, own characters and zeros, own singular series | PASS |

**Why R5 failed (diagnosis after the run, not registered).** The noise scale $\sigma_v$ counted the even characters as independent. They are not: the substitution $t \mapsto ct$, $c \in \mathbb F_q^{\ast}$, permutes the even characters mod $t^m$ and leaves $L(u,\chi)$ unchanged (it permutes the monic polynomials of each degree up to scalars), so at least $q - 1$ characters share every $L$-function; for small $m$ there are fewer still (distinct $L$-polynomials: $44$ of $80$ at $(q,m) = (3,5)$, $24$ of $124$ at $(5,4)$, $61$ of $63$ at $(2,7)$). With $\sigma_v\sqrt{q-1}$: max $|z|$ $4.45, 4.68, 4.93$ and rms $1.19, 1.38, 1.86$ for $q = 2, 3, 5$; mean $z$ $+0.12, +0.16, +0.30$, no trend in $h$. In R7 the factor $\bar\chi(K^{\ast})$ differs inside an orbit and the registered scale is right (rms $1.01$). The registered rule stays failed; the failure is in the noise model, as the registration named in advance, and it gives no evidence against HL. An honest pass needs a fresh registration with the orbit count and new cells ($q = 5$, $n = 10$; $q = 7$).

Fixed-$q$ correction to the Keating–Rudnick value, $v - (n - h - 2)$, at the largest $n$ (observed / predicted $-\tfrac1{q-1} + \tau_h$, registered $\sigma_v$):

| $h$ | $q = 2$, $n = 22$ | $q = 3$, $n = 13$ | $q = 5$, $n = 9$ |
|---|---|---|---|
| 0 | $-0.0054$ / $0$ (0.018) | $-0.2057$ / $-0.2078$ (0.019) | $-0.1363$ / $-0.1618$ (0.014) |
| 1 | $-1.0054$ / $-1$ (0.024) | $-0.5856$ / $-0.4545$ (0.030) | $-0.3058$ / $-0.2406$ (0.027) |
| 2 | $-0.6885$ / $-0.6685$ (0.032) | $-0.5451$ / $-0.4786$ (0.047) | $-0.3597$ / $-0.2472$ (0.048) |
| 3 | $-1.0156$ / $-1.0055$ (0.043) | $-0.5502$ / $-0.4867$ (0.071) | $+0.2629$ / $-0.2492$ (0.083) |

(the predicted column omits $-\varepsilon_n$: $0.0054$, $2\cdot10^{-5}$, $4\cdot10^{-4}$). For $q = 2$ the pattern $0, -1, -0.67, -1$ is the singular series of $\mathbb F_2[t]$ ($\mathfrak S(g) = 0$ unless $t(t+1) \mid g$), seen to two decimals. The exact part of the correction is $-\tfrac1{q-1} + \tfrac{q^{h+2-n}}{q-1}$ (Theorem B); the rest is HL.

Form factor of the primitive characters just after the Heisenberg time (observed $K - N + \varepsilon_n$ / predicted; noise): $q = 2$, $N = 16$: $n - N = 1$: $1.0000$ / $1$; $2$: $2.0000$ / $2$; $3$: $-0.382$ / $-0.332$; $4$: $0.764$ / $0.668$ (0.086). $q = 3$, $N = 9$: $0.619$ / $0.604$; $0.389$ / $0.416$; $0.193$ / $0.058$ (0.061). $q = 5$, $N = 6$: $0.285$ / $0.291$; $0.076$ / $0.108$; $-0.042$ / $0.011$ (0.031).

Pairs, examples of $c(K;n,h)$ observed / predicted at $h = 0, 1, 2$: $q = 2$, $n = 18$, $K = t^2+t+1$ ($\Lambda = 2$): $-2.0000$ / $-2$; $-3.9998$ / $-4$; $-3.035$ / $-3.003$. $K = t$ ($\Lambda = 1$): $-1.9999$ / $-2$; $-0.655$ / $-0.668$; $-1.313$ / $-1.337$. $K = t^2 + t$ ($\Lambda = 0$): $1.420$ / $1.332$; $-0.580$ / $-0.668$; $0.397$ / $0.329$. $q = 3$, $n = 10$, $K = t^2+1$ ($\Lambda = 2$): $-2.059$ / $-2.095$; $-2.719$ / $-2.662$; $-2.314$ / $-2.296$. Per shift ($\deg J \le 2$, largest $n$): $|\text{count}/q^n - \mathfrak S_K(J)| \le 0.39$ to $3.3$ times $n q^{-n/2}$.

## 6. Dictionary

| integers | $\mathbb F_q[t]$ | status there |
|---|---|---|
| $\psi(x+H) - \psi(x) - H$, $x \le X$ | $\nu(A;h) - q^{h+1}$, $A \in M_n$ | — |
| $\ln X$, $\ln(1/\delta)$, $\delta = H/x$ | $n$, $m = n - h$, $\delta = q^{h+1-n}$ | — |
| mean over $\ln X$ | mean over $n$ at fixed $m$ | — |
| fact 2050: $\sum_\rho H_\delta(\rho) = \delta\mathfrak D(\delta)$; mean $\ge \mathfrak D$, equality iff simple zeros | $v = D_q + \mathrm{Off}/H$; mean over $n$ of Off $\ge 0$, zero iff simple zeros | theorem (A, B); double zeros exist ($q = 3$, $t^5$) |
| $\mathfrak D \to \ln(1/\delta) + 1 - \gamma - \ln2\pi$ | $D_q = (m - 2) - \tfrac1{q-1} + \tfrac{q\delta}{q-1}$ | theorem |
| corners of $\mathfrak D$ at $1 + \delta = p^k$; lines $m = kn$ of mass $-\Lambda(k)$ (2075) | $c(K;n,h) = -\Lambda(K) + q^{h+1-n} + \mathrm{Off}_K/q^n$ | theorem (D) |
| $\sum_j(\mathfrak S_k(j) - 1) = -\Lambda(k)$ (2075, contour shift open) | $\sum_J(\mathfrak S_K(J) - 1) = -\Lambda(K)$ | theorem (F) |
| background $1/n$ = mean of the line term (2086 i) | $+q^{-n}$ per $J$ = mean of $\Lambda(K')$ over the lines | theorem (D) |
| constants $A - B$ from Mertens plus the short-interval constant (2086 iii) | $-\tfrac1{q-1}$ from the count of zeros by conductor $=$ from $E(q) = 1$, $E'(q) = 0$ | theorem (B, C) |
| neutrality of the finite sieve (2086 vi) | $\sum_{\deg g<n}C(g) = 0$, background $\tfrac{q}{q-1}q^{-n}$ per shift | identity (the uniform spreading is part of HL) |
| local law, one constant, crossover only at $H \sim 1$ through $e(H)$ (2090) | $v = D_q + \tau_h - \varepsilon_n$, $\tau_h \to 0$ like $q^{-h/2}$ | HL, conjecture; measured |
| off-diagonal zero "beyond the Heisenberg time" (2090) | $n = N + 2 + h > N$ always; form factor $N + \kappa_h$ | HL $\iff$ this |
| Montgomery–Soundararajan $-\tfrac12\ln J$ for $k = 1$ | $T_1(k) \to -1$ per degree | theorem (C) |

Not present in $\mathbb F_q[t]$: the archimedean term $-n^2/(m(m^2-n^2))$ of fact 2086 (ii) (the trivial zero is cancelled exactly by the prime $t$), and the multiplicative interval $(x, (1+\delta)x]$ itself (degrees are discrete); its content is carried by the pairs $(f, Kf + J)$.

## 7. What this teaches about the unproved step over the integers

1. The unproved step is the same statement on both sides, and the exact setting isolates it: after the diagonal (theorem on the zero side) and the summed singular series (theorem on the sieve side) have been matched term by term, including constant and background, all that remains is the off-diagonal sum over pairs of zeros of one $L$-function at times $n = N + 1, N + 2, \dots$ just past the Heisenberg time. Uniformity between the sieve range and the zero range is the claim that this sum equals $\tau_h$ and so dies like $H^{-1/2}$.
2. $\mathbb F_q[t]$ does not prove that claim for fixed $q$. The Riemann hypothesis gives only $|\mathrm{Off}|/H \le (m-2)(m-3)$ (Weil bound on each term, no cancellation between characters): no decay at all. The proof that exists is for $q \to \infty$: Katz's equidistribution of the Frobenius classes in $PU(m-2)$ (quoted), which makes the average over characters a matrix integral. **That step has no integer counterpart**: over the integers there is no parameter $q$ and no monodromy group, the family is one $L$-function seen through windows, and the average over $x$ plays the role of the average over $\chi$ without any equidistribution theorem (pair correlation is the missing input).
3. Two steps that are exact here and only formal over the integers: (a) the interval is a union of residue classes of a finite group, so the split diagonal / off-diagonal holds at every single $n$, not only in the mean (over $\mathbb Z$ it needs the $\ln$-mean, and a truncation of the zero sum); (b) the trivial zero and the prime at the place $t$ cancel identically, so there is no smooth archimedean background to derive.
4. What can be carried over: the integer sum rule of fact 2075 has the same proof as Theorem F once $\prod_p(1 - p^{-1-s})(1 + (p^{1-s} - 1)/(p-1)^2)$ is seen to converge absolutely for $\Re s > -\tfrac12$ (value $1$ and derivative $0$ at $s = 0$, factor by factor): that closes the "contour shift" by absolute convergence. And the $1/m$ half of the background of fact 2086, "not derived", is here forced by neutrality over the lines $K'$ near $K$.
5. For fixed $q$ the data confirm the arithmetic form factor: $1 - C_2$ at $n = N+1$ and $\kappa_0$ at $n = N + 2$ are seen at 8 to 55 $\sigma$; at $q = 2$ they are $1.0000$ and $2.0000$.

## 8. Registration slips

1. Noise model of R5 (and of R6's band): characters counted as independent; at least $q - 1$ share each $L$-function. R5 fails as registered for $q = 3, 5$.
2. The registration asks $|{\alpha}| \in \{1, \sqrt q\}$ "to $10^{-12}$"; reached only where the zeros are simple ($7\cdot10^{-15}$), $2.3\cdot10^{-8}$ at coinciding zeros.
3. The brief asked for pair counts of irreducibles; the run uses $\Lambda$ weights.
4. The largest degrees of the brief for pairs ($12$ for $q = 2$, $8$ for $q = 3$) were exceeded ($18$, $10$); registered so.

## 9. Rerun

```
P=.venv/bin/python3; S=<scratch>
(ulimit -v 900000; timeout 1500 nice $P writeup/code/study/r221.py tools  $S/tools.json  > $S/tools.log  2>&1)   # 2 s
(ulimit -v 900000; timeout 1500 nice $P writeup/code/study/r221.py theory $S/theory.json > $S/theory.log 2>&1)   # 2 s
(ulimit -v 900000; timeout 1500 nice $P writeup/code/study/r221.py run    $S/run.json    > $S/run.log    2>&1)   # 5 s
(ulimit -v 900000; timeout 1500 nice $P writeup/code/study/r221_check.py $S/theory.json $S/run.json $S/check.json > $S/check.log 2>&1)   # 2 s, exit 1: R5 FAIL, 11 of 12
```
