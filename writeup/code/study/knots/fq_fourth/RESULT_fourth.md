# The fourth-moment twin of 9ee in $\mathbb{F}_q[t]$ (24 Dec 2026, fork)

Setting as in KNOTS 9ee: $S_g(n)=\sum_{\deg f=n\ \mathrm{irr}}(f/g)$, $g$ monic squarefree of degree $d$, $I_n=\#\{f\}$, $\#g_d=(q-1)q^{d-1}$ ($d\ge 2$), $\#g_1=q$. New objects:

* $M_k(n,d)=\sum_g S_g^k$, $\kappa_4(n,d)$ = fourth cumulant of $S_g$ over $g$ (exact rationals).
* $Q_4(n,d)=\sum_g\sum_{f_1,f_2,f_3,f_4\ \mathrm{distinct}}\chi_g(f_1f_2f_3f_4)$ (ordered 4-tuples; Newton: $Q_4=\sum_g[S^4-6S^2D+3D^2+8S^2-6D]$, $D_g=\#\{f:\ g\nmid f\}$). $Q_4(n,0)=I(I-1)(I-2)(I-3)$ ($g=1$).

Code: `m4.py` / `m4b.py` (exact tables), `tuple_identity.py` (per-tuple identities), `check_sumrule.py`, `kappa_cmp.py` (USp model), `birch_n3.py`, `birch_fit2.py`, `theorem6_check.py` (closed forms at $n=3$). Logs alongside. All runs under `ulimit -v 1400000`, timeout, nice; longest 4 min.

## 1. Exact identities for four primes (proved, checked per tuple)

Let $h=f_1f_2f_3f_4$ (squarefree, degree $4n$), $L(u,\chi_h)=\sum_{g\ \mathrm{monic}}\chi_h(g)u^{\deg g}=\sum_j c_ju^j=(1-u)P(u)$, $\deg P=4n-2$, $p_{4n-2-j}=q^{2n-1-j}p_j$, $c_j=p_j-p_{j-1}$. The squarefree generating series is $L(u,\chi_h)(1-qu^2)(1-u^{2n})^{-4}$, so for $Z_d(h)=\sum_{g\ \mathrm{sqfree},\deg d}\chi_h(g)$:

$$Z_d=c_d-qc_{d-2}\ (d<2n),\qquad Z_{2n}=c_{2n}-qc_{2n-2}+4,\qquad Z_{2n+1}=c_{2n+1}-qc_{2n-1}+4c_1 .$$

**Theorem 2'(4) (four-prime sum rule).** Per tuple $\sum_{d=0}^{2n}Z_d=p_{2n}-qp_{2n-2}+4=4$ (centre of the functional equation). Summed: $\sum_{d=0}^{2n}Q_4(n,d)=4\,Q_4(n,0)=4I(I-1)(I-2)(I-3)$.
The four-prime self-dual point is $d=2n$ ($\deg h=2d$), not $d=n$.

**Theorem 1(4).** $Z_{2n+1}=qZ_{2n}+4(c_1-q)$, hence $Q_4(n,2n+1)=q\,Q_4(n,2n)+4\,[Q_4(n,1)-q\,Q_4(n,0)]$ (the pair version has no correction because $u^{2n}$ lies beyond $d=n+1$).

For $2m$ primes the same argument gives $\sum_{d\le mn}Z_d=p_{mn}-qp_{mn-2}+(\text{corrections from }(1-u^{2n})^{-2m})$; for $m=1$ the correction is $0$ (Theorem 2'), for $m=2$ exactly $+4$, for $m\ge 3$ it is $2m(p_n-qp_{n-2})+\dots$, not a constant.

Checks (`tuple_identity.py`): all 70 tuples at $q=3,n=3$ and 40 tuples at $q=5,n=3$ pass the three identities exactly (with $c_0=1$). Aggregated (`check_sumrule.py`): sum rule PASS at $(q,n)=(3,3),(3,5),(5,3)$; Theorem 1(4) PASS at $(3,3),(3,5),(5,3),(7,3)$; pair sum rule PASS at $(3,3),(3,5),(3,7),(5,3)$.

## 2. Exact tables (computed)

$\kappa_4/I_n^2$ (exact cumulant, means included; $g=1$ row excluded):

| $q,n$ | $d=n-2$ | $n-1$ | $n$ | $n+1$ | $n+2$ | $\dots$ | $2n-1$ | $2n$ | $2n+1$ |
|---|---|---|---|---|---|---|---|---|---|
| 3, 3 | 0 | 0 | $-1.5856$ | $-0.5116$ | $-0.1476$ | | $-0.1476$ | $+0.0983$ | $-0.3018$ |
| 3, 5 | $-0.0833$ | $-0.0833$ | $-1.3275$ | $-0.4345$ | $-0.2215$ | $-0.2702$ (d=8) | $-0.0185$ | $+0.0317$ | $-0.1341$ |
| 3, 7 | $-0.0515$ | $-0.2091$ | $-0.8322$ | $-0.3920$ | $-0.1005$ | | | | |
| 5, 3 | 0 | 0 | $-1.0212$ | $-0.5993$ | $-0.0219$ | | $-0.0219$ | $+0.0316$ | $-0.2035$ |
| 5, 5 | $-0.1835$ | $-0.1835$ | $-0.8396$ | $-0.5130$ | | | | | |
| 7, 3 | | | $-0.9536$ | | | | | $+0.0210$ | $-0.0982$ |

(Full rows with $M_1..M_4$, $Q_2$, $Q_4$ in `m4_*.log` and `rows.jsonl`.) Observation: for $d\le (n+1)/2$ the per-$g$ moments of all orders agree between $d=2m+1$ and $2m+2$ (e.g. $n=7$: $d=3,4$ equal; $d=5,6$ not); not pursued.

## 3. USp comparison at the self-dual point $d=n$ (computed)

Model: $nS_g=-(q^{n/2}\,\mathrm{tr}\,U^n+a_g)$, $U\in USp(2G)$ Haar, $G=\lfloor (d-1)/2\rfloor$, $a_g$ = exact prime-power term (+1 for even $d$), $U$ independent of $a_g$. For $n\ge 2G+1$ (Rains): $E[(\mathrm{tr}\,U^n)^2]=2G$, $E[(\mathrm{tr}\,U^n)^4]=12G^2-6G$, so $\kappa_4(\mathrm{tr}\,U^n)=-6G$ and the model plateau is

$$\frac{\kappa_4}{I_n^2}\to-\frac{3(n-1)}{n^2}\quad(q\to\infty,\ d=n):\ -\tfrac23,\ -0.48,\ -0.367\ (n=3,5,7).$$

(Weyl-integral check of the moments: `usp_*.log`, agrees with the i.i.d. values whenever $n\ge 2G+1$; for $d=2n$, $n<2G$ and the Weyl values differ: $E[T^4]=12$ at $G=2,n=3$ vs i.i.d. 36.)

`kappa_cmp.log` ($\kappa_4/I^2$):

| $q,n,d$ | exact | USp model | excess | pair excess $/I$ | Wick $6E_2\Delta E_2/I^2$ |
|---|---|---|---|---|---|
| 3,3,3 | $-1.586$ | $-0.845$ | $-0.741$ | $+0.269$ | $+1.268$ |
| 3,5,5 | $-1.328$ | $-0.492$ | $-0.836$ | $+0.244$ | $+1.187$ |
| 3,7,7 | $-0.832$ | $-0.368$ | $-0.464$ | $+0.167$ | $+0.859$ |
| 5,3,3 | $-1.021$ | $-0.724$ | $-0.298$ | $+0.142$ | $+0.604$ |
| 5,5,5 | $-0.840$ | $-0.482$ | $-0.358$ | $+0.118$ | $+0.566$ |
| 3,3,6 | $+0.098$ | $-0.001$ | $+0.099$ | $-0.115$ | $-0.547$ |
| 3,5,10 | $+0.032$ | $0.000$ | $+0.032$ | $-0.014$ | $-0.068$ |
| 5,3,6 | $+0.032$ | $0.000$ | $+0.032$ | $-0.032$ | $-0.138$ |

Reading: at $d=n$ the fourth moment carries the self-dual excess at roughly half the Wick-propagated strength ($(E_4-E_4^{USp})/I^2=0.74,0.53,0.48$ vs Wick $1.27,1.19,0.86$), i.e. the self-dual term has a negative connected four-point part; the distribution of $S_g$ at $d=n$ is flatter than USp (kurtosis 1.81 vs 2.25 at $n=5$, 2.21 vs 2.50 at $n=7$). At the four-prime self-dual point $d=2n$ the USp model is Gaussian ($\kappa_4=0$) and the exact $\kappa_4/I^2$ is positive: $0.098$ (3,3), $0.032$ (5,3), $0.021$ (7,3), $0.032$ (3,5). Only the $n=3,d=3$ excess is derived (section 4); the $d=2n$ values are genus-$n-1$ (BFvdG) territory, open.

## 4. Theorem 6: closed form of the fourth moment at $n=3$, $d=3$ (computed, proof route named)

For $\deg g=3$, $L(u,\chi_g)=1-a_gu+qu^2$ with $a_g$ the Frobenius trace of $y^2=g(x)$, and the prime-power decomposition of the $u^3$ coefficient of $u\,\frac{d}{du}\log L$ gives (proved)

$$S_g(3)=-\frac{a_g\,(a_g^2-3q-1)}{3}.$$

Moments of $a_g$ over monic squarefree cubics, $F_R(q)=\sum_g a_g^{2R}$ (Birch 1968 type; fitted exactly at the 18 primes $5\le q\le 71$, `birch_n3.log`, `birch_fit2.log`, `theorem6_check.log`):

$$F_0=q^3-q^2,\ F_1=q^4-q^3-q^2+q,\ F_2=2q^5-2q^4-3q^3+2q^2+q,\ F_3=5q^6-5q^5-9q^4+4q^3+4q^2+q,$$
$$F_4=14q^7-14q^6-28q^5+8q^4+13q^3+6q^2+q,\quad F_5=42q^8-42q^7-90q^6+15q^5+40q^4+26q^3+8q^2+q-q(q-1)\tau(q),$$
$$F_6=132q^9-132q^8-297q^7+22q^6+121q^5+100q^4+43q^3+10q^2+q-11q^2(q-1)\tau(q).$$

(Catalan leading terms; $\tau$ enters $F_5$ at weight 12 and $F_6$ through the weight-12 component of $t^{12}$; no weight-14 form exists.) Hence

$$9\,M_2(3,3)=q^2(q^2-1)(2q^2+1),\qquad 81\,M_4(3,3)=2q^3(q^2-1)(3q^4+3q^3+3q^2+q+1)+q(q-1)(q+4)\,\tau(q),$$

$$\kappa_4(3,3)=-\frac{(q+1)(6q^5+6q^4+6q^3+10q^2+q+3)-(q+4)\tau(q)/q}{81},\qquad
\frac{\kappa_4}{I_3^2}=-\frac23-\frac{4}{3q}-\frac{8}{3q^2}-\frac{40}{9q^3}+\dots+\frac{(q+4)\tau(q)}{9q^3(q^2-1)^2}.$$

Checks: both closed forms match the Jacobi-symbol tables at $q=3,5,7,11,13,17,19$ exactly (including $q=3$, where the translation to depressed cubics is unavailable) and the point-count data at all 18 primes; $M_2$ agrees with $\Pi(3,3)=I_3(q^2+1-I_3)$. The $q\to\infty$ limit $-2/3$ is the Rains/USp value. The modular term has relative order $q^{-1/2}$ (vs $q^{-3/2}$ for $\tau$ in the second moment at $n=5$): the fourth moment sees the cusp form one order earlier. Status: the identity for $S_g$ and the reduction to $F_R$ are proved; $F_0..F_6$ are Birch's moment formulas (literature, Birch 1968 via Eichler–Selberg) reproduced here numerically with 4–9 spare primes each; so Theorem 6 is "computed, proof route = Birch".

## 5. What this adds / open

* Two new exact theorems of the 9ee type for four primes (sum rule with the $+4$ end correction, Theorem 1(4) with its $4[Q_4(n,1)-qQ_4(n,0)]$ correction) and the first exact fourth-moment closed form (Theorem 6), with $\tau(q)$ at relative order $q^{-1/2}$.
* The fourth cumulant at the self-dual point has a universal $q\to\infty$ limit $-3(n-1)/n^2$ (Rains) with $O(1/q)$ arithmetic corrections; at $n=3$ all of them are explicit.
* Open: closed form of $\kappa_4(n,n)$ for $n=5,7$ (genus 2, 3: Siegel moments of degree $4n$); the $d=2n$ positive cumulant (genus $n-1$ sextic family at $n=3$); the leading $1/q$ coefficient of $\kappa_4(n,n)/I^2$ for general odd $n$ (at $n=3$: $-4/3$); the Z-side analogue (9x–9z: fourth cumulant = four-point correlation below the period) should be tested against the F_q[t] sign pattern: negative at $d=n$, positive at $d=2n$.
