# Round 204, 22 Dec 2026: the integrality engine at its smallest

Companion to [ALPOGE_ZETA_22DEC.md](ALPOGE_ZETA_22DEC.md) (Steps 2, 3, 6: Chebyshev for lattices, divisibility at
inert primes, the balance $x/m+m$). Three small exact computations: (A) Stepanov's auxiliary polynomial over
$\mathbb F_p$, (B) the Chebyshev inequality for the lemniscate numbers, (C) a registered search for an integer
with Gaussian size and full inert divisibility. Scripts: [../r204.py](../r204.py) (parts `A`, `B`, `C`),
[../r204_check.py](../r204_check.py) (independent recomputation; prints every number used below, 18 checks,
all `ok`). Data: [r204_A.json](../../../data/study/r204_A.json), [r204_B.json](../../../data/study/r204_B.json),
[r204_C.json](../../../data/study/r204_C.json). Registration of (C):
[round204.txt](../../../data/study/preregister/round204.txt) (commit `ea241cb7`, before any candidate was computed).

Labels: P = proved here, L = literature, C = computed, H = heuristic.

**In short.** (A) Stepanov's construction, built by linear algebra, shows the balance of the notes in closed
form: bound $=p/2+\tfrac d2 m+\tfrac{d-1}2\tfrac pm$, optimum $m\approx\sqrt p$, and with $m=1$ nothing is
gained. (B) The lemniscate numbers give, as a Chebyshev inequality, only
$\sum_{p\equiv3\,(4),\,p\le n}\log p/p\le\log n-1.12$ against the truth $\tfrac12\log n-0.56$: the integer has the
size of $n!$ but only the inert half of its prime factors; the other half is a cofactor without small primes.
(C) None of eleven registered candidates beats $1/2$: the functions with poles have full divisibility and size
$n!$, the theta functions have Gaussian size and inert valuations $\approx n/(p^2-1)$, a factor $p$ short.

## A. Stepanov's method made explicit

Setting: $p$ odd, $f\in\mathbb F_p[x]$ of odd degree $d$, $g=f^{(p-1)/2}$, $A=(p-d)/2$. For $\epsilon=\pm1$ let
$N_\epsilon=\#\{x\in\mathbb F_p: g(x)=\epsilon\}$ and $N_0=\#\{f(x)=0\}$.

(a1, L: Stepanov 1969; the form used is that of Schmidt's book and of Iwaniec–Kowalski §11) Auxiliary polynomial
$$R(x)=f(x)^m\sum_{j=0}^{J-1}\big(r_j(x)+s_j(x)\,g(x)\big)\,x^{pj},\qquad \deg r_j,\ \deg s_j\le A-1 .$$

(a2, P) Derivatives. $(x^{pj})'=0$ and $g'=-\tfrac12 g f'/f$, so for $k\ge1$
$$\big(f^k(r+sg)\big)'=f^{k-1}\Big((kf'r+fr')+\big((k-\tfrac12)f's+fs'\big)g\Big).$$
Hence $R^{(l)}=f^{m-l}\sum_j(r_j^{(l)}+s_j^{(l)}g)x^{pj}$ with $r^{(l+1)}=(m-l)f'r^{(l)}+f\,(r^{(l)})'$,
$s^{(l+1)}=(m-l-\tfrac12)f's^{(l)}+f\,(s^{(l)})'$, degrees $\le A-1+l(d-1)$. At $x\in\mathbb F_p$ with
$g(x)=\epsilon$: $x^{pj}=x^j$, so $R^{(l)}(x)=0$ for $l<m$ follows from the polynomial identities
$$\phi_l(x):=\sum_j\big(r_j^{(l)}(x)+\epsilon\,s_j^{(l)}(x)\big)x^j\equiv0,\qquad l=0,\dots,m-1 ,$$
which are linear in the $2AJ$ unknown coefficients. At the roots of $f$ the factor $f^{m-l}$ vanishes. For
$m\le p$ the vanishing of $R,R',\dots,R^{(m-1)}$ at $x$ is a zero of order $\ge m$.

(a3, P) $R\ne0$ unless all $r_j,s_j$ vanish. If $h_0+h_1g=0$ with $h_0=\sum r_jx^{pj}$, $h_1=\sum s_jx^{pj}$, then
$h_0^2f=h_1^2f^p=h_1^2f(x^p)$. Both sides are sums $\sum_k x^{pk}c_k(x)$ with $\deg c_k<p$ (left:
$c_k=f\sum_{i+j=k}r_ir_j$ of degree $\le 2(A-1)+d=p-2$; right: $c_k=\sum_e f_e\sum_{i+j=k-e}s_is_j$ of degree
$\le p-d-2$), and such a representation is unique. The lowest non-zero term on the left is $r_{i_0}^2f$, on the
right $f_{e_0}s_{j_0}^2$; equality is impossible because $d$ is odd. So one side is zero, hence both.

(a4, P) Count. Equations: $\sum_{l<m}(A+l(d-1)+J-1)=m(A+J-1)+(d-1)\tfrac{m(m-1)}2$; unknowns $2AJ$. A solution
exists as soon as $2AJ$ exceeds the number of equations, i.e. $J\approx\tfrac m2+\tfrac{d\,m^2}{2p}$. Then
$\deg R\le D=dm+A-1+\tfrac{d(p-1)}2+p(J-1)$ and
$$N_\epsilon+N_0\le\Big\lfloor\frac Dm\Big\rfloor,\qquad
\frac Dm=\frac p2+\underbrace{\frac{d-1}2\cdot\frac pm}_{\text{paid once}}+\underbrace{\frac d2\,m}_{\text{paid per order}}+O(1).$$
The first error term is the degree of the fixed part ($g$ has degree $d(p-1)/2$), spread over the multiplicity:
the "$x/m$" of the notes. The second is $p(J-\tfrac m2)/m$: every further order of vanishing costs
$A+J+l(d-1)$ equations but buys only one unit of multiplicity, so $J$ has to exceed $m/2$ by $dm^2/2p$: the
"$m$" of the notes. Balance at $m=\sqrt{(d-1)p/d}$, bound $p/2+\sqrt{d(d-1)}\sqrt p$. With $m=1$: $J=1$,
$D/m\approx(d+1)p/2>p$, nothing is gained.

(a5, C) All 278 primes $100<p<2000$, $f=x^d+x+c$ with the smallest $c\ge1$ making $f$ squarefree, $d=3,5$,
$m$ chosen to minimise $\lfloor D/m\rfloor$ (the bound holds for $N_++N_0$ and $N_-+N_0$; "Weil" is
$\lfloor(p+(d-1)\sqrt p)/2\rfloor\ge N_\pm$; counts by brute force in both scripts):

| $d$ | $p$ | $m$ | $J$ | $D$ | $\lfloor D/m\rfloor$ | $N_+$ | $N_0$ | $N_-$ | Weil | $m/\sqrt p$ |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 101 | 8 | 5 | 626 | 78 | 52 | 0 | 49 | 60 | 0.80 |
| 3 | 401 | 16 | 9 | 4054 | 253 | 215 | 1 | 185 | 220 | 0.80 |
| 3 | 1009 | 26 | 14 | 15209 | 584 | 516 | 1 | 492 | 536 | 0.82 |
| 3 | 1999 | 36 | 19 | 40084 | 1113 | 985 | 1 | 1013 | 1044 | 0.81 |
| 5 | 101 | 6 | 4 | 630 | 105 | 50 | 3 | 48 | 70 | 0.60 |
| 5 | 401 | 15 | 9 | 4480 | 298 | 220 | 1 | 180 | 240 | 0.75 |
| 5 | 1009 | 28 | 16 | 18296 | 653 | 472 | 3 | 534 | 568 | 0.88 |
| 5 | 1999 | 40 | 22 | 48170 | 1204 | 999 | 3 | 997 | 1088 | 0.89 |

Over all primes $(\lfloor D/m\rfloor-p/2)/\sqrt p\in[2.48,2.94]$ for $d=3$ ($\sqrt6=2.45$) and $[4.56,5.60]$ for
$d=5$ ($\sqrt{20}=4.47$); the optimal $m/\sqrt p$ lies in $[0.53,1.14]$ and $[0.47,1.17]$; the true
$\max|N_+-N_-|/\sqrt p$ is $1.98$ and $2.63$ (Weil: $\le2$ and $\le4$).

Trade-off at fixed $p=1999$, $d=3$ (bound from the count; in brackets the model $p/2+dm/2+(d-1)p/2m$):
$m=1$: 3997 (3000); 2: 2999 (2002); 4: 2001 (1505); 8: 1501 (1261); 16: 1252 (1148); 32: 1127 (1110);
48: 1127 (1113); 64: 1158 (1127); 128: 1236 (1207). The excess over the model is the rounding of $J$ to an
integer (at most $p/m$).

(a6, C) Linear algebra over $\mathbb F_p$ ($p=101,127,151,199$; matrix of the $\phi_l$, Gaussian elimination).
With the columns sorted by the degree of their monomial in $R$ (pairwise distinct), the first free column
gives the kernel vector of smallest $\deg R=:D_{\min}$. For $p=101$ the four polynomials $R$ ($d=3$, $m=8$ and
$d=5$, $m=6$, both signs) were rebuilt with plain integers in the check script: non-zero, degree $510$ resp.
$519$, order $\ge m$ at every point (sum of orders $417$, $396$, $328$, $315$).

| $p$ | $d$ | $m$ | equations | rank | $\lfloor D/m\rfloor$ (count) | $D_{\min}$ | $\lfloor D_{\min}/m\rfloor$ | $N_++N_0$ |
|---|---|---|---|---|---|---|---|---|
| 101 | 3 | 8 | 480 | 432 | 78 | 510 | 63 | 52 |
| 127 | 3 | 11 | 858 | 758 | 95 | 861 | 78 | 63 |
| 151 | 3 | 10 | 880 | 800 | 108 | 910 | 91 | 77 |
| 199 | 3 | 16 | 1952 | 1728 | 139 | 1877 | 117 | 109 |
| 101 | 5 | 6 | 366 | 330 | 105 | 519 | 86 | 53 |
| 127 | 5 | 10 | 850 | 730 | 118 | 919 | 91 | 69 |
| 151 | 5 | 8 | 728 | 656 | 136 | 933 | 116 | 74 |
| 199 | 5 | 11 | 1353 | 1203 | 167 | 1574 | 143 | 110 |

Trade-off at $p=101$ with the true kernel, $\lfloor D_{\min}/m\rfloor$ for $m=1,\dots,20$:
$d=3$: 153, 79, 88, 68, 75, 64, 64, 63, 63, 64, 64, 64, 64, 65, 65, 66, 66, 67, 67, 68 (true 52, Weil 60);
$d=5$: 255, 132, 124, 97, 80, 86, 84, 76, 76, 77, 77, 78, 78, 79, 80, 81, 82, 84, 85, 86 (true 53, Weil 70).

(a7, C; the reason is L in substance) The equations of (a4) are far from independent. On all 50 computed
systems the rank is $m(A+J-1)+\mathrm{extra}$ with $\mathrm{extra}=2\lfloor m/2\rfloor$ for $d=3$ and
$\mathrm{extra}=m(m+2)/2$ ($m$ even), $(m-1)(m+3)/2$ ($m$ odd) for $d=5$, against $(d-1)m(m-1)/2$ in the count:
the growth per order is $\approx(g-1)l$ and not $(d-1)l=2g\,l$ ($g=(d-1)/2$ the genus). This is the
Riemann–Roch count of Bombieri's version: vanishing to order $m$ along the diagonal of $C\times C$ costs
$\deg+l(2g-2)$ conditions at order $l$ (conormal bundle $=$ canonical bundle), of which the odd half is seen
here. (H) With this rank $J\approx\tfrac m2+\tfrac{g m^2}{2p}$ and $D/m\approx p/2+g\,m/2+g\,p/m$, optimum
$m=\sqrt{2p}$, bound $p/2+\sqrt2\,g\sqrt p$ ($64.7$ and $78.9$ at $p=101$; computed $63$ and $76$), between
Stepanov's count $\sqrt{2g(2g+1)}\sqrt p$ and Weil's $g\sqrt p$.

**Dictionary.**

| number field (notes, Steps 2–6) | function field (Stepanov) |
|---|---|
| a non-zero integer $\Delta$ | a non-zero polynomial $R$ (step a3) |
| $\sum_p e_p\log p\le\log\lvert\Delta\rvert$ | $\sum_x \mathrm{ord}_x R\le\deg R$ |
| primes $p$ (inert ones), weight $\log p$ | points $x\in\mathbb F_p$ with $g(x)=\epsilon$, weight 1 |
| exponent $e_p\approx a\,p/(p^2-1)$ of the $a$-th derivative | order of vanishing $m$ |
| divisibility for free: height-two formal group | vanishing for free: $(x^p)'=0$, $x^p=x$ on the points |
| size: Stirling, linear term | degree $D\approx pJ+dp/2$ |
| chain of $m$ theta lifts | $m$ orders of derivative |
| error $x/m$ (ends of the chain) | $(d-1)p/2m$ (degree of $g$, paid once) |
| error $m$ (per step) | $dm/2$ (equations per order) |
| $m\approx\sqrt x$, exponent $1/2$ | $m\approx\sqrt p$, error $O(\sqrt p)$ |
| $m=1$: nothing gained (part B) | $m=1$: $D/m\approx(d+1)p/2>p$ |
| matching linear terms ("the reason the method can work") | leading term $pJ/m=p/2$: $J/m=1/2$ because $r$ and $s$ double the unknowns |

What the dictionary does not carry over: in $\mathbb F_p[x]$ the number of unknowns grows linearly in $J$ while
each column $x^{pj}$ adds degree $p$; the gain is the factor $2$ between unknowns ($2AJ$) and conditions
($\approx m(A+J)$). The number-field side needs a family of integers with the same two-for-one property; part
(B) shows that a single sequence does not have it, part (C) that the nearest relatives do not either.

## B. The number-field toy with $m=1$: lemniscate numbers

$A_n=\mathrm{sl}^{(n)}(0)$, $\mathrm{sl}''=-2\,\mathrm{sl}^3$, exact for $n\le2001$ ($n\equiv1\bmod4$; 500 values with
$n\ge5$). Independent routes in the check script: $\wp$ by the Weierstrass recursion and $\mathrm{sl}=\wp^{-1/2}$
($n\le405$), Lagrange inversion of $\mathrm{arcsl}$ ($n\le61$), and $\mathrm{sl}'^2=1-\mathrm{sl}^4$ modulo two
61-bit primes ($n\le2001$).

(b1, L, checked C) $v_p(A_n)\ge\lfloor np/(p^2-1)\rfloor$ for $p\equiv3\bmod4$ (Katz 1981; R Thm Le18): 0
violations for all $p\le n\le2001$. In 244 of 500 cases some $p$ exceeds the floor, by at most 5 in total.
(b2, C) $v_2(A_n)=(n-1)/2$ for $5\le n\le2001$.
(b3, L asymptotically, C) $\lvert A_n\rvert R^{n+1}/(4\,n!)\to1$, $R=\varpi/\sqrt2=1.8540746773$; the ratio is
$1.0156$ at $n=5$ and within $7.2\cdot10^{-5}$ of 1 from $n=9$; so $\lvert A_n\rvert\le4.07\,n!\,R^{-n-1}$ for
$5\le n\le2001$.

(b4, C) The Chebyshev inequality $\sum_{p\equiv3(4)}v_p\log p\le\log\lvert A_n\rvert$, term by term. $S_3$: inert
primes $\le n$; $S_3^{\rm fl}$: the same with $v_p$ replaced by the floor of (b1); $T=\sum np\log p/(p^2-1)$
(no rounding); "split": primes $\equiv1\bmod4$ below $10^6$; "inert $>n$": below $10^6$; cofactor: what is left
after all primes below $10^6$.

| $n$ | $\log\lvert A_n\rvert$ | $S_3$ | $S_3^{\rm fl}$ | $T$ | $v_2\log2$ | split | inert $>n$ | cofactor | $\rho=S_3/\log\lvert A_n\rvert$ |
|---|---|---|---|---|---|---|---|---|---|
| 101 | 306.77 | 167.67 | 163.59 | 180.63 | 34.66 | 5.06 | 0 | 99.38 | 0.5466 |
| 201 | 745.21 | 393.44 | 393.44 | 435.40 | 69.31 | 12.37 | 0 | 270.09 | 0.5280 |
| 401 | 1759.69 | 920.03 | 910.97 | 995.12 | 138.63 | 0 | 0 | 701.04 | 0.5228 |
| 801 | 4064.88 | 2097.63 | 2097.63 | 2265.20 | 277.26 | 0 | 11.84 | 1678.15 | 0.5160 |
| 1201 | 6578.94 | 3396.04 | 3394.94 | 3641.92 | 415.89 | 13.74 | 10.83 | 2742.44 | 0.5162 |
| 1601 | 9228.73 | 4777.52 | 4777.52 | 5109.24 | 554.52 | 0 | 7.65 | 3889.05 | 0.5177 |
| 2001 | 11979.51 | 6188.29 | 6188.29 | 6585.77 | 693.15 | 9.00 | 0 | 5089.07 | 0.5166 |

The deficit $\log\lvert A_n\rvert-S_3$ is $139.1,\ 351.8,\ 839.7,\ 1967.3,\ 3182.9,\ 4451.2,\ 5791.2$, i.e.
$\tfrac12n\log n-0.91\,n$ at $n=2001$ ($\tfrac12n\log n=7605.2$). Primes $\equiv1\bmod4$ do divide $A_n$, but
only by accident: a split prime below $10^6$ occurs in 212 of the 500 values (most often 181, 157, 233), an
inert prime in $(n,10^6)$ in 157; they carry at most a few units of $\log$. At $n=2001$ the cofactor has 7342
bits and no prime factor below $10^6$.

(b5) Where the factor 2 is lost. Compare $2001!$: $\log 2001!=13214.13=6606.27$ (inert) $+\,5225.72$ (split)
$+\,1382.14$ (prime 2), all of it small primes. Passing to $A_{2001}$:

| part | $2001!$ | $A_{2001}$ | change |
|---|---|---|---|
| inert primes | 6606.27 | 6188.29 | $-418$: exponent $np/(p^2-1)$ and not $n/(p-1)$, and rounding (D1: $T-S_3^{\rm fl}=397.5=0.199\,n$; (H) $(1-\gamma)n/2=0.211\,n$) |
| prime 2 | 1382.14 | 693.15 | halved |
| split primes | 5225.72 | 9.00 | gone (D2) |
| cofactor $>10^6$ | 0 | 5089.07 | new: no divisibility to collect |
| total | 13214.13 | 11979.51 | $-1234.62=-(n+1)\log R+\log4$ |

So defect D3 of the notes is not a loss in the inert divisibility (90 to 94 % of $T$ is present) but in the
size: the split half of $n!$ is replaced by an archimedean cofactor of almost the same size
($5089$ against $5226$), and the whole gain of the analytic normalisation is the linear term $n\log R$.

(b6, P from b1, b3) The explicit Chebyshev-type bound. Put $M_3^{\ast}(n)=\sum_{p\equiv3(4),\,p\le n}\frac{p\log p}{p^2-1}$
$(\ge M_3(n)=\sum\log p/p)$ and $\theta_3(n)=\theta(n;4,3)$. From $\lfloor y\rfloor>y-1$:
$$n\,M_3^{\ast}(n)-\theta_3(n)<\sum_{p\equiv3(4),\,p\le n}\Big\lfloor\frac{np}{p^2-1}\Big\rfloor\log p\le\log\lvert A_n\rvert\le\log\big(4.07\,n!\,R^{-n-1}\big),$$
and with $\log n!\le n\log n-n+\tfrac12\log(2\pi n)+\tfrac1{12n}$, for $n\equiv1\bmod4$, $5\le n\le2001$
(beyond 2001 with $4.07$ replaced by $4(1+o(1))$, L):
$$M_3^{\ast}(n)<\log n-1-\log R+\frac{\theta_3(n)+\tfrac12\log(2\pi n)+\log(4.07/R)+\tfrac1{12n}}n .$$
With Chebyshev's $\theta_3(n)<2n\log2$ (central binomial coefficient restricted to the class) this is
unconditional: $M_3^{\ast}(n)<\log n+2\log2-1-\log R+o(1)=\log n-0.231+o(1)$. With (b2) (C only) the constant
improves by $\tfrac12\log2$.

| $n$ | truth $M_3$ | truth $M_3^{\ast}$ | $\theta_3/n$ | lemniscate, exact $(\log\lvert A_n\rvert+\theta_3)/n$ | with $2^{(n-1)/2}$ removed | $n!/2^{v_2(n!)}$ |
|---|---|---|---|---|---|---|
| 101 | 1.7341 | 1.7884 | 0.4347 | 3.4720 | 3.1288 | 3.4160 |
| 401 | 2.4272 | 2.4816 | 0.4729 | 4.8611 | 4.5154 | 4.7904 |
| 2001 | 3.2369 | 3.2912 | 0.4954 | 6.4822 | 6.1358 | 6.4085 |

At $n=2001$ the closed form gives $6.4822$ (with the true $\theta_3$) and $7.3731$ (with $2\log2$). The truth is
$M_3(n)=\tfrac12\log n-0.564$ at $n=2001$. The last column is the classical bound from the same argument applied
to $n!$ with only its power of 2 removed ($\sum_{p\equiv3(4)}\lfloor n/p\rfloor\log p\le\log n!-v_2(n!)\log2$):
leading terms $\log n-1-\log2$ against $\log n-1-\log R$ ($\log R=0.617<\log2=0.693$). **The lemniscate integer
at $m=1$ gives a bound of the same shape as the trivial one from $n!$, coefficient 1 of $\log n$ where the truth
has $\tfrac12$; it is weaker than $n!/2^{v_2}$ by $0.076$ in the constant, and stronger by $0.27$ once its own
power of 2 is removed.** Unlike Chebyshev's binomial coefficient it gives no bound $\theta_3(x)=O(x)$ at all,
because its size is $n\log n$ and there is no quotient $A_{2n}/A_n^2$.

## C. The search for a better integer (registered)

Statistic: $\rho(n)=S(n)/\log\lvert V_n\rvert$, $S=\sum_{p\equiv3(4),\,p\le n}v_p(V_n)\log p$; $F=S/T$ (fraction of
full inert divisibility), $G=\log\lvert V_n\rvert/(\tfrac12\log n!)$ (1 = Gaussian, 2 = size $n!$). Rule R1: beats
$1/2$ iff $\rho(401)\ge0.6$ and $\rho(401)\ge\rho(201)$. Lattice $g_2=4$, $g_3=0$, $\wp=1/\mathrm{sl}^2$;
$V_n=n![z^n]f$ unless stated. Entries: $\rho$ / $F$ / $G$ / $v_3$.

| candidate | $n\approx101$ | $n\approx201$ | $n\approx401$ | R1 |
|---|---|---|---|---|
| C0 $\mathrm{sl}$ (control) | 0.547 / 0.928 / 1.666 / 37 | 0.528 / 0.904 / 1.716 / 75 | 0.523 / 0.925 / 1.754 / 150 | no |
| C1 $\mathrm{sl}^2$ | 0.523 / 0.903 / 1.688 / 38 | 0.533 / 0.919 / 1.727 / 75 | 0.521 / 0.924 / 1.759 / 150 | no |
| C2 $\mathrm{sl}^3$ | 0.535 / 0.913 / 1.706 / 39 | 0.517 / 0.897 / 1.736 / 76 | 0.521 / 0.927 / 1.764 / 151 | no |
| C3 $\mathrm{cl}$ | 0.479 / 0.909 / 1.854 / 39 | 0.483 / 0.905 / 1.876 / 75 | 0.482 / 0.919 / 1.892 / 150 | no |
| C4 $\wp-z^{-2}$ (Hurwitz numbers) | 0.587 / 0.897 / 1.495 / 37 | 0.588 / 0.919 / 1.565 / 75 | 0.565 / 0.924 / 1.620 / 150 | no |
| C5 $\sigma$ | 0.155 / 0.125 / 0.790 / 13 | 0.127 / 0.104 / 0.820 / 26 | 0.101 / 0.086 / 0.844 / 48 | no |
| C6 $\sigma_2=\sigma/\mathrm{sl}$ | 0.166 / 0.130 / 0.781 / 13 | 0.109 / 0.090 / 0.820 / 25 | 0.104 / 0.089 / 0.844 / 48 | no |
| C7 $\sigma^2\wp$ | 0.130 / 0.128 / 0.980 / 13 | 0.091 / 0.090 / 0.981 / 25 | 0.090 / 0.089 / 0.982 / 48 | no |
| C8 $\sigma_1=\sigma\sqrt{\wp-1}$ | 0.161 / 0.129 / 0.788 / 14 | 0.127 / 0.104 / 0.816 / 26 | 0.109 / 0.093 / 0.844 / 49 | no |
| C9 $n![t^n]\sigma(\mathrm{arcsl}\,t)$ | 0.068 / 0.135 / 1.962 / 13 | 0.053 / 0.104 / 1.981 / 26 | 0.041 / 0.082 / 1.991 / 48 | no |
| C10 $n![t^n](\sigma(\mathrm{arcsl}\,t)/t)^2$ | 0.055 / 0.108 / 1.967 / 13 | 0.045 / 0.090 / 1.984 / 25 | 0.044 / 0.089 / 1.992 / 48 | no |

(Indices: the first non-zero coefficient at or after 101, 201, 401; full divisibility at 3 would be $3n/8=37.9$,
$75.4$, $150.4$.) All values are integers except C4 (denominators at 2 and split primes only).

Scoring of the registration.
- R1: no candidate beats $1/2$; the control fails R1 as required.
- P1 ($n!$-size candidates C1–C4, C9, C10: $G(401)\in[1.5,2]$, $\rho(401)\in[0.40,0.58]$): $G$ passed for all six;
  $\rho$ passed for C1–C4, **failed for C9 and C10** ($0.041$, $0.044$: the coordinate $t$ restores the size
  $n!$ without restoring the divisibility; predicted wrongly).
- P2 (theta functions C5–C8: $G\in[0.8,1.2]$, $F\le0.5$, $\rho\in[0.20,0.55]$): $G$ and $F$ passed;
  **$\rho$ failed low** ($0.090$ to $0.109$).
- P3 ($F(401)\ge0.85$ for C1–C3): passed ($0.919$ to $0.927$).

Post hoc (C, not registered): for $\sigma$ the inert valuations follow $n/(p^2-1)$ and not $np/(p^2-1)$:
$v_3=13,26,48$ against $12.6,25.1,50.1$; $v_7=3,4,8$ against $2.1,4.2,8.4$; $v_{11}=1,2,3$ against $0.8,1.7,3.3$.
This reproduces the "13 against 37.9" of the notes and explains why $F$ falls with $n$: the sum
$\sum_p n\log p/(p^2-1)$ is $O(n)$ with no $\log n$. The best ratio in the list is C4 (Hurwitz numbers,
$0.565$ at $n=402$, falling), which is the linear term at work ($G=1.62$), not a new leading term.

## Classical and ours

Classical (read as stated): Stepanov's method (S. A. Stepanov, Izv. Akad. Nauk SSSR 33 (1969); E. Bombieri,
Sém. Bourbaki 430 (1973); W. M. Schmidt, *Equations over finite fields*, LNM 536 (1976); these three are cited
from memory of the standard construction, not re-read today); A. Hurwitz, Math. Ann. 51 (1899) (the numbers of
C4; not re-read); N. Katz, *Divisibilities, congruences, and Cartier duality* (1981) for (b1) (not found online
today; cited through Gallego's abstract, which says a theorem of Katz gives the inequality $\ge$); Bannai–Kobayashi,
Duke Math. J. 153 (2010), arXiv math/0610163 (abstract read: reduced theta function of the Poincaré bundle as
generating function of Eisenstein–Kronecker numbers, p-adic measure at ordinary $p$, a section on supersingular
$p$) and their unpublished manuscript on divisibilities at supersingular primes (title only, seen in the
references of Ônishi, arXiv 1510.03002, whose abstract was read: Hurwitz integrality of $\sigma$); L. H. Gallego,
Zenodo 10.5281/zenodo.24989347 (8 Dec 2026; record page read: Thm 23, $v_p(A_{1+(p^2-1)M})=pM+v_p(M)$). The
2016 Bannai–Kobayashi paper was not located.

Ours (computed or derived here, none claimed new): the explicit trade-off curve and the rank law of (a7) on 50
systems; the term-by-term decomposition (b4)–(b5); the bound (b6) and its comparison with $n!$; the table of
(C) and the rate $n/(p^2-1)$ for $\sigma$. The rate for $\sigma$ is very likely contained in Bannai–Kobayashi's
supersingular results; this was not checked.

## Lesson

1. The balance $x/m+m$ is already in the smallest instance: degree paid once against equations paid per order.
   What makes Stepanov work is not the multiplicity but that conditions and unknowns grow at different rates
   (two unknowns $r_j,s_j$ per column, one condition), so that the main terms match ($J/m=1/2$) and only the
   errors remain. The number-field chain needs the same matching (notes, Step 5).
2. At $m=1$ the lemniscate numbers give a Chebyshev bound no better in shape than $n!$: the factor 2 sits in the
   size, where the split primes have become an unstructured cofactor.
3. Within one lattice and one variable the two properties exclude each other on the list tried: poles give
   divisibility $np/(p^2-1)$ and size $n!$; entire functions give Gaussian size and divisibility $n/(p^2-1)$.
   The product of the two shortfalls is the same factor: to keep both one needs what the notes call the Fock
   norm and the weights (Step 4), i.e. a lattice of functions with a metric, not a sequence of integers.
   Next assumptions to break: one variable (two-variable Eisenstein–Kronecker numbers), one lattice (a chain
   of isogenous lattices, the analogue of $x^{pj}$), and integers (norms in place of values).
