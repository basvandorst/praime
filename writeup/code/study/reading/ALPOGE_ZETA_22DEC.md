# Reading notes, 22 Dec 2026: the two expositions of the Alpöge–Claude proof of RH

Sources (downloaded texts, not in the repo):

- R: *The Alpöge–Claude proof of the Riemann hypothesis explained for the Riemann zeta function*,
  Claude Fable 5.2, Codex Astra 6.2, Gemini Carbon, at the behest of M. O. Rubinstein, v2, 9 Dec 2026, 265 pp.
  https://math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/zeta-paper_v2.pdf
- S: S. Slijepčević (with "Aleph"), outline of the proof for all Dirichlet characters, 21 Nov 2026, 94 pp.
  https://hexagonmath.org/pdf/2611.00812

Status of both: expositions of a Lean development (17 million lines, 175,187 files, 1,478,198 declarations
on the path of `riemannHypothesis`). Neither proves the arithmetic heart. R proves the analytic reduction
in full and two auxiliary estimates from cited theorems; S states the Lean's structure at the top level.

## 1. The architecture (common to R and S)

Statistic (R (I.2), S (2.1)): $S(x)=\sum_{n\le x}\Lambda(n)(x/n-1)$, $G(x)=S(x)-x\log x+(1+\gamma)x$.
Mellin transform (R (I.3)):
$$F(s)=\int_1^\infty G(x)x^{-s-1}dx=-\frac{\zeta'(s)}{\zeta(s)}\frac{1}{s(s-1)}-\frac{1}{(s-1)^2}+\frac{1+\gamma}{s-1}.$$
Explicit formula (R (I.4)): $G(x)=\log 2\pi-\sum_\rho x^\rho/(\rho(\rho-1))+O(x^{-2})$, absolutely convergent;
$\sum_\rho 1/(\rho(1-\rho))=2+\gamma-\log 4\pi=0.0461$; under RH $|G(x)-\log 2\pi|\le 0.0462\sqrt x$.

Step 1 (proved, R Part II §1): if $G(x)\le x^\theta$ on $[Y,Y^{3/2}]$ for arbitrarily large $Y$, then
$\zeta(s)\ne 0$ for $\Re s>\theta$. Proof by high derivatives $A_j(s)=(-1)^jF^{(j)}(s)/j!$ at $\sigma\ge 252$,
$j\approx \tfrac54(\sigma-2)\log Y$; the kernel $u^je^{-\sigma u}/j!$ concentrates on the window; a pole at
distance $d<\sigma-\theta$ forces $|A_j|\ge c_1 d^{-j}$. Second proof from Kaczorowski–Pintz 1986 (sign changes
in $[T^{1-\alpha},T]$). S has the same as Prop. 2.2 (window Landau theorem), in outline only.

Step 2 (Chebyshev for lattices): $\sum_p e_p\log p\le\log|\Delta|$; for maps of lattices
$\mu(L)+\frac1r\log[M:T(L)]\le\mu(M)+\log\|T\|$ (R (II.61)), $\mu(L)\le\mu_{\max}(M)+\log\|T\|$ (R (II.62)).

Step 3 (divisibility without floors): at a prime inert in a CM field the formal group has height two,
logarithm $X+X^{p^2}/p+X^{p^4}/p^2+\dots$, and the $a$-th derivative gains $a\,p/(p^2-1)=a(1/p+1/p^3+\dots)$
(R (I.11)): only odd powers of $p$. Lemniscate numbers $A_n=\mathrm{sl}^{(n)}(0)$:
$v_p(A_n)\ge\lfloor np/(p^2-1)\rfloor$ (R Thm Le18); Gallego (Zenodo, 8 Dec 2026):
$v_p(A_{1+(p^2-1)M})=pM+v_p(M)$. Defects: rounding (D1), only inert primes (D2), size
$|A_n|=4\,n!\,R^{-n-1}$, $R=\varpi/\sqrt2$, twice too large in the leading term (D3).

Step 4 (repairs): Gaussian (Fock) norm $\|z^a\|^2=a!$ halves the size; a weight $w$ per place turns
$(a/p^h-w)_+=w(x/p^h-1)_+$ with $x=a/w$: the ramp of $G$ appears (R (I.21)); $b=\exp(x^\varepsilon)$,
$a\approx xb$; the coefficient $1-\chi_d(p^h)$ selects odd powers of inert primes; the field
$E=\mathbb Q(\zeta_N+\zeta_N^{-1},\sqrt{-q},\sqrt{-d})$, $N=4n$, $n\approx x^{2+8\varepsilon}$, gives a table
with 2 rows (value of $\chi_q$) and $n$ columns ($\pm r \bmod N$); distinguished cells (row 1, columns in a
Behrend set $T_2$ of density $\ge x^{-\varepsilon}$) carry weight $\approx b$ (scale $x$), all others weights so
small that their scale is $\ge\frac13\exp(x^{\varepsilon/3})$.

Step 5, the main inequality (M) (R §4.3, quoted from Lean):
$$\frac1n\sum_{u\in H}\sum_{t\in T}\sum_{j=1}^m(P_{u,t,j}-M_{u,t,j})\le E,\qquad
\frac EB\le x^{C\varepsilon}\Big(\frac xm+\frac{xm}k+m+\frac k{n^2}\Big),\quad B=|T|mb\delta/2,$$
$m\asymp x^{1/2-\varepsilon/16}$, $k\asymp x^{9/2+10\varepsilon}$, $n\asymp x^{2+8\varepsilon}$. Main term
$M=a(\log a-1-\gamma+L'/L(1,\chi_d)-\langle\log w\rangle)$: Stirling, the Chowla–Selberg period
$\log\Omega_E=\gamma+\log(2\pi/\mathrm{rd}_E)-L'/L(1,\chi_d)$ (R (II.54)) and the mass/dimension count
(R (II.57)) produce exactly the same linear term as the prime sum (R (II.59)); "that the two sides produce
the same linear term is the reason the method can work at all".

Step 6 (balance): $x/m$ (errors made once at the ends of the chain of $m$ theta lifts) against $m$
(errors accumulated per step) balance at $m\approx\sqrt x$: the exponent $1/2$. A cost $m^2$ would give
$2/3$.

Step 7 (from the table to $G$, proved in R Part II §5): averaging over translates $u$ removes the column;
the distinguished part is $\frac{\delta b}2 R_{q,d}(x)$ with
$R_{q,d}=G+G_{\chi_q}-G_{\chi_d}-G_{\chi_q\chi_d}$, $G_\chi(x)=\sum_{r\le x}\Lambda(r)\chi(r)(x/r-1)+x\,L'/L(1,\chi)$.
Cell constants $C_i$ with $\sum_i C_i=-1-\gamma+L'/L(1,\chi_d)$, each a finite character expansion
(R (II.27)) with $-L'/L(1,\chi)$ per non-trivial character and $-1-\gamma$ for the trivial one.

Estimate B (R Thm III.1.1, proved from Landau–Page, Thorner–Zaman 2021, Montgomery's density theorem and
Landau's $L'/L$ bound): for large $Y$ there are primes $q\equiv3\ (8)$, $d\equiv7\ (16)$, $q\mid d+1$,
every odd $p\le Y^{\varepsilon/5}$ dividing $d+1$, $\log q\asymp Y^{\varepsilon/5}$,
$\log d\asymp Y^{\varepsilon/5}\log^2Y$, with $|G_\chi(y)|\le y^{1/2+\varepsilon/2}$ and
$|L'/L(1,\chi)|\le4\log y$ on $[Y,Y^A]$ for the three twists, and real twists zero-free in
$\Re s>1-1/400$ up to height $8M\exp(Y^{\varepsilon/5})\exp(Y^{\varepsilon/5}\log^2 Y)^j$. Mechanism: random
$q$, then random $d$; the tail beyond $Z=Y^{400A}$ by the zero-free box (bad characters $\le CQ^{1/4}$); the
short sum by a mean square over the moduli ("for most pairs such a sum is as small as a random sum,
about $\sqrt x$"). Not circular because $\log q$ is a power of $x$.

Estimate C (R Thm III.2.1, from zero-free region, zero count, truncated explicit formula):
$|G_\chi(y)|\le y\exp(-c'x^{\varepsilon/8})$ for $y\ge\frac13\exp(x^{\varepsilon/3})$ and all $4n$
characters of the table.

Dirichlet case (R §I.10, S §2): $G_\psi=G+(3o+1)^{-1}\sum_{j=1}^{o-1}\Re G_{\psi_j}$, coefficients
$4o/(3o+1)$ or $3o/(3o+1)$, all positive; the weight comes from densities $4/(3o+1)$, $3/(3o+1)$ of $T$ on
the cosets of $A_0$ (S (E3)).

## 2. What is proved, quoted or assumed

R Part III reduces (M) at one scale to hypotheses (H0)–(H11) and RH to these plus (H12) (supply on windows).
Sixteen table rows: none proved outright; nine from named Lean statements ((H0), (H1), (H6)(i)–(iii),
(H8), (H10), (H11)); (H7) quoted; (H2), (H3), (H5), (H9), (H12) assumed; (H4) mixed. Behind them, taken
from the Lean: integrality of the theta kernels in the coordinates of the height-two logarithm
(hypothesis (B)); eleven inputs of the size bound (inner-product formula, covolumes, local indices);
trace-formula moments; the Galois-cohomology bound (Theorem G)
$\sum_\ell\log\ell\sum_{1\le a<x^{400}}h_{\ell,a}\le\sqrt b$ over the field $E$, whose Lean proof uses
Ferrero–Washington and modularity lifting; and the construction of the maps. Census: 195 statements the
Lean takes as published results (R §III.13), 15,000–25,000 intermediate statements unread (S §11).

S §11 names the main conceptual gap: the loss condition (S3) $S_u-\Theta_u\le\mathrm{Lo}$, where
$\Theta_u$ is twice the sum over inert primes of $\log p$ times the net local gain of the lattices of the
theta lifts: why these gains dominate the prime contributions is not understood in classical terms.
S also lists unexplained constants: $\varepsilon<1/52$, window ratio $3/2$, exponents 400/401/377,
thresholds 1800, 100, 44, $o^{64}\le 2^e$.

## 3. Numbers reproduced here

`zeta_paper_check.py` (primes to $2\cdot10^6$, mpmath for $L'/L(1,\chi)$ via digamma and the first
generalized Stieltjes constant): $G(10^4)=1.749$, $G(10^5)=3.671$, $G(10^6)=11.040$,
$G(2\cdot10^6)=-12.268$ (R §I.1); for the table $q=11$, $d=1319$, $N=16$, $x=1000$, $b=10$, $a=10^4$:
$c_{\chi_{11}}=-0.084218$, $c_{\chi_{1319}}=-1.520227887516$, $M=84463.3942$,
$P_{[1]}=84701.0317$, $P_{[3]}=84163.1372$, $P_{[5]}=84286.6628$, $P_{[7]}=84692.5272$, excesses
$237.6375$, $-300.2570$, $-176.7314$, $229.1329$, mean $-2.5545$ (R (II.17), (II.26)). All agree with R
to the last printed digit.

## 4. Links to our study

- The constant $\log 2\pi$ of R (I.4) and the $-\ln 2\pi$ of our variance law $D(\delta)$ (fact 2050) are
  the same explicit-formula constant; $G$ is the ramp-smoothed $\psi$, our increments are box-smoothed.
- R's cell constants $C_i$ (II.27) are the $\Lambda$-weighted analogue of our class constants
  $K(q,r)$ of round 195: a per-class constant equal to a character combination of $-L'/L(1,\chi)$
  with $-1-\gamma$ for the trivial character. Our round 195 gives the Hardy–Littlewood-weighted version
  in closed form (Hurwitz constants $I_\theta$, $\Lambda$-identity).
- Estimate B's mechanism (a short twisted prime sum behaves like a random sum of size $\sqrt x$ for most
  moduli far larger than $x$) is a measurable statement at small scales and is the moduli-averaged cousin
  of round 198 (covariance per character at fixed modulus).
- The arithmetic heart (theta lifts, slopes, Galois cohomology) is outside our toolkit.
