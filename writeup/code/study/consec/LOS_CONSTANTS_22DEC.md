# Lemke Oliver–Soundararajan's second-order constant from the Lambert/Hurwitz constants, and the next order on the primes (round 200, 22 Dec 2026)

Registration: [round200.txt](../../../data/study/preregister/round200.txt) (committed before any computation on the primes). Code: [r200_lib.py](../r200_lib.py) (the two expressions of the constant, LOS's closed form, the finite-$x$ models), [r200_pred.py](../r200_pred.py) (frozen predictions, [r200_pred.json](../r200_pred.json)), [r200.py](../r200.py) (segmented sieve to $10^{10}$, [r200_counts.json](../r200_counts.json)), [r200_rules.py](../r200_rules.py) (the registered rules, [r200_rules.json](../r200_rules.json)), [r200_expand.py](../r200_expand.py) (the closed density-level formula and its expansion, [r200_expand.json](../r200_expand.json)), [r200_post.py](../r200_post.py) (post-registration comparisons, [r200_post.json](../r200_post.json)), independent check [r200_check.py](../r200_check.py) ([r200_check.json](../r200_check.json)).

Status: **(1) proved relative to the round-195 theorem:** LOS's Proposition constant is $S_0^c(q,v) = \frac{\varphi(q)}{q}K^{(q)}(q,v) - B_q(v)$ with $K^{(q)}$ the parity piece of our Lambert constant divided by $\kappa_q$; through LOS's heuristic chain this gives their $c_2(q;(a,b))$, odd part included, and the two closed forms agree to $1.1\cdot10^{-14}$ on all 92 pairs of $q = 3, 4, 5, 7, 8, 10$. **(2) computed:** the density-level expansion of the pair-truncated heuristic has a closed form; its $\ln\ln x/\ln^2 x$ coefficient is $c_3 = qB_q(b-a) - \frac{q}{\varphi(q)}\varepsilon_q(a,b) - \frac q2[a=b]$ (derived, checked to $10^{-8}$), the $1/\ln^2 x$ coefficient is tabulated; the $(\ln\ln x)^2/\ln^2 x$ coefficient is not fixed by two-point sums. **(3) on the primes to $10^{10}$:** R2 (the odd part) passed for $q = 5, 10$; R1 passed only for $q = 3$ (LOS's two-term formula is off by $3$–$7\%$ on the diagonal pairs for $q = 5, 8, 10$, $25$–$30$ standard errors); R3 failed as registered (the pair truncation evaluated exactly leaves $0.2$–$3.6\%$); R4 passed except for $q = 8$. **After registration:** the same pair truncation formulated with the primes 2 and 3 inside the modulus ($Q = 6, 12, 24, 30$) brings the misfit to $1.2\cdot10^{-4}$ ($q = 3$), $1.6\cdot10^{-3}$ ($q = 4$), $3.5\cdot10^{-3}$ ($q = 5, 10$), $6\cdot10^{-3}$ ($q = 8$), and reproduces the six antisymmetric differences of $q = 5$ within $0.8$–$1.8$ SE.

## 1. What was tested

Round 195 ([LAMBERT_22DEC.md](LAMBERT_22DEC.md) section 5, FACTS 2068, 2070) proved $\sum_{n\equiv r\,(q)}S(n)e^{-n/\lambda} = \lambda c(q,r) + K(q,r) + o(1)$ with $K$ built from Hurwitz constants $I_\theta$ and $L(1,\chi)$-sums, and found that the even part of $K$ is the $\Lambda$-term of LOS's symmetric constant, while the odd parts differed (ours unconditioned, theirs conditioned on no prime in between; 13 % apart on the $q = 5$ bias). The question: does the conditioning, added in LOS's own form, turn our constants into their $c_2$ exactly, odd part included; what is the next order of the same heuristic; and how do both fare on the primes.

LOS's heuristic ([arXiv 1603.03720](https://arxiv.org/abs/1603.03720), section 2), in their notation: for $n\equiv a$, $n$ and $n+h$ prime, $h\equiv b-a$,

$$\pi(x;q,(a,b)) \approx \frac1q\int_2^x \sum_{h\equiv b-a}\ \sum_{\mathcal A\subset\{0,h\}}\ \sum_{\mathcal T\subset(0,h),\ (t+a,q)=1}(-1)^{|\mathcal T|}\,\mathfrak S_{q,0}(\mathcal A\cup\mathcal T)\Bigl(\frac{q}{\varphi(q)\ln y}\Bigr)^{2+|\mathcal T|}\alpha(y)^{n_h-|\mathcal T|}\,dy,$$

$\alpha = 1 - q/(\varphi(q)\ln y)$, $n_h = \#\{0<t<h:(t+a,q)=1\} = \varphi(q)h/q + \varepsilon_q(a,b)$, $\mathfrak S_q$ the singular series with the primes of $q$ removed, $\mathfrak S_{q,0}$ its connected part, truncated at $|\mathcal A|+|\mathcal T|\le2$. Their Proposition evaluates $S_0(q,v;H) = \sum_{h\equiv v}\mathfrak S_{q,0}(\{0,h\})e^{-h/H} = -\frac{\varphi(q)}{2q}\ln H\,[v\equiv0] + S_0^c(q,v) + o(1)$, and $c_2$ is a linear combination of the $S_0^c(q,v)$ (their (2.20)).

## 2. Derivation

**2.1 The conditioned weight (proved).** $\mathfrak S_q(\{0,h\}) = \prod_{p\nmid q}(1-\nu_p(h)/p)(1-1/p)^{-2}$ equals $\frac{\varphi(q)}{q}S^{(q)}(h)$, where $S^{(q)}(h) = S(h)\prod_{p\mid q,\,p>2,\,p\nmid h}\frac{p-1}{p-2}$ is the singular series with the local factors of the primes of $q$ removed (for odd $q$ the factor $2$ at $p = 2$ stays and $S^{(q)}$ vanishes on odd $h$; for even $q$ it is removed). In the Lambert series $S(h) = 2C_2\sum_{e\mid h}g(e)$ this means: keep only the $e$ coprime to the odd part of $q$, i.e. the term $G = 1$ ($q$ odd) or $G = 2$ ($q$ even) of the round-195 theorem, and divide by $\kappa_q = \prod_{p\mid q,p>2}\frac{p-2}{p-1}$. Hence, with $K^{(q)}(q,r)$ that single term of $K$ divided by $\kappa_q$ (code `K_restricted`),

$$\sum_{h\equiv r\,(q)}S^{(q)}(h)e^{-h/\lambda} = \frac{\lambda}{\varphi(q)} + K^{(q)}(q,r) + o(1)\qquad\text{for every } r \text{ of the right parity},$$

the main term being the same for every class (the $q$-structure is gone), as it must be: LOS's leading term is $\mathrm{li}(x)/\varphi(q)^2$ for every pair.

**2.2 The identity $S_0^c = \frac{\varphi(q)}{q}K^{(q)} - B_q$ (proved relative to the theorem).** $S_0(q,v;H) = \frac{\varphi(q)}{q}\sum_{h\equiv v}S^{(q)}(h)e^{-h/H} - \sum_{h\equiv v}e^{-h/H}$ and $\sum_{h\equiv v,\,h>0}e^{-h/H} = H/q + B_q(v) + O(1/H)$ with $B_q(v) = \tfrac12 - v'/q$, $v'\in[1,q]$. So $S_0^c(q,v) = \frac{\varphi(q)}{q}K^{(q)}(q,v) - B_q(v)$ (for $v = 0$ after removing $-\frac{\varphi(q)}{2q}\ln H$ from both sides). Piece by piece:

- *Even part.* For $\gcd(v,q) = d$ the $\theta_u$ of the theorem run over the units of $q/d$ divided by $q/d$, each $\varphi(q)/\varphi(q/d)$ times, so $\sum_u I_{\theta_u}$ is Gauss's product, $\prod_{(w,m)=1}\Gamma(w/m) = (2\pi)^{\varphi(m)/2}e^{-\Lambda(m)/2}$, and the even part of $\frac{\varphi(q)}{q}K^{(q)}$ is $-\frac{\varphi(q)}{2q}\frac{\Lambda(q/d)}{\varphi(q/d)}$: LOS's first term. For $v = 0$ the same computation gives $\frac{\varphi(q)}{2q}\bigl(\ln\frac{q}{2\pi} - \sum_{p\mid q}\frac{\ln p}{p-1}\bigr) + \tfrac12$, their $S_0^c(q,0)$ (the $+\tfrac12 = -B_q(0)$).
- *Odd part.* The term $(\tfrac12-\theta_u)C_{G,u}$ of the theorem, summed over the units $u$ with $C_{G,u} = \frac{1}{\varphi(q')}[C_q + \sum_{\chi\ne\chi_0}\bar\chi(u)\chi(2)^{[G=1]}B_\chi]$, gives $\frac{1}{\varphi(q')}\sum_\chi\chi(2)^{[G=1]}B_\chi\sum_u\bar\chi(u)(\tfrac12-\theta_u)$. With $w = (v/d)u^{-1}$ this inner sum is $\bar\chi(v/d)\sum_w\chi(w)(\tfrac12 - w/m) = \bar\chi(v/d)L(0,\chi)$ for the characters $\chi$ induced from $m = q/d$ (times $\varphi(q)/\varphi(m)$; the others sum to zero over the fibres), where $L(0,\chi) = -\frac1m\sum_{w=1}^m\chi(w)w$ is the value for a non-principal character mod $m$. And the weight: $\frac{\varphi(q)}{q\kappa_q}\chi(2)B_\chi = \frac{\varphi(q)}{q\kappa_q}2C_2L(1,\chi)(1-\tfrac{\chi(2)}2)\chi(2)\prod_{p\nmid2q}f_\chi(p)$ with $f_\chi(p) = (1+\frac{\chi(p)}{p-2})(1-\frac{\chi(p)}{p}) = 1 + \frac{2\chi(p)-\chi(p)^2}{p(p-2)}$, while LOS's $A_{q,\chi} = \prod_{p\mid q}(1-\frac{\chi(p)}p)\prod_{p\nmid q}\bigl(1-\frac{(1-\chi(p))^2}{(p-1)^2}\bigr)$ and $1 - \frac{(1-\chi)^2}{(p-1)^2} = \bigl(1-\frac1{(p-1)^2}\bigr)f_\chi(p)$; since $\frac{\varphi(q)}{q\kappa_q} = \prod_{p\mid q,p>2}\bigl(1-\frac{1}{(p-1)^2}\bigr)^{-1}$ and $2C_2(1-\tfrac{\chi(2)}2)\chi(2) = C_2(2\chi(2)-\chi(2)^2) = C_2\bigl(1-(1-\chi(2))^2\bigr)$, the two agree factor by factor, and the $\prod_{p\mid q}(1-\chi(p)/p)$ of $A_{q,\chi}$ is the imprimitivity factor of $L(1,\chi)$ for $\chi$ mod $q/d$ seen mod $q$. So the odd part of $S_0^c(q,v)$ is $\frac{1}{\varphi(q/d)}\sum_{\chi\ne\chi_0\ (q/d)}\bar\chi(v/d)L(0,\chi)L(1,\chi)A_{q,\chi}$: LOS's last term. The $L(0,\chi)$ is our $\tfrac12-\theta$ summed over the orbit, the $L(1,\chi)A_{q,\chi}$ is our $B_\chi$.

Numerically ([r200_lib.py](../r200_lib.py), mpmath at 30 digits, Euler products accelerated by $L(2,\cdot),L(3,\cdot)$ of $\chi$ and $\chi^2$ so that the tail is $O(p^{-4})$, primes to $2\cdot10^5$): $\max|S_0^{c,\mathrm{ours}} - S_0^{c,\mathrm{LOS}}| = 1.1\cdot10^{-14}$ over the even-gap classes of $q = 3,4,5,7,8,10$ ($4.9\cdot10^{-32}$ for $q = 8$, where no $L$-value enters). The odd classes $v$ of even $q$ differ (ours is $0$ there, LOS's sum over odd $h$ is not), but they never enter $c_2$.

**2.3 $c_2$ (heuristic: LOS's steps).** Inserting the Proposition into their (2.9)–(2.19) is a sequence of identities on geometric sums plus three heuristic steps: the uniform Hardy–Littlewood conjecture for sets of 2, 3, 4 elements with a congruence condition; the replacement of $\ln(n+t)$ by $\ln y$; and the discarding of $|\mathcal A|+|\mathcal T|\ge3$, justified by Montgomery–Soundararajan's moments. We re-derived (2.20) from the integral (the density-level constant equals $c_2$ because $\int_2^x dy/\ln^2y = \mathrm{li}(x)/\ln x\,(1+O(1/\ln x))$) and the $\ln H$ bookkeeping that gives $c_1 = \tfrac12 - \frac{\varphi(q)}2[a=b]$. Then $c_2$ from (2.20) with our $S_0^c$ agrees with LOS's closed form (2.23) for all 92 pairs to $1.1\cdot10^{-14}$, and the $q = 8$ values are their quoted $(5\ln2-3\ln\pi)/2$, $(\ln\pi-\ln2)/2$, $(\ln\pi-3\ln2)/2$ to $10^{-16}$. The constants used in the test ($q = 3, 4, 5, 8, 10$) are in [r200_pred.json](../r200_pred.json); for $q = 5$: $c_2(5;(1,1)) = -0.34266$, $(1,2)$: $1.76060$, $(1,3)$: $2.28204$, $(1,4)$: $-3.69999$, $(2,1)$: $-1.53216$, $(2,3)$: $-0.40722$, $(3,1)$: $-2.05360$, $(4,1)$: $3.92843$.

Why the $q = 3$ odd parts cancel: for a prime $q$ and $a\ne b$, $c_2 = \tfrac12\ln\frac{2\pi}q + \frac{q}{\varphi(q)}\sum_{\chi\ne\chi_0}C_{q,\chi}\bigl(\bar\chi(b-a) + \frac{\bar\chi(b)-\bar\chi(a)}{\varphi(q)}\bigr)$; for $q = 3$, $(a,b) = (1,2)$: $\bar\chi(1) + \frac{\bar\chi(2)-\bar\chi(1)}2 = 1 - 1 = 0$. The first term is our unconditioned odd part $O_r(q)$ (the $\chi(b-a)$ term of $S_0^c(q,b-a)$); the second is the conditioning ($\mathcal D_1$: the sums over $v$ with $(v+a,q) = 1$ and $(v-b,q) = 1$). For $q = 3$ they cancel exactly, as the alternation of the residues demands; for $q = 5$ they do not.

**2.4 The next order (computed from the closed form).** Let $F_{ab}(L) := \varphi(q)^2L\cdot\frac1q\sum_h(\text{density})$, so $\pi(x;q,(a,b)) = \varphi(q)^{-2}\int F_{ab}(\ln y)\,dy/\ln y$ and $F\to1$. Every sum over $h$ and over the interior positions in the pair truncation is a geometric sum or an $S_0(q,v;H)$, and the result is exact in $L$ (checked against the direct evaluation of the truncation to $10^{-15}$ at $L = 30, 60, 120$):

$$F = \frac qL\,\alpha^{\varepsilon}\Bigl[G(b-a) + S_0(b-a) + z\sum_v\bigl([(v+a,q)=1]+[(v-b,q)=1]\bigr)G(b-a-v)S_0(v) + z^2\sum_vS_0(v)\!\!\sum_{\substack{c:\ (c+a,q)=1\\ (c+v+a,q)=1}}\!\!G(c)\,G(b-a-c-v)\Bigr],$$

$G(w) = \sum_{k>0,\,k\equiv w}e^{-k/H} = \frac{e^{-w'/H}}{1-e^{-q/H}}$, $S_0(v) = S_0(q,v;H)$, $\eta = q/(\varphi(q)L)$, $\alpha = 1-\eta$, $z = -\eta/\alpha$, $H = -q/(\varphi(q)\ln\alpha) = L(1-\eta/2-\eta^2/12+\ldots)$, $\varepsilon = \varepsilon_q(a,b)$. Replacing $S_0(q,v;H)$ by $-\frac{\varphi(q)}{2q}\ln H\,[v=0] + S_0^c(q,v)$ and expanding (mpmath, 40 digits, $L$ from $10^5$ to $10^9$, fit of the terms $\ell/L^2, 1/L^2, \ldots, 1/L^4$, $\ell = \ln L$):

$$F = 1 + c_1\frac{\ell}{L} + c_2\frac1L + \frac{c_3\,\ell + c_4}{L^2} + O\Bigl(\frac{\ell^2}{L^3}\Bigr),\qquad c_3 = qB_q(b-a) - \frac{q}{\varphi(q)}\varepsilon_q(a,b) - \frac q2[a=b].$$

The fit returns $c_1$ and $c_2$ as LOS's values (a check of the chain) and $c_3$ to $10^{-8}$ in the form above for all 48 pairs of $q = 3,4,6,8,10$. Derivation of $c_3$: the only $\ell$ comes from $-\frac{\varphi(q)}{2q}\ln H$ in $S_0(q,0;H)$, which enters with the weight $[a=b] + 2zG(b-a) + z^2\sum_{c:(c+a,q)=1}G(c)G(b-a-c)$; to first order in $\eta$, $2zG = -\frac2{\varphi}(1+\frac\eta2) - 2\eta B_q(b-a)$ and $z^2\sum_c GG = \frac1\varphi(1+\eta) + \frac\eta\varphi\sum_{u}\bigl(B_q(u-a)+B_q(b-u)\bigr)$ ($u$ over the units), so with the prefactor $\frac qL\alpha^\varepsilon = \frac qL(1-\varepsilon\eta)$ and $\eta = q/(\varphi L)$,

$$c_3 = -\frac q2\Bigl[X_{ab} - \varepsilon_q(a,b)\bigl([a=b]-\tfrac1{\varphi(q)}\bigr)\Bigr],\qquad X_{ab} = -2B_q(b-a) + \frac1{\varphi(q)}\sum_{u\in(\mathbb Z/q)^{\ast}}\bigl(B_q(u-a)+B_q(b-u)\bigr),$$

which equals the short form above on every pair tested (both coded, `c3_formula`, `c3_short`). In words: $c_3 = q\,B_q(b-a) - h_{\min}$-type counting of the units skipped between $a$ and $b$: for $q = 10$, $c_3 = 5, 2.5, 0$ when $0, 1, 2$ units lie strictly between $a$ and $b$ in the minimal lift, and $-7.5$ on the diagonal. The $1/L^2$ coefficient $c_4$ involves $S_0^c$, $B_q$ and the second Bernoulli sums $\frac q2B_2(v'/q)$ of the geometric series; its values ([r200_expand.json](../r200_expand.json), density level): $q = 3$: $\pm0.67208$ (diagonal $+$); $q = 4$: $\pm2.59683$; $q = 8$: $8.56309$ (diagonal), $-11.07996$ ($b-a=2$), $-3.36942$ ($4$), $5.88629$ ($6$); $q = 10$: $17.73549$ ($(1,1),(9,9)$), $15.13595$ ($(3,3),(7,7)$), $-6.04420$ ($(1,3),(7,9)$), $3.22144$ ($(1,7),(3,9)$), $-14.91273$ ($(1,9)$), $-3.86463$ ($(3,1),(9,7)$), $-14.49275$ ($(3,7)$), $-13.24239$ ($(7,1),(9,3)$), $4.15064$ ($(7,3)$), $-0.62847$ ($(9,1)$). In LOS's form $\pi = \frac{\mathrm{li}(x)}{\varphi(q)^2}\bigl(1 + c_1\frac{\ell}{L} + \frac{c_2}{L} + \frac{c_3'\ell + c_4'}{L^2}\bigr)$ with $L = \ln x$: $c_3' = c_3 + c_1$, $c_4' = c_4 + c_2 - c_1$ (from $\int\ell^jL^{-k}dy = x\ell^jL^{-k}(1 + k/L) - jx\ell^{j-1}L^{-k-1} + \ldots$ and $\mathrm{li}(x) = \frac xL(1+\frac1L+\frac2{L^2}+\ldots)$).

Two caveats, both stated before the test. (a) The $(\ln\ln x)^2/\ln^2x$ order is not in the pair truncation: LOS's own size estimate for the discarded terms is $(\ln\ln x)^2/\ln^2x$ relative, from three- and four-point singular-series sums ($\mathfrak S_{q,0}$ of 3-sets is conjectured of size $h(\ln h)^2$, Kuperberg [arXiv 2109.03767](https://arxiv.org/abs/2109.03767); the 4-set sum is Montgomery–Soundararajan's $3(-h\ln h + Ah)^2$). So $c_3, c_4$ are the two-point part of the next order, no more. (b) The remainder $S_0(q,v;H) - S_0^c(q,v)$ is not $r/H$: $H\cdot(\ldots)$ at $H = 10^3, 2\cdot10^3, 4\cdot10^3$ is $-0.46, -0.20, +0.26$ for $q = 3, v = 1$ and wanders similarly for the other classes (LOS: an oscillating $H^{-3/4}$ from the zeros of $L(2s+2,\chi^2)$ under GRH, with a natural boundary at $\Re s = -1$); at $H\approx23$ it is a few $10^{-3}$ in $S_0$, i.e. a few $10^{-4}$ in the fractions, below the effects measured here. Because of (a), (b) and the size of $1/\ln x$ at $10^{10}$ ($\ln x = 23$), the test used the exact finite-$x$ evaluation (model ii), not the series: the four-term series is worse than the two-term one for several $q = 10$ pairs at $10^{10}$ ([r200_post.json](../r200_post.json)).

## 3. Estimator (as registered)

Consecutive prime pairs $(p_n, p_{n+1})$ with $10^6 < p_n \le x$, residues mod $q$, counts $N_{ab}(x)$ at $x_k = 10^{6+k/8}$, $k\le32$; $f_{ab} = N_{ab}/N_a$. Models give $P_{ab}(x) - P_{ab}(10^6)$ and fractions $p_{ab} = P_{ab}/\sum_bP_{ab}$; $d = f/p - 1$. SE: Pearson residuals of the 13 octave increments under (i), dispersion $\hat\phi = \mathrm{mean}_j(e_j - e_{j-1})^2/2$ floored at 1, $\mathrm{SE}(f) = \sqrt{\hat\phi f(1-f)/N_a}$. Models: (i) LOS two-term li-form; (i0) the same without $c_2$; (ii) the pair truncation evaluated exactly (section 2.4, $h\le2500$, Simpson in $\ln y$ with step $0.005$); (ii′) reported only, interior pair term exponentiated; (iii) the unconditioned law $\int Z_{b-a}(q;\ln y)\,dy/\ln^2y$ of round 195 as control. $\varepsilon(10^{10}) = (\ln\ln x)^2/\ln^2x = 0.0186$. Sieve: 455,052,511 primes to $10^{10}$ in 69 s (segments of $10^8$ odd numbers); the pair counts agree with `sympy.primerange` to the last digit on all 17 grid points $\le10^8$ (after one fix, section 7).

## 4. Results at $x = 10^{10}$

Columns: measured fraction $\pm$ SE, the three registered predictions, relative residuals; last column after registration (section 7).


**$q = 3$** (R1 True, R2 True, R3 False, R4 True)

| pair | $N$ | $f \pm$ SE | (i) LOS | (ii) exact | (iii) control | $d^{(i)}$ | $d^{(ii)}$ | $d^{(iii)}$ | (ii) mod 6: $d$ |
|---|---|---|---|---|---|---|---|---|---|
| (1,1) | 102360362 | 0.449968 $\pm$ 0.000270 | 0.457921 | 0.452316 | 0.630465 | -0.0174 | -0.0052 | -0.2863 | +0.00009 |
| (1,2) | 125123530 | 0.550032 $\pm$ 0.000249 | 0.542079 | 0.547684 | 0.369535 | +0.0147 | +0.0043 | +0.4884 | -0.00007 |
| (2,1) | 125123529 | 0.550017 $\pm$ 0.000249 | 0.542079 | 0.547684 | 0.385193 | +0.0146 | +0.0043 | +0.4279 | -0.00010 |
| (2,2) | 102366592 | 0.449983 $\pm$ 0.000270 | 0.457921 | 0.452316 | 0.614807 | -0.0173 | -0.0052 | -0.2681 | +0.00012 |

Sum of squared relative residuals: (i) 1.03e-03, (i0) 4.14e-03, (ii) 9.01e-05, (ii′) 6.95e-05, (iii) 5.76e-01; max $|z|$: (i) 31.9, (ii) 9.4, (iii) 724.3.

**$q = 4$** (R1 False, R2 True, R3 False, R4 n/a)

| pair | $N$ | $f \pm$ SE | (i) LOS | (ii) exact | (iii) control | $d^{(i)}$ | $d^{(ii)}$ | $d^{(iii)}$ | (ii) mod 12: $d$ |
|---|---|---|---|---|---|---|---|---|---|
| (1,1) | 103144332 | 0.453413 $\pm$ 0.000254 | 0.461045 | 0.455889 | 0.456086 | -0.0166 | -0.0054 | -0.0059 | -0.00164 |
| (1,3) | 124339768 | 0.546587 $\pm$ 0.000236 | 0.538955 | 0.544111 | 0.543914 | +0.0142 | +0.0045 | +0.0049 | +0.00136 |
| (3,1) | 124339768 | 0.546573 $\pm$ 0.000236 | 0.538955 | 0.544111 | 0.543914 | +0.0141 | +0.0045 | +0.0049 | +0.00134 |
| (3,3) | 103150145 | 0.453427 $\pm$ 0.000254 | 0.461045 | 0.455889 | 0.456086 | -0.0165 | -0.0054 | -0.0058 | -0.00161 |

Sum of squared relative residuals: (i) 9.47e-04, (i0) 2.55e-03, (ii) 9.98e-05, (ii′) 1.31e-04, (iii) 1.16e-04; max $|z|$: (i) 32.3, (ii) 10.5, (iii) 11.3.

**$q = 5$** (R1 False, R2 True, R3 False, R4 True)

| pair | $N$ | $f \pm$ SE | (i) LOS | (ii) exact | (iii) control | $d^{(i)}$ | $d^{(ii)}$ | $d^{(iii)}$ | (ii) mod 30: $d$ |
|---|---|---|---|---|---|---|---|---|---|
| (1,1) | 21420665 | 0.188327 $\pm$ 0.000288 | 0.195200 | 0.191596 | 0.233490 | -0.0352 | -0.0171 | -0.1934 | +0.00344 |
| (1,2) | 33686345 | 0.296165 $\pm$ 0.000379 | 0.286140 | 0.291297 | 0.265939 | +0.0350 | +0.0167 | +0.1137 | +0.00034 |
| (1,3) | 33473594 | 0.294294 $\pm$ 0.000103 | 0.291801 | 0.291364 | 0.284581 | +0.0085 | +0.0101 | +0.0341 | -0.00113 |
| (1,4) | 25161298 | 0.221214 $\pm$ 0.000205 | 0.226859 | 0.225744 | 0.215991 | -0.0249 | -0.0201 | +0.0242 | -0.00186 |
| (2,1) | 28954343 | 0.254556 $\pm$ 0.000159 | 0.250393 | 0.252328 | 0.235475 | +0.0166 | +0.0088 | +0.0810 | -0.00127 |
| (2,2) | 20728211 | 0.182235 $\pm$ 0.000509 | 0.195200 | 0.189067 | 0.227687 | -0.0664 | -0.0361 | -0.1996 | +0.00209 |
| (2,3) | 30583839 | 0.268882 $\pm$ 0.000249 | 0.262606 | 0.267242 | 0.259330 | +0.0239 | +0.0061 | +0.0368 | +0.00091 |
| (2,4) | 33478025 | 0.294327 $\pm$ 0.000104 | 0.291801 | 0.291364 | 0.277508 | +0.0087 | +0.0102 | +0.0606 | -0.00102 |
| (3,1) | 27513284 | 0.241884 $\pm$ 0.000107 | 0.244732 | 0.242928 | 0.225720 | -0.0116 | -0.0043 | +0.0716 | -0.00197 |
| (3,2) | 31812241 | 0.279678 $\pm$ 0.000227 | 0.273927 | 0.276708 | 0.252354 | +0.0210 | +0.0107 | +0.1083 | -0.00015 |
| (3,3) | 20739114 | 0.182328 $\pm$ 0.000507 | 0.195200 | 0.189067 | 0.244007 | -0.0659 | -0.0356 | -0.2528 | +0.00260 |
| (3,4) | 33681321 | 0.296110 $\pm$ 0.000377 | 0.286140 | 0.291297 | 0.277918 | +0.0348 | +0.0165 | +0.0655 | +0.00016 |
| (4,1) | 35853610 | 0.315219 $\pm$ 0.000225 | 0.309674 | 0.313148 | 0.291717 | +0.0179 | +0.0066 | +0.0806 | +0.00045 |
| (4,2) | 27517621 | 0.241931 $\pm$ 0.000107 | 0.244732 | 0.242928 | 0.221407 | -0.0114 | -0.0041 | +0.0927 | -0.00178 |
| (4,3) | 28949412 | 0.254519 $\pm$ 0.000157 | 0.250393 | 0.252328 | 0.247532 | +0.0165 | +0.0087 | +0.0282 | -0.00141 |
| (4,4) | 21421090 | 0.188331 $\pm$ 0.000286 | 0.195200 | 0.191596 | 0.239344 | -0.0352 | -0.0170 | -0.2131 | +0.00346 |

Sum of squared relative residuals: (i) 1.66e-02, (i0) 1.51e-01, (ii) 4.70e-03, (ii′) 4.98e-03, (iii) 2.50e-01; max $|z|$: (i) 27.5, (ii) 28.5, (iii) 191.2.

**$q = 8$** (R1 False, R2 True, R3 False, R4 False)

| pair | $N$ | $f \pm$ SE | (i) LOS | (ii) exact | (iii) control | $d^{(i)}$ | $d^{(ii)}$ | $d^{(iii)}$ | (ii) mod 24: $d$ |
|---|---|---|---|---|---|---|---|---|---|
| (1,1) | 21694572 | 0.190740 $\pm$ 0.000330 | 0.199092 | 0.191627 | 0.193780 | -0.0420 | -0.0046 | -0.0157 | +0.00428 |
| (1,3) | 31006061 | 0.272607 $\pm$ 0.000113 | 0.269478 | 0.271801 | 0.272704 | +0.0116 | +0.0030 | -0.0004 | +0.00036 |
| (1,5) | 29876947 | 0.262679 $\pm$ 0.000041 | 0.261953 | 0.264262 | 0.262306 | +0.0028 | -0.0060 | +0.0014 | -0.00587 |
| (1,7) | 31161627 | 0.273974 $\pm$ 0.000192 | 0.269478 | 0.272310 | 0.271210 | +0.0167 | +0.0061 | +0.0102 | +0.00234 |
| (3,1) | 31162458 | 0.273972 $\pm$ 0.000189 | 0.269478 | 0.272310 | 0.271210 | +0.0167 | +0.0061 | +0.0102 | +0.00233 |
| (3,3) | 21691586 | 0.190706 $\pm$ 0.000338 | 0.199092 | 0.191627 | 0.193780 | -0.0421 | -0.0048 | -0.0159 | +0.00411 |
| (3,5) | 31013114 | 0.272659 $\pm$ 0.000124 | 0.269478 | 0.271801 | 0.272704 | +0.0118 | +0.0032 | -0.0002 | +0.00055 |
| (3,7) | 29876216 | 0.262663 $\pm$ 0.000041 | 0.261953 | 0.264262 | 0.262306 | +0.0027 | -0.0060 | +0.0014 | -0.00593 |
| (5,1) | 29874389 | 0.262644 $\pm$ 0.000041 | 0.261953 | 0.264262 | 0.262306 | +0.0026 | -0.0061 | +0.0013 | -0.00601 |
| (5,3) | 31163131 | 0.273974 $\pm$ 0.000190 | 0.269478 | 0.272310 | 0.271210 | +0.0167 | +0.0061 | +0.0102 | +0.00234 |
| (5,5) | 21698424 | 0.190764 $\pm$ 0.000334 | 0.199092 | 0.191627 | 0.193780 | -0.0418 | -0.0045 | -0.0156 | +0.00441 |
| (5,7) | 31008949 | 0.272618 $\pm$ 0.000114 | 0.269478 | 0.271801 | 0.272704 | +0.0117 | +0.0030 | -0.0003 | +0.00040 |
| (7,1) | 31007788 | 0.272604 $\pm$ 0.000111 | 0.269478 | 0.271801 | 0.272704 | +0.0116 | +0.0030 | -0.0004 | +0.00035 |
| (7,3) | 29882596 | 0.262712 $\pm$ 0.000042 | 0.261953 | 0.264262 | 0.262306 | +0.0029 | -0.0059 | +0.0015 | -0.00575 |
| (7,5) | 31156408 | 0.273911 $\pm$ 0.000182 | 0.269478 | 0.272310 | 0.271210 | +0.0165 | +0.0059 | +0.0100 | +0.00211 |
| (7,7) | 21699747 | 0.190773 $\pm$ 0.000327 | 0.199092 | 0.191627 | 0.193780 | -0.0418 | -0.0045 | -0.0155 | +0.00446 |

Sum of squared relative residuals: (i) 8.71e-03, (i0) 1.23e-02, (ii) 4.12e-04, (ii′) 5.79e-04, (iii) 1.40e-03; max $|z|$: (i) 28.1, (ii) 39.2, (iii) 14.9.

**$q = 10$** (R1 False, R2 True, R3 False, R4 True)

| pair | $N$ | $f \pm$ SE | (i) LOS | (ii) exact | (iii) control | $d^{(i)}$ | $d^{(ii)}$ | $d^{(iii)}$ | (ii) mod 30: $d$ |
|---|---|---|---|---|---|---|---|---|---|
| (1,1) | 21420665 | 0.188327 $\pm$ 0.000288 | 0.195200 | 0.188720 | 0.233490 | -0.0352 | -0.0021 | -0.1934 | +0.00344 |
| (1,3) | 33473594 | 0.294294 $\pm$ 0.000103 | 0.291801 | 0.293264 | 0.284581 | +0.0085 | +0.0035 | +0.0341 | -0.00113 |
| (1,7) | 33686345 | 0.296165 $\pm$ 0.000379 | 0.286140 | 0.296748 | 0.265939 | +0.0350 | -0.0020 | +0.1137 | +0.00034 |
| (1,9) | 25161298 | 0.221214 $\pm$ 0.000205 | 0.226859 | 0.221269 | 0.215991 | -0.0249 | -0.0002 | +0.0242 | -0.00186 |
| (3,1) | 27513284 | 0.241884 $\pm$ 0.000107 | 0.244732 | 0.242593 | 0.225720 | -0.0116 | -0.0029 | +0.0716 | -0.00197 |
| (3,3) | 20739114 | 0.182328 $\pm$ 0.000507 | 0.195200 | 0.183606 | 0.244007 | -0.0659 | -0.0070 | -0.2528 | +0.00260 |
| (3,7) | 31812241 | 0.279678 $\pm$ 0.000227 | 0.273927 | 0.277053 | 0.252354 | +0.0210 | +0.0095 | +0.1083 | -0.00015 |
| (3,9) | 33681321 | 0.296110 $\pm$ 0.000377 | 0.286140 | 0.296748 | 0.277918 | +0.0348 | -0.0021 | +0.0655 | +0.00016 |
| (7,1) | 28954343 | 0.254556 $\pm$ 0.000159 | 0.250393 | 0.254173 | 0.235475 | +0.0166 | +0.0015 | +0.0810 | -0.00127 |
| (7,3) | 30583839 | 0.268882 $\pm$ 0.000249 | 0.262606 | 0.268957 | 0.259330 | +0.0239 | -0.0003 | +0.0368 | +0.00091 |
| (7,7) | 20728211 | 0.182235 $\pm$ 0.000509 | 0.195200 | 0.183606 | 0.227687 | -0.0664 | -0.0075 | -0.1996 | +0.00209 |
| (7,9) | 33478025 | 0.294327 $\pm$ 0.000104 | 0.291801 | 0.293264 | 0.277508 | +0.0087 | +0.0036 | +0.0606 | -0.00102 |
| (9,1) | 35853610 | 0.315219 $\pm$ 0.000225 | 0.309674 | 0.314514 | 0.291717 | +0.0179 | +0.0022 | +0.0806 | +0.00045 |
| (9,3) | 28949412 | 0.254519 $\pm$ 0.000157 | 0.250393 | 0.254173 | 0.247532 | +0.0165 | +0.0014 | +0.0282 | -0.00141 |
| (9,7) | 27517621 | 0.241931 $\pm$ 0.000107 | 0.244732 | 0.242593 | 0.221407 | -0.0114 | -0.0027 | +0.0927 | -0.00178 |
| (9,9) | 21421090 | 0.188331 $\pm$ 0.000286 | 0.195200 | 0.188720 | 0.239344 | -0.0352 | -0.0021 | -0.2131 | +0.00346 |

Sum of squared relative residuals: (i) 1.66e-02, (i0) 1.51e-01, (ii) 2.62e-04, (ii′) 4.00e-04, (iii) 2.50e-01; max $|z|$: (i) 27.5, (ii) 11.6, (iii) 191.2.

The $q = 5$ and $q = 10$ rows are the same data (primes are odd); only the models differ. The residuals of (i) shrink with $x$ ($q = 5$, $(2,2)$: $-0.103$ at $10^8$, $-0.082$ at $10^9$, $-0.066$ at $10^{10}$), as an asymptotic expansion's should, but at $10^{10}$ they are $3.5\,\varepsilon$ on the diagonal.

**The odd part (R2).** $f_{ab} - f_{ba}$ for $a<b$, measured $\pm$ SE, against (i), (ii) as registered, and (ii) mod 30 (after registration):

| $q$ | pair | measured | (i) LOS | (ii) mod $q$ | (ii) mod 30 |
|---|---|---|---|---|---|
| 5 | (1,2) | $+0.041609 \pm 0.000411$ | $+0.035747$ | $+0.038969$ | $+0.041184$ |
| 5 | (1,3) | $+0.052411 \pm 0.000149$ | $+0.047068$ | $+0.048436$ | $+0.052267$ |
| 5 | (1,4) | $-0.094006 \pm 0.000304$ | $-0.082815$ | $-0.087405$ | $-0.093451$ |
| 5 | (2,3) | $-0.010796 \pm 0.000337$ | $-0.011322$ | $-0.009467$ | $-0.011082$ |
| 5 | (2,4) | $+0.052396 \pm 0.000149$ | $+0.047068$ | $+0.048436$ | $+0.052267$ |
| 5 | (3,4) | $+0.041591 \pm 0.000408$ | $+0.035747$ | $+0.038969$ | $+0.041184$ |
| 10 | (1,3) | $+0.052411 \pm 0.000149$ | $+0.047068$ | $+0.050670$ | $+0.052267$ |
| 10 | (1,7) | $+0.041609 \pm 0.000411$ | $+0.035747$ | $+0.042575$ | $+0.041184$ |
| 10 | (1,9) | $-0.094006 \pm 0.000304$ | $-0.082815$ | $-0.093245$ | $-0.093451$ |
| 10 | (3,7) | $+0.010796 \pm 0.000337$ | $+0.011322$ | $+0.008096$ | $+0.011082$ |

R2 passed for $q = 5$ and $10$: every sign right, LOS's constant within $12$–$16\%$ of the measured difference (the rule allowed $25\%$), the mod-10 evaluation within $1$–$3\%$ except $(3,7)$ ($25\%$, $8$ SE), the mod-30 evaluation within $0.8$–$1.8$ SE on all six. For $q = 8$ every registered prediction is $0$ ($c_2$ depends on $b-a$ only, LOS's Conjecture on prime-power moduli), so R2 was vacuous; the data show $f_{13}-f_{31} = -0.001365\pm0.000220$, $f_{17}-f_{71} = +0.001370\pm0.000222$, $f_{35}-f_{53} = -0.001315$, $f_{57}-f_{75} = -0.001292$ ($6$ SE each), $f_{15}-f_{51} = 0.00004\pm0.00006$: a small antisymmetry that the constants cannot hold but the finite-$x$ pair truncation shows with the right signs and half the size ($\pm0.00051$ mod 8, $\pm0.00083$ mod 24). For $q = 3$ and $4$, $|f_{ab}-f_{ba}| \le 1.5\cdot10^{-5}$ (one pair in $10^8$: the alternation), and (ii) gives $f_{12} = f_{21}$ to the six printed digits at $10^{10}$ (the two odd parts cancel at finite $x$ too, not only in the constant).

## 5. Rules

| rule | $q=3$ | $q=4$ | $q=5$ | $q=8$ | $q=10$ |
|---|---|---|---|---|---|
| R1 (LOS two-term within $\varepsilon$; $c_2$ seen) | passed | **failed** ($\max\lvert d\rvert = 0.0166 < \varepsilon$ but $\sum d^2$ ratio $0.37 > 1/4$) | **failed** ($0.066$) | **failed** ($0.042$) | **failed** ($0.066$) |
| R2 (odd part) | null, passed | null, passed | passed | vacuous | passed |
| R3 (exact pair truncation within $\varepsilon/4$) | **failed** ($0.0052 > 0.0047$) | **failed** ($0.0054$) | **failed** ($0.036$) | **failed** ($0.0061$) | **failed** ($0.0095$) |
| R4 (control rejected) | passed | n/a | passed | **failed** | passed |

What the failures say. R1: LOS's two-term formula is confirmed in sign and order (the $c_2$ term reduces $\sum d^2$ by factors $4$–$9$ for $q = 3, 5, 10$, by $2.7$ for $q = 4$ and $1.4$ for $q = 8$), but at $\ln x = 23$ the neglected terms are up to $3.5\,\varepsilon$, so the registered threshold $\varepsilon$ was too tight for the diagonal pairs of $q\ge5$; the question whether the constant $c_2$ is right cannot be separated from the next order at this $x$ by the series alone. R3: the exact pair truncation removes most of the misfit ($\sum d^2$ down by factors $11$ ($q=3$), $9.5$ ($q=4$), $3.5$ ($q=5$), $21$ ($q=8$), $63$ ($q=10$)) but not all; the registered interpretation is that three-point sums or a resummation are needed, and section 7 shows that most of the rest is the truncation's treatment of the small primes outside the modulus. R4 for $q = 8$: the control's sum of squares ($1.4\cdot10^{-3}$) is smaller than LOS's ($8.7\cdot10^{-3}$), not four times larger; for $q = 8$ the constants depend on $b-a$ only and the unconditioned law has no odd part to get wrong, so the control is not a weak one there (it still fails: $z$ up to $15$). For $q = 3, 5, 10$ the control fails by $190$–$720$ SE, as registered.

## 6. Independent check ([r200_check.py](../r200_check.py), [r200_check.json](../r200_check.json))

Pair counts from `sympy.primerange` on $(10^6, 10^8]$ agree with the sieve at every grid point and every $q$ to the last digit (max $|\Delta| = 0$). $S_0^c(q,v)$ recomputed by direct summation of $(\mathfrak S_q(\{0,h\})-1)e^{-h/H}$ with $\mathfrak S_q$ from trial factorisation (no characters, no $L$-values), $h\le2.4\cdot10^5$: at $H = 4000$ within $1.1\cdot10^{-3}$ of the closed forms for all 19 classes (the remainder of section 2.4(b)); $c_2$ through (2.20) from these direct values within $5.8\cdot10^{-3}$ of (2.23); the $q = 8$ constants against LOS's quoted closed values to $10^{-16}$. The density-level closed form of section 2.4 against the direct evaluation of the truncation: $10^{-15}$.

## 7. Changes after registration

1. *Sieve.* The first run missed one pair per segment boundary where a grid threshold fell between the last prime of a segment and the segment's end (one pair per affected threshold, found by the check script's comparison with `sympy`); fixed in [r200.py](../r200.py) and rerun before the rules were evaluated on the final counts. No rule outcome changed (the counts moved by at most 1).
2. *Model (ii′).* Before the registration the exponentiated model was redefined to exponentiate the interior pair term only (exponentiating the endpoint term $1+\mathfrak S_{q,0}(h)$ is wrong: it broke the $q = 3$ symmetry by $4\%$). The registered definition is the corrected one; it was never rule-bearing and did not beat (ii) anywhere.
3. *The modulus of the truncation (new, not registered).* The same pair truncation formulated with the modulus $Q = 6$ (for $q = 3$), $12$ ($q = 4$), $24$ ($q = 8$), $30$ ($q = 5, 10$), its predictions summed to the classes mod $q$ ([r200_post.py](../r200_post.py)): $\max|d| = 1.2\cdot10^{-4}$ ($q = 3$; $0.4$ SE), $1.6\cdot10^{-3}$ ($q = 4$), $3.5\cdot10^{-3}$ ($q = 5, 10$; the diagonal, $2.3$ SE), $6.0\cdot10^{-3}$ ($q = 8$, the pairs with $b - a\equiv4$, unchanged from mod 8; $38$ SE). Reading: in LOS's inclusion–exclusion the interior positions $t$ with $(t+a,q) = 1$ are each assigned the probability $q/(\varphi(q)\ln y)$ of being prime; for an odd $q$ half of them are even numbers, and the two-point correction $\mathfrak S_{q,0}$ has to undo this. With $2\mid Q$ (and $3\mid Q$) the impossible positions are never counted, and the truncation at two points is far more accurate: the mod-5 misfit of $3.6\%$ becomes $0.95\%$ mod 10 and $0.35\%$ mod 30. The $b-a\equiv4 \pmod 8$ pairs are the one place where putting 3 into the modulus does not help ($-0.59\%$, $38$ SE, both mod 8 and mod 24): open.
4. *Four-term series.* The li-form with the derived $c_3', c_4'$ at $10^{10}$ is better than the two-term form for $q = 3, 4, 8$ (e.g. $q = 3$ diagonal: $-0.0062$ against $-0.0174$) and worse for several $q = 10$ pairs ($(7,1)$: $+0.028$ against $+0.017$): at $\ln x = 23$ the series is asymptotic, not convergent; the exact finite-$x$ evaluation is the usable object.

## 8. Prior art

- Lemke Oliver–Soundararajan, [arXiv 1603.03720](https://arxiv.org/abs/1603.03720) (PNAS 2016): the heuristic, the Proposition, $c_1$, $c_2$ (2.20)/(2.23), their data to $10^{11}$. Read in full (section 2 and the proof of the Proposition). Their error term $O((\ln x)^{-7/4})$ is the $H^{-3/4}$ oscillation of the singular-series sums; the discarded three- and four-point terms they estimate at $x(\ln\ln x)^2/\ln^3x$, which is the $(\ln\ln x)^2/\ln^2x$ relative order noted in section 2.4.
- Kuperberg, Odd moments in the distribution of primes, [arXiv 2109.03767](https://arxiv.org/abs/2109.03767) (Algebra & Number Theory 2025): conjectures $R_k(h)\asymp h^{(k-1)/2}(\ln h)^{(k+1)/2}$ for odd $k$, proves an upper bound of the right power for $k = 3$, no constant (abstract). Bloom–Kuperberg [arXiv 2312.09021](https://arxiv.org/abs/2312.09021): near-optimal upper bounds for odd moments. So the $(\ln\ln x)^2/\ln^2x$ coefficient of $\pi(x;q,(a,b))$ is not available from the literature either.
- David–Devin–Nam–Schlitt, [arXiv 2105.05048](https://arxiv.org/abs/2105.05048) (Math. Ann. 2022): the LOS heuristic transferred to consecutive sums of two squares, with the second-order constants there (abstract). Holt, [arXiv 2405.03540](https://arxiv.org/abs/2405.03540): a sieve-stage reading of the base-10 biases, no $1/\ln^2x$ terms (abstract). Wu (MIT RSI 2017, [pdf](https://math.mit.edu/research/highschool/rsi/documents/2017Wu.pdf)): tightens the asymptotics in the heuristic, identifies "a possible lower order term" by curve fitting on counts to $10^{18}$ (abstract and section headings read; the fitted form was not extracted).
- Not found: a derivation of the $\ln\ln x/\ln^2x$ and $1/\ln^2x$ terms, or a test of LOS's $c_2$ against counts with standard errors. The identity $S_0^c = \frac{\varphi(q)}{q}K^{(q)} - B_q$ and the formula for $c_3$ appear to be new; the observation that the two-point truncation needs $6\mid Q$ to be accurate at finite $x$ is new to this archive.

## 9. Lesson

The conditioning is a bookkeeping of interior positions, not a change of the constants' building blocks: LOS's $L(0,\chi)L(1,\chi)A_{q,\chi}$ is our $(\tfrac12-\theta)$ summed over the orbit of units times our $B_\chi$, and their $\Lambda$-term is Gauss's product of $\Gamma$ at the rationals; the Lambert series of round 195 already contained the whole of their Proposition, restricted to the $e$ coprime to $q$. On the primes, the first two terms of an expansion in $1/\ln x$ are not testable at $10^{10}$ without the next order ($3$–$7\%$ off on the diagonal), and the next order is not a series to be used at $\ln x = 23$ but a finite-$x$ evaluation; its accuracy is set by which small primes the modulus contains. A registered threshold of $\varepsilon$ for the two-term formula was wrong by a factor $3.5$: the size of the first neglected order is not its coefficient.
