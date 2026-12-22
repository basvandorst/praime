# Entropy as an inequality engine: what a zero off the line costs, and why no maximum-entropy principle excludes it (round 205, 22 Dec 2026)

Registration: [round205.txt](../../../data/study/preregister/round205.txt) (committed before the primes were touched).
Code: [r205.py](../r205.py) (predictions, sieve, analysis), [r205_check.py](../r205_check.py) (independent check, ALL PASS).
Data: [r205.json](../../../data/study/r205.json), [r205_pred.json](../../../data/study/r205_pred.json), [r205_check.json](../../../data/study/r205_check.json).

## 0. Verdict

*The question.* Is there a precise sense in which a zero of $\zeta$ or of an $L(s,\chi)$ off the critical line costs entropy, so that a maximum-entropy principle would exclude it?

*Answer.* Yes to the first half, no to the second.

1. **It costs entropy, exactly** (Theorem E, section 1). The Kullback–Leibler divergence $K_q(x;\delta)$ of the primes in $(x,(1+\delta)x]$ among the unit classes mod $q$ from the uniform law satisfies $\tfrac12\max_\chi|c_\chi|^2 \le K \le \sum_\chi |c_\chi|^2$ with $c_\chi$ the relative character sums, so GRH for the characters mod $q$ is *equivalent* to $K_q(x;\delta) = O(x^{-1+\epsilon})$, a zero at real part $\beta$ forces $K = \Omega(x^{2\beta-2-\epsilon})$, and $K = \Omega(x^{-1})$ holds unconditionally. Under GRH the $\ln$-mean of $2\delta x K$ is the closed form $S_q(\delta)$ of section 1.3. The same holds for $\zeta$ with a two-cell *position* entropy (Theorem Z).
2. **No maximum-entropy principle excludes it**, for five reasons, each made precise below:
   * (O1, order) the entropy deficit is *quadratic* in the biases: it is half the squared norm of $(\psi(x,\chi))_\chi$. Every entropy inequality is a mean-square inequality on $\psi(x,\chi)$ and conversely; nothing is gained.
   * (O2, the congruence constraints are blind) a random set with every Hardy–Littlewood correlation of the primes to leading order can carry a "zero" at any $\beta + i\gamma$, $\tfrac12 < \beta < 1$ (Proposition 2); Beurling systems show the same with integers regular to a power saving (Diamond–Montgomery–Vorhauer, Zhang, Broucke–Debruyne–Vindas).
   * (O3, the exact constraint leaves no freedom) Chebyshev's identity $T(x) = \ln\lfloor x\rfloor!$ for all $x$ determines $\Lambda$; the feasible set is a point. Relaxed by more than the divisor-problem error, the feasible set contains the flat sequence $\Lambda' = (0, 3 - 4\gamma, 1, 1, \ldots)$, which has *more* entropy than the primes (by $\approx \ln\ln X$ nats) and no zeros at all. The zeros belong to the constraint ($\zeta$, the integers), not to the solution (Proposition 3).
   * (O4, duality) a Chebyshev certificate $\sum_d c_d T(x/d)$ that pins $\psi(x)$ better than $x^\beta$ at a zero $\rho = \beta + i\gamma$ must have $\sum_d |c_d| \ge \beta x^\beta/(2|\rho|) - 1$ (Proposition 4): at least $\sqrt x/56.6 - 1$ unconditionally. Its value can only be evaluated through cancellation among that many sawtooth terms, which is the original problem.
   * (O5, dynamical entropy) the entropy of the Möbius or prime *process* is a leading-order quantity; Chowla, Sarnak, Hardy–Littlewood are statements at exponent 1 and are compatible with any zero-free region.
3. **What survives** is a law we can measure: the primes are *below* the sampling noise of independent uniform classes by the factor $\overline{\mathfrak D_\chi}(\delta)/(\ln x + c_\delta)$. Registered and confirmed on the primes to $10^9$ for ten moduli (section 4): 40 cells, $|A/S_q - 1| \le 0.056$, for $q = 420$ within $0.017$.

The true maximum-entropy statements (Hardy–Littlewood for the primes, Chowla for $\mu$) live at leading order. The Riemann hypothesis lives in the second-order term, where "entropy" is a quadratic form whose size is the thing to be proved.

## 1. The entropy deficit in residue classes

### 1.1 Definitions and the exact sandwich

$I = (x,(1+\delta)x]$, $q \ge 3$, $\varphi = \varphi(q)$. Weights $w(n) = \Lambda(n)$ on $n \in I$, $(n,q)=1$; $W_1 = \sum w$, $W_2 = \sum w^2$, $P_a = W_1^{-1}\sum_{n \equiv a} w(n)$, and

$$K_q(x;\delta) = \sum_{a} P_a \ln(\varphi P_a) = \ln\varphi - H(P) \ \ge 0 .$$

With $e_a = \varphi P_a - 1$ and $c_\chi = \sum_a P_a\chi(a) = \Delta_\chi/W_1$, $\Delta_\chi = \psi((1+\delta)x,\chi) - \psi(x,\chi)$ (characters mod $q$): $e_a = \sum_{\chi\ne\chi_0}\bar\chi(a)c_\chi$ and $\tfrac1\varphi\sum_a e_a^2 = \sum_{\chi\ne\chi_0}|c_\chi|^2$ (Parseval on $(\mathbb Z/q)^{\ast}$).

**Lemma 1 (proved).** (a) $K = \tfrac1\varphi\sum_a\bigl[(1+e_a)\ln(1+e_a) - e_a\bigr] = \tfrac12\sum_{\chi\ne\chi_0}|c_\chi|^2 - \tfrac1{6\varphi}\sum_a e_a^3 + \tfrac1{12\varphi}\sum_a e_a^4 - \ldots$, and $\bigl|K/(\tfrac12\sum|c_\chi|^2) - 1\bigr| \le \tfrac{m}{3(1-m)}$, $m = \max_a|e_a|$.
(b) $\tfrac12\max_{\chi\ne\chi_0}|c_\chi|^2 \le K \le \sum_{\chi\ne\chi_0}|c_\chi|^2$ for every $x$.

*Proof.* (a) $\sum_a e_a = 0$ and the Taylor series of $(1+e)\ln(1+e) - e = \sum_{k\ge2}(-1)^k e^k/(k(k-1))$; the tail from $k = 3$ is at most $\tfrac{|e|^3}{6(1-|e|)}$. (b) Pinsker: $K \ge \tfrac12\lVert P - U\rVert_1^2$ and $|c_\chi| = |\sum_a (P_a - \tfrac1\varphi)\chi(a)| \le \lVert P-U\rVert_1$. Upper: $K \le \ln(1 + \chi^2(P\Vert U)) \le \chi^2(P\Vert U) = \tfrac1\varphi\sum e_a^2$. $\square$ (Checked on 6000 random laws and on every window of the run.)

### 1.2 The entropy form of GRH

**Theorem E.** Fix $q \ge 3$ and $\delta > 0$.
(i) (proved) GRH for all non-principal characters mod $q$ $\iff$ $K_q(x;\delta) = O_\epsilon(x^{-1+\epsilon})$ for every $\epsilon > 0$. More precisely, if $\Theta$ is the supremum of the real parts of the zeros of $\prod_{\chi\ne\chi_0}L(s,\chi)$, then $K_q(x;\delta) = O(x^{2\Theta-2}\ln^4 x)$ and $K_q(x;\delta) = \Omega(x^{2\Theta-2-\epsilon})$.
(ii) (proved) $K_q(x;\delta) = \Omega(x^{-1})$ unconditionally.
(iii) (GRH, zeros of each $L(s,\chi^{\ast})$ simple; formal by fact 2047, as fact 2050) the mean over $\ln x$ of $2\delta x\,K_q(x;\delta)$ exists and equals $S_q(\delta) = \sum_{\chi\ne\chi_0}\mathfrak D_{\chi^{\ast}}(\delta)$, $\chi^{\ast}$ the primitive character inducing $\chi$. With multiple zeros the mean is larger.

*Proof.* (i) "$\Rightarrow$": $\psi(x,\chi) = O(x^{\Theta}\ln^2 x)$ and $W_1 \sim \delta x$, then Lemma 1(b), upper bound. "$\Leftarrow$" and the $\Omega$: by Lemma 1(b), lower bound, $|\Delta_\chi(x)| \le W_1\sqrt{2K}$. If $K = O(x^{2\theta-2})$ then $\Delta_\chi(x) = O(x^{\theta})$, so $\int_1^\infty \Delta_\chi(x)x^{-s-1}dx$ is analytic in $\Re s > \theta$; for $\Re s > 1$ it equals $-\tfrac{(1+\delta)^s - 1}{s}\tfrac{L'}{L}(s,\chi)$ plus an entire function, and $(1+\delta)^s - 1$ vanishes only on $\Re s = 0$. So $L'/L(s,\chi)$ has no pole in $\Re s > \theta$: $\theta \ge \Theta$. The imprimitive Euler factors have their zeros on $\Re s = 0$. (ii) If GRH fails use (i). If it holds, $\Delta_\chi(x)/\sqrt x = -\sum_\rho c_\rho x^{i\gamma} + o(1)$, $c_\rho = ((1+\delta)^\rho - 1)/\rho \ne 0$, an almost periodic function of $\ln x$ with mean square $\ge \sum|c_\rho|^2 > 0$; then Lemma 1(b). (iii) Lemma 1(a) with $m = O(x^{-1/2}\ln^2x)$, $W_1 = \delta x(1 + O(x^{-1/2}\ln^2 x))$, and the mean of $|\Delta_{\chi}|^2/(\delta x)$ from fact 2050 (section 5 of [D_delta_proof.md](../variance/D_delta_proof.md)) for $\chi^{\ast}$; $\Delta_\chi - \Delta_{\chi^{\ast}} = -\sum_{p\mid q}\ln p\sum_{k:\,p^k\in I}\chi^{\ast}(p^k) = O(\ln x)$ changes the mean by $O(x^{-1/2}\ln x)$ relative: no Euler-factor correction at this order. $\square$

*Remarks.* The statement of the brief "under GRH about $\varphi(q)x^{-1}\ln^2x$" is the pointwise bound; in the mean there is no logarithm: $K \approx S_q(\delta)/(2\delta x)$. The normalisation is $\tfrac12\sum_\chi|c_\chi|^2$, without a factor $1/\varphi$. The principal character does not enter: residue classes do not see the zeros of $\zeta$; for those, Theorem Z.

**Theorem Z (position entropy; proved).** Let $P_1 = \tfrac{\psi(2x)-\psi(x)}{\psi(4x)-\psi(x)}$ and $K_Z(x) = P_1\ln(3P_1) + (1-P_1)\ln\tfrac{3(1-P_1)}{2}$, the divergence of the $\Lambda$-masses of $(x,2x]$, $(2x,4x]$ from their lengths. Then RH $\iff K_Z(x) = O(x^{-1+\epsilon})$. Under RH with simple zeros the $\ln$-mean of $xK_Z$ is $C_Z = \tfrac1{36}\sum_\rho\bigl|(2^\rho - 1)(2^\rho - 2)/\rho\bigr|^2$.
*Proof.* $P_1 - \tfrac13 = f(x)/(9x)(1+o(1))$ with $f(x) = -E(4x) + 3E(2x) - 2E(x)$, $E = \psi(x) - x$; Pinsker and the $\chi^2$ bound as in Lemma 1; the Mellin transform of $f$ is $-(2^s-1)(2^s-2)\bigl(-\tfrac{\zeta'}{s\zeta}(s) - \tfrac1{s-1}\bigr)$ plus an entire function, and $(2^s - 1)(2^s - 2)$ vanishes only on $\Re s = 0$ and $\Re s = 1$, where $\zeta$ has no zeros. $\square$
(Computed, exploratory, not registered: with cells $(x,rx]$, $(rx,r^2x]$, $r = 1.999967$, on $x\in[10^6, 2.5\cdot10^8]$ the $\ln$-mean of $xK_Z$ is $0.0487 \pm 0.0029$; the 40,000 zeros give $C_Z = 0.0492$. The ratio to sampling noise is $0.017$.)

### 1.3 The closed form (derived; checked by enumeration of the characters to $10^{-12}$)

$$S_q(\delta) = \varphi\Bigl(\ln q - \sum_{p\mid q}\frac{\ln p}{p-1}\Bigr) - (\varphi - 1)\bigl(\ln 2\pi\delta + \gamma\bigr) + \Bigl(\frac\varphi2 - 1\Bigr)\Omega_0(\delta) + \frac\varphi2\,\Omega_1(\delta) - \frac2\delta\sum_{n\le1+\delta}\Lambda(n)\Bigl(\frac{1+\delta}n - 1\Bigr)\bigl(\varphi(q_n)[n\equiv1 \bmod q_n] - 1\bigr),$$

$\Omega_0 = \tfrac{2+\delta}\delta\ln(1+\tfrac\delta2)$, $\Omega_1 = \tfrac{2(1+\delta)}\delta\ln(1+\delta) - \Omega_0$, $q_n$ = $q$ with the prime of $n$ removed. Steps: fact 2050 gives $\mathfrak D_{\chi^{\ast}} = \ln\tfrac{q^{\ast}}{2\pi\delta} - \gamma + \Omega_a - \tfrac2\delta\sum\Lambda(n)\,\Re\chi^{\ast}(n)(\ldots)$; $\sum_\chi\ln q^{\ast}_\chi = \varphi(\ln q - \sum_{p\mid q}\tfrac{\ln p}{p-1})$ (conductor–discriminant formula; checked for $q = 420$); $\varphi/2$ odd characters; $\sum_{\chi\ne\chi_0}\chi^{\ast}(n) = \varphi(q_n)[n\equiv1 \bmod q_n] - 1$ (the characters with conductor prime to $n$ are those mod $q_n$).

Consequences. (a) For $n \not\equiv 1 \pmod{q_n}$ the corner of $S_q$ at $\delta = n - 1$ is the *opposite* of the corner of $\zeta$'s $\mathfrak D$: summed over all characters, only prime powers $\equiv 1 \bmod q_n$ leave a corner. (b) The leading term $\varphi\ln q$ is Hooley's $x\ln q$; for fixed $q$ the constant is not $\ln q$ (consistent with Fiorilli–Martin).

### 1.4 The ratio to sampling noise ("more equidistributed than random")

If every prime power of $I$ gets an independent uniform unit class, $\mathbb E|c_\chi|^2 = W_2/W_1^2$ exactly, so the deficit of the quadratic form is $K_{\rm samp} = (\varphi-1)W_2/(2W_1^2)$ (for unit weights, $(\varphi-1)/(2N)$). With $W_2 = \delta x(\ln x + c_\delta)(1+o(1))$, $c_\delta = \tfrac{(1+\delta)\ln(1+\delta)}\delta - 1$ (from $\int_x^{(1+\delta)x}\ln t\,dt$):

$$\frac{K_q}{K_{\rm samp}} \approx \frac{S_q(\delta)/(\varphi-1)}{\ln x + c_\delta} \qquad\text{(in the $\ln$-mean; GRH)}.$$

For $\delta\to0$ this is $1 - \ln(2\pi e^{\gamma-1}H/\bar q)/\ln x$ with $H = \delta x$ and $\ln\bar q$ the mean log-conductor: the sieve-scale statement of rounds 191–192. At fixed $\delta$ it tends to $0$ like $1/\ln x$.

**theta-version (Chebyshev's bias as an entropy cost; derived).** With primes only, $\Delta_{\theta,\chi} = \Delta_\chi - [\chi \text{ real}](\sqrt{1+\delta}-1)\sqrt x + O(x^{1/3})$ (the squares of primes, $\chi(p^2) = 1$), and the cross term has $\ln$-mean $0$, so $\langle Q_\theta - Q\rangle = n_{\rm real}(q)(\sqrt{1+\delta}-1)^2/\delta$: each real character adds a fixed amount to the deficit of the *primes* that the prime *powers* remove.

## 2. Why no maximum-entropy principle excludes an off-line zero

### 2.1 (O1) Order

By Lemma 1 the deficit is half the squared norm of the vector $(c_\chi)$: exactly so in the limit, and for every $x$ up to a factor in $[\tfrac1{\varphi-1}, 2]$. "The primes have nearly maximal entropy" *is* "$\sum_\chi|\psi(x,\chi)|^2$ is small". An entropy inequality strong enough for GRH is a mean-square bound for $\psi(x,\chi)$; and the true deficit is not $0$ but has a positive floor of the same order $x^{-1}$ (Theorem E(ii)): the functional equation pairs $\rho$ with $1-\bar\rho$, so $\max(\beta,1-\beta)\ge\tfrac12$, and the zeros exist. RH says the primes attain the exponent of the floor; entropy gives no reason why they should.

### 2.2 (O2) The congruence constraints do not see the zeros

**Proposition 2 (proof by standard second-moment steps).** Fix $\rho_0 = \beta + i\gamma$, $\tfrac12<\beta<1$. Let $z(n) = \ln\ln n$ and let $X_n$ ($n \ge n_0$) be independent, $X_n = 1$ with probability $\dfrac{[\,(n,P_{z(n)}) = 1\,]}{W(z(n))\ln n}\bigl(1 - 2n^{\beta-1}\cos(\gamma\ln n)\bigr)$. Almost surely: (a) for every finite $B$, $\tfrac1X\sum_{n\le X}\prod_{b\in B}X_{n+b}\ln n \to \mathfrak S(B)$: all Hardy–Littlewood correlations, hence all local statistics of section 1 of [TWOLAYERS_22DEC.md](TWOLAYERS_22DEC.md); (b) $\sum_{n\le x}X_n\ln n = x - 2\Re\,x^{\rho_0}/\rho_0 + O(x^{1/2+\epsilon})$, so $\sum X_n\ln n\cdot n^{-s}$ continues to $\Re s > \tfrac12$ with poles at $1$ (residue $1$) and at $\rho_0,\bar\rho_0$ (residue $-1$): the signature of a simple zero off the line.
*Proof.* (a) The expectation is $\tfrac1X\sum_n\prod_b[(n+b,P_z)=1]W(z)^{-|B|}(1+O(n^{\beta-1}))$; on each stretch of constant $z$ this is a periodic average with period $P_z = (\ln n)^{1+o(1)}$, equal to $\mathfrak S_z(B)$ (Theorem 1 of the two-layers note), and $\mathfrak S_z\to\mathfrak S$. The variance of the average is $O(\ln^{2|B|}X/X)$ (independence beyond distance $\max B$); Chebyshev and Borel–Cantelli along $X = 2^j$, monotonicity in between. (b) The expectation is $\sum_{n\le x}\tfrac{[(n,P_z)=1]}{W(z)}(1 - 2n^{\beta-1}\cos(\gamma\ln n))$, a periodic weight of mean $1$ against a smooth function: $x - 2\Re\,x^{\rho_0}/\rho_0 + O(P_z\ln x)$; the fluctuation is $O(\sqrt{x\ln x\ln\ln x})$ a.s. $\square$
The same with the factor $1 - 2n^{\beta-1}\Re(\chi(n)n^{i\gamma})$ puts the "zero" on a character. So the maximum-entropy measure of the congruences (fact 2073) and every leading-order correlation are compatible with any zero in the strip: the modulation is $o(1)$ in density and invisible at leading order.

*Beurling systems (literature; statements read today in the introduction of Broucke–Debruyne–Vindas, arXiv 2004.11501; the primary papers were not opened).* Diamond–Montgomery–Vorhauer (Math. Ann. 334, 2006): for every $\tfrac12<\theta<1$ a system of generalized primes with integers $N(x) = \rho x + O(x^\theta)$ and $\pi(x) = \mathrm{Li}(x) + \Omega_\pm(x\exp(-c\sqrt{\ln x}))$: zeros up to the de la Vallée-Poussin curve. Zhang (2007): systems with the same $N(x)$ and RH, $\pi(x) = \mathrm{Li}(x) + O(\sqrt x)$. Broucke–Debruyne–Vindas (2020): RH for the primes while $N(x) - \rho x = \Omega_\pm(x\exp(-c\sqrt{\ln x\ln\ln x}))$. So even integers regular to a power saving decide nothing about the zeros, in either direction. What decides is the *exact* lattice $N(x) = \lfloor x\rfloor$ (the functional equation). Beurling primes are real numbers and have no residue classes: they speak to constraint (ii), Proposition 2 to constraint (i).

### 2.3 (O3) The exact constraint is a point; relaxed, entropy points away from the primes

Chebyshev's identity $T(x) := \sum_{n\le x}\Lambda(n)\lfloor x/n\rfloor = \ln\lfloor x\rfloor!$ for all $x$ (or all $x\le X$) is $\Lambda * 1 = \ln$ on the integers (up to $X$), so $\Lambda = \mu*\ln$: the feasible set is one point, and any functional has it as its extremum. Positivity $\Lambda\ge0$ is not needed.

**Proposition 3 (proved; the numerical claims checked in r205_check.py).** Let $\mathcal F_\theta$ be the set of $\Lambda'\ge0$ with $\sum_n\Lambda'(n)\lfloor x/n\rfloor = \ln\lfloor x\rfloor! + O(x^\theta)$.
(a) Write $\Lambda' = \Lambda + \mu*g$, $G(x) = \sum_{n\le x}g(n) = O(x^\theta)$. Then $\sum\Lambda'(n)n^{-s} = \bigl(-\zeta'(s) + \tilde g(s)\bigr)/\zeta(s)$ with $\tilde g$ analytic in $\Re s>\theta$: every zero $\rho$ of $\zeta$ with $\Re\rho>\theta$ is a pole for $\Lambda'$ unless $\tilde g(\rho) = \zeta'(\rho)$.
(b) For $\theta>\theta_d$ (the exponent of the Dirichlet divisor problem, $\tfrac14\le\theta_d\le\tfrac{131}{416}$), $\mathcal F_\theta$ contains $\Lambda^\flat = (0,\ 3-4\gamma,\ 1,\ 1,\ \ldots)$: $T^\flat(x) = D(x) - \lfloor x\rfloor - (4\gamma-2)\lfloor x/2\rfloor = x\ln x - x + \Delta(x) + O(1) = \ln\lfloor x\rfloor! + \Delta(x) + O(\ln x)$. Its Dirichlet series $\zeta(s) - 1 - (4\gamma-2)2^{-s}$ has no pole but $s = 1$. Computed: $|T^\flat(x) - \ln x!|\le1.72\,x^{1/3}$ for $100\le x\le10^6$.
(c) The Shannon entropy of $\Lambda^\flat$ on $[1,X]$ is $\ln X - O(1/X)$, the unconstrained maximum; that of $\Lambda$ is $\ln X - \ln\ln X + O(1)$ (at $X = 10^6$: $13.8155$ against $11.2688$).
*Proof.* (a) $(\Lambda'-\Lambda)*1 = g$ by definition and Möbius inversion. (b) $D(x) = x\ln x + (2\gamma-1)x + \Delta(x)$, Stirling. (c) direct. $\square$
So in the relaxed problem the maximum-entropy element is the *flat* sequence, with all zeros cancelled; as the tolerance shrinks below $x^{\theta_d}$ the flat sequence leaves, and at tolerance $0$ only the primes remain. The zeros are a property of the constraint operator (convolution with $1$, i.e. $\zeta$); cancelling one costs one linear condition $\tilde g(\rho) = \zeta'(\rho)$, and entropy plays no part in whether that condition holds. The primes are the *extreme point*, not the centre.

### 2.4 (O4) Convex duality over Chebyshev's constraints

A dual certificate is a finite combination: $c_d$ ($d\le D$) with $\sum c_d/d = 0$, $F(y) = \sum_d c_d\lfloor y/d\rfloor$ (bounded, $|F|\le\sum|c_d|$), and
$$\sum_n\Lambda(n)F(x/n) = \sum_d c_dT(x/d) = Ax + O\bigl(\textstyle\sum_d|c_d|\ln x\bigr),\quad A = -\sum_d\frac{c_d\ln d}d = \int_1^\infty F(y)\frac{dy}{y^2},\qquad \int_1^\infty F(y)y^{-s-1}dy = \frac{\zeta(s)M(s)}s,\ M(s) = \sum_d c_dd^{-s}.$$

**Proposition 4 (proved).** (a) $F$ is periodic (period $L = \mathrm{lcm}$ of the $d$) and $F = 0$ on $[kL, kL+1)$ for every $k\ge0$. A lower-bound certificate ($F\le1_{[1,\infty)}$, giving $\psi(x)\ge Ax - O(\ln x)$) therefore has $1 - A = \int_1^\infty(1-F)y^{-2}dy\ge\sum_{k\ge1}\tfrac1{kL(kL+1)}>0$. An upper-bound certificate ($F\ge0$, $F\ge1$ on $[1,y_0)$, giving $\psi(x)-\psi(x/y_0)\le Ax+\ldots$ and by iteration $\psi(x)\le\tfrac{y_0}{y_0-1}Ax+\ldots$) has $\tfrac{y_0}{y_0-1}A>1$, since $A\ge1-\tfrac1{y_0}$ with equality only if $F = 1_{[1,y_0)}$ on $[1,\infty)$, which is not periodic. So a fixed finite certificate never reaches the constant $1$. (Chebyshev's $c = (1,-1,-1,-1,1)$ on $d = (1,2,3,5,30)$: $A = 0.92129$, $\tfrac65A = 1.10555$.)
(b) For every certificate and every zero $\rho = \beta+i\gamma$ of $\zeta$: $\int_1^\infty(F(y)-1)y^{-\rho-1}dy = -1/\rho$.
(c) Hence, if the certificate pins $\psi(x)$ in the sense $\int_1^x|F-1|y^{-1-\beta}dy\le\tfrac1{2|\rho|}$, then $\sup_{y>x}|F(y)-1|\ge\beta x^\beta/(2|\rho|)$ and $\sum_d|c_d|\ge\beta x^\beta/(2|\rho|) - 1$; with $\rho_1 = \tfrac12 + 14.13i$: $\sum_d|c_d|\ge\sqrt x/56.6 - 1$, unconditionally.
*Proof.* (b) Both sides of the Mellin identity are analytic in $\Re s>0$ ($M(1) = 0$ cancels the pole); subtract $\int_1^\infty y^{-s-1}dy = 1/s$ and put $s = \rho$. (c) $\tfrac1{|\rho|}\le\int_1^x|F-1|y^{-1-\beta}dy + \sup_{y>x}|F-1|\cdot x^{-\beta}/\beta$. $\square$
Reading: strong duality holds trivially (the exact certificate is $c_d = \mu(d)$, $d\le x$, by Möbius inversion), but any certificate better than $x^\beta$ has $\ell^1$ norm $\gg x^\beta$, so the term-by-term evaluation $O(\sum|c_d|\ln x)$ of its value is worse than what it certifies. The value $\sum_dc_d\ln\lfloor x/d\rfloor!$ can only be computed through cancellation in sums like $\sum_d\mu(d)\{x/d\}$, which is the problem for $M(x)$ again. Convex duality reproduces the primal problem; it does not shorten it. Diamond–Erdős (Enseign. Math. 26, 1980; read today only through Gantumur's review arXiv 2512.02466 and Diamond's 1982 survey listing): for every $\epsilon$ a finite Chebyshev combination gives $\limsup|\pi(x)\ln x/x - 1|<\epsilon$, and the proof that it exists uses estimates equivalent to the prime number theorem: the same circularity at exponent $1$. (Pintz's work on the remainder term and the zeros was not read; no claim is made about it.)

### 2.5 (O5) Entropy of the process: primes and Möbius

*Primes.* A Bernoulli process of density $\rho = 1/\ln x$ has $h(\rho) = \rho(1-\ln\rho) - \tfrac12\rho^2 - \ldots$ nats per integer. Knowing $n \bmod P_z$ (the sieve layer) lowers it to $W h(\rho/W) = \rho(1 + \ln(W(z)/\rho)) + O(\rho^2/W)$: a first-order reduction $\rho\ln(1/W(z)) = \rho(\ln\ln z + \gamma + o(1))$. Two sites at distance $d$ share mutual information $\rho^2g(\mathfrak S(d)) + O(\rho^3)$, $g(s) = s\ln s - s + 1$ (derived from $p_{11} = \rho^2\mathfrak S$; for $\mathfrak S\to1$: $\tfrac12\rho^2(\mathfrak S-1)^2$, the "sum of squared correlations"). A macroscopic modulation $\rho_n = \rho(1+b_n)$ costs $\sum_n\rho b_n^2/(2(1-\rho))$ nats (KL of product measures, second order). Coarse-grained to cells $(x,(1+\delta)x]$, with $N = \delta x/\ln x$ primes per cell, the cost per cell is $\Delta^2/(2\delta x\ln x)$, $\Delta = \psi((1+\delta)x)-\psi(x)-\delta x$:
* all zeros on the line: $\mathfrak D(\delta)/(2\ln x)$ nats per cell in the mean (fact 2050), against $\tfrac12$ nat for Poisson counts: the same ratio $\mathfrak D/\ln x$;
* one pair $\beta\pm i\gamma$ off the line: $|c_{\rho_0}|^2x^{2\beta-1}/(\delta\ln x)$ nats per cell, $c_{\rho_0} = ((1+\delta)^{\rho_0}-1)/\rho_0$.
So the cost of an off-line zero relative to the whole critical line is $2|c_{\rho_0}|^2x^{2\beta-1}/(\delta\,\mathfrak D(\delta))$: second order in the bias, a power of $x$ larger, and per integer of size $x^{2\beta-2}/\ln x$: invisible in the entropy *rate*, which is a limit of block frequencies.

*Möbius (literature, from memory, not re-read today).* Sarnak's conjecture: $\mu$ is orthogonal to every sequence of zero topological entropy. Chowla's conjecture implies it. Known: Matomäki–Radziwiłł (2016) for almost all short intervals, Tao (2016) the logarithmically averaged two-point Chowla, Tao–Teräväinen the odd orders, and the equivalence of the logarithmic forms of Chowla and Sarnak (Tao 2017). The brief's "the Möbius flow has zero entropy" needs correcting: the *square-free* flow ($\mu^2$) is deterministic in measure, and under Chowla the system of $\mu$ is the relatively independent extension over it, of entropy $\tfrac6{\pi^2}\ln2$ per integer: Chowla says $\mu$ is *as random as $\mu^2$ allows*, the exact analogue of "Hardy–Littlewood = maximum entropy given the congruences". An off-line zero changes none of these statements: they assert $o(x)$, and a zero at $\beta<1$ moves $\sum_{n\le x}\mu(n)$ by $x^\beta = o(x)$.

## 3. Literature verdict

* Cowan, *The relative entropy of primes in arithmetic progressions is really small* (arXiv 2504.20691, 2025): measures $D_{KL}(\pi(x;\cdot\bmod q)\Vert\mathrm{Unif})$ for the primes $\le x = 10^8$, $q = 3..40$, finds it far below the multinomial value, proves left-tail bounds for the multinomial, cites Hooley, Fiorilli, Fiorilli–Martin and the GRH pointwise bound. Read through the abstract page and a machine summary of the HTML: no character expansion, no closed form, no equivalence with GRH is stated there. **The observation "KL below sampling noise" is his; it is prior art for our statistic.**
* Hooley 1976 (variance $\sim x\ln q$), Fiorilli 2015, Fiorilli–Martin 2023 (Hooley's bound fails for small $q$; abstract read), Friedlander–Goldston 1996, Keating–Rudnick 2014: the mean-square side, cumulative range $[1,x]$.
* Kontoyiannis, *Counting the primes using entropy* (ITW 2008; arXiv 0710.4076): an entropy proof of Chebyshev's $\sum_{p\le n}\ln p/p\sim\ln n$ from $H(N) = \ln n$ for a uniform $N\le n$ (Billingsley's heuristic), with finite-$n$ bounds. First order, $O(1)$ errors: Chebyshev/Mertens level, no zeros.
* Not found in print (one standard search and the sources above; **not** a prior-art gate): the sandwich of Lemma 1(b) stated for primes with the GRH equivalence (Theorem E(i)); the closed form $S_q(\delta)$ and the ratio $S_q/((\varphi-1)(\ln x + c_\delta))$; Theorem Z; Propositions 3 and 4(c). Theorem E(i) is a two-line consequence of Pinsker's inequality and Landau's theorem and may well be folklore.

*Classical:* Parseval, Pinsker, Landau's theorem, Hooley's variance, the explicit formula, the Beurling examples, Diamond–Erdős. *Ours:* the formulation (Theorems E, Z), $S_q(\delta)$ built on fact 2050, the theta-version, Propositions 2–4 as stated, and the measurement.

## 4. The registered measurement

Primes $10^6<p\le999{,}953{,}974$ ($50{,}766{,}803$ primes, count confirmed by sympy; $3453$ prime powers), grid $u_j = 10^6r^j$, $\ln r = \ln(1+2\cdot10^{-4})$; $A = \langle Q\rangle$, $Q = \sum_{\chi\ne\chi_0}|\Delta_\chi|^2/(\delta x)$; SE from 8 blocks. $A/S_q - 1$ (first four columns) and $\rho = \langle K/K_{\rm samp}\rangle$ measured / target (last four), for $\delta = 0.1, 0.5, 1, 2$:

| $q$ | $\varphi$ | 0.1 | 0.5 | 1 | 2 | $\rho$: 0.1 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 2 | +0.047 | -0.022 | +0.013 | -0.004 | 0.1266 / 0.1207 | 0.0393 / 0.0406 | 0.0142 / 0.0140 | 0.0142 / 0.0143 |
| 4 | 2 | -0.025 | -0.027 | +0.009 | +0.056 | 0.1326 / 0.1376 | 0.0557 / 0.0575 | 0.0309 / 0.0308 | 0.0115 / 0.0109 |
| 5 | 4 | +0.011 | +0.003 | -0.008 | -0.011 | 0.1516 / 0.1498 | 0.0665 / 0.0666 | 0.0369 / 0.0372 | 0.0201 / 0.0204 |
| 7 | 6 | -0.007 | -0.029 | -0.003 | +0.005 | 0.1688 / 0.1693 | 0.0831 / 0.0855 | 0.0553 / 0.0556 | 0.0356 / 0.0353 |
| 8 | 4 | -0.038 | -0.030 | -0.016 | +0.006 | 0.1572 / 0.1638 | 0.0781 / 0.0806 | 0.0503 / 0.0512 | 0.0279 / 0.0276 |
| 12 | 4 | +0.011 | +0.000 | -0.001 | -0.017 | 0.1537 / 0.1525 | 0.0689 / 0.0694 | 0.0398 / 0.0400 | 0.0228 / 0.0232 |
| 15 | 8 | +0.007 | +0.023 | +0.012 | -0.013 | 0.1743 / 0.1728 | 0.0907 / 0.0888 | 0.0590 / 0.0586 | 0.0364 / 0.0368 |
| 16 | 8 | -0.003 | +0.029 | +0.022 | -0.017 | 0.1936 / 0.1945 | 0.1137 / 0.1104 | 0.0815 / 0.0801 | 0.0544 / 0.0554 |
| 24 | 8 | -0.012 | -0.007 | -0.036 | -0.037 | 0.1826 / 0.1849 | 0.1005 / 0.1008 | 0.0682 / 0.0705 | 0.0470 / 0.0487 |
| 420 | 96 | +0.005 | -0.006 | -0.017 | -0.013 | 0.2976 / 0.2963 | 0.2095 / 0.2113 | 0.1769 / 0.1803 | 0.1526 / 0.1546 |

Levels, e.g. $q = 420$: $A = 482.21 \pm 7.24,\ 340.76 \pm 5.31,\ 288.22 \pm 7.54,\ 249.32 \pm 9.40$ against $S_q = 479.68,\ 342.88,\ 293.26,\ 252.70$; $q = 24$, $\delta = 1$: $8.150\pm0.654$ against $8.453$. All 40 cells with SE are in r205.json.

Rules.
* **R1 (levels): passed.** $\max|A/S_q - 1| = 0.056$ ($q = 4$, $\delta = 2$; limit $0.10$); $q = 420$: $\le0.017$ (limit $0.05$); mean over the 40 cells $-0.0035$ (limit $\pm0.03$). For $q = 3,4,5,7$ this replicates fact 2072 on another grid and window; fresh for $8, 12, 15, 16, 24, 420$.
* **R2 (below sampling noise): passed.** All $320$ block means of $K/K_{\rm samp}$ are below $1$ (largest $0.349$, $q = 420$, $\delta = 0.1$); $\max|\rho/\text{target} - 1| = 0.058$ (limit $0.12$). The primes sit at $1.1\,\%$ ($q = 4$, $\delta = 2$) to $30\,\%$ ($q = 420$, $\delta = 0.1$) of the deficit of independent classes.
* **R3 (theta-version): passed.** $B/\text{target}$ for $\delta = 1, 2$: $q = 8$: $0.84, 0.88$; $12$: $1.08, 1.13$; $15$: $1.02, 0.93$; $16$: $0.77, 0.86$; $24$: $0.99, 1.01$; $420$: $0.97, 0.90$ (limits $0.5$–$1.5$). Exploratory cells: at $\delta = 1, 2$ the single-real-character moduli give $0.90$–$1.07$; at $\delta = 0.1$ the scatter is large as expected ($-0.22$ to $1.51$).
* **R4 (second-order formula): failed as registered, by a registration error; passes when evaluated stably (post hoc).** $|A_{kl}/A - 1|\le4.3\cdot10^{-4}$ in all cells (limit $0.01$): passed. The per-window bound $0.9\le Kn/Q\le1.1$ fails in 7 cells, all with $\varphi = 2$ ($q = 3$: $\delta = 0.5, 1, 2$; $q = 4$: all four): where the single $\Delta_\chi$ crosses zero, $\sum P_a\ln(\varphi P_a)$ is a difference of numbers of size $10^{-16}$ relative and the registered formula returns rounding noise (ratios from $-371$ to $61$). With $K = \tfrac1\varphi\sum[(1+e_a)\ln(1+e_a) - e_a]$ and the $196$ windows with $Q<10^{-6}\langle Q\rangle$ set aside, all 40 cells are inside $[0.9879, 1.0190]$ (extremes at $q = 420$, $\delta = 0.1$, where $\max|e_a| = 0.28$), and the theorem bounds of Lemma 1 hold in every window. The slip: a ratio rule on a statistic that vanishes.
* **C1 (control): passed.** Both replicates within the registered tolerance in all 40 cells; mean of the 80 readings $0.956$ (limit $1\pm0.10$); for $q = 420$: $1.00, 1.05, 1.07, 1.10$ and $0.98, 1.01, 1.05, 1.08$. The replicates are strongly correlated across cells (same labels, nested windows), so the $0.956$ is one or two effective draws.

Slips in the registration text (the targets were computed by the code and are not affected): $J = 34542$, not $34541$; $k = 2028$ and $5494$ for $\delta = 0.5$ and $2$, not $2027$ and $5493$. The check's tolerance was registered as $10^{-8}$; the agreement is $10^{-11}$.

Check ([r205_check.py](../r205_check.py), ALL PASS): $A$ and $A_{kl}$ on $x\in[10^6,10^7]$ from sympy primes, direct class sums and brute-force characters agree to $1.4\cdot10^{-11}$ and $3.3\cdot10^{-11}$ (40 cells); $S_q$ three ways to $3.4\cdot10^{-13}$; $\mathfrak D_{\chi_3}, \mathfrak D_{\chi_4}$ against the round-198 table; the prime count; Lemma 1(b) on random laws; Proposition 3(b),(c); Proposition 4(a),(b).

## 5. What the main session must check

1. Theorem E(i), the "$\Leftarrow$" step: the entire correction term in the Mellin transform of $\Delta_\chi$ and the claim that $(1+\delta)^s - 1$ has its zeros on $\Re s = 0$ only (so nothing can cancel a pole of $L'/L$ in the strip). Same for Theorem Z with $(2^s-1)(2^s-2)$.
2. Theorem E(iii) rests on fact 2050 section 5 (GRH, formal by fact 2047) and on "no Euler-factor correction"; the measurement at $q = 8, 12, 15, 16, 24, 420$ supports it to $1$–$4\,\%$, it does not prove it.
3. Proposition 2 is a proof at the level of "standard steps"; the variance bound and the piecewise-constant $z(n)$ should be written out before it is cited as a theorem.
4. Proposition 4(c): the hypothesis "$\int_1^x|F-1|y^{-1-\beta}dy\le1/(2|\rho|)$" is our formalisation of "the certificate pins $\psi(x)$"; decide whether it is the right one.
5. Literature: Cowan's paper was read by machine summary only; Diamond–Erdős, DMV, Zhang through secondary sources; the Möbius paragraph from memory. A prior-art gate on Theorem E(i) and $S_q(\delta)$ before any claim of novelty. Cowan's cumulative, unweighted statistic should be confronted with the cumulative analogue ($\sum_\chi\sum_\rho|\rho|^{-2}$ plus one unit per real character for the bias): derived in outline only, not tested.
6. R4's failure is numerical; confirm by rerunning `r205.py analyse` (needs the scratch file from `r205.py sieve`, 12 s).

## 6. Lesson

A maximum-entropy principle is a leading-order statement: it fixes the measure given the constraints, and both known instances (Hardy–Littlewood, Chowla) are of that kind. The zeros sit one order down, where the entropy deficit is a quadratic form in $\psi(x,\chi)$ with a positive floor. Asking entropy to exclude a zero is asking for the mean-square bound itself. What breaks the circle, if anything, is an *independent* positivity: the assumption to attack next is not "entropy is maximal" but "the constraint is exact" (Proposition 3: the zeros live in the constraint operator; Beurling systems lose them when exactness is lost), i.e. inequalities that use $N(x) = \lfloor x\rfloor$ exactly, as the lattice inequalities of the reading note [ALPOGE_ZETA_22DEC.md](../reading/ALPOGE_ZETA_22DEC.md) do, and not statistics of the solution.
