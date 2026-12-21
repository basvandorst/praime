# Degree 1: the exact statement, what is proved, and the gap (21 December 2026)

Scope: the Riemann datum (one factor $\Gamma_R(s)$, a simple pole, positive weights) of [bootstrap.md](bootstrap.md), section 2. This note fixes the statement "the smallest conductor is 1, and only the primes reach it", splits it into its two halves, proves the elementary half and the reduction between the halves, and locates the remaining gap in the proofs already in the repo. Nothing here is committed as a new theorem beyond Lemmas 1 to 3; each label says what the step is.

Notation (as in section 2 and [theory/proofs.txt](theory/proofs.txt)). A prime measure $\nu$ is a positive Radon measure on $(1,\infty)$ with $\nu((1,X]) < \infty$ for every $X$; a system $P$ is a prime measure with integer masses at isolated points. Test functions $f \in C_c^\infty(-L/2, L/2)$, $g = f * \tilde f$, $g(0) = \|f\|^2$. The form at conductor $q$ is

$$Q_{\nu,q}(f) = W(g) + (\log q)\, g(0) - \int c_g(x)\, d\nu(x), \qquad c_g(x) = \sum_{k \ge 1} \log x \cdot x^{-k/2} \cdot 2 g(k \log x),$$

with $W(g) = 2\int g(w)\cosh(w/2)\,dw + A_0(g)$ the pole and Gamma part. $\lambda_{\min}(\nu; q, L)$ is the infimum of $Q_{\nu,q}(f)/\|f\|^2$ over $f$ supported in $[-L/2, L/2]$. Feasible at $q$: $\lambda_{\min}(\nu; q, L) \ge 0$ for every $L$. Conductor shift (section 2, exact): $\lambda_{\min}(\nu; q, L) = \lambda_{\min}(\nu; 1, L) + \log q$. So $\nu$ is feasible at $q$ if and only if $\log q \ge -\inf_L \lambda_{\min}(\nu; 1, L)$, and feasibility at $q$ implies feasibility at every $q' \ge q$.

## 1. The statement, in two halves

**Statement D1 (degree 1, integer version).** Under RH:

- (a) no system is feasible at any conductor $q < 1$;
- (b) the primes are the only system feasible at $q = 1$.

**Statement D1$'$ (measure version).** The same with "prime measure" in place of "system". D1$'$(a) is the same statement as D1(a) with measures; D1$'$(b) says the von Mangoldt measure $\sum_p \delta_p$ (masses 1 at the primes; prime powers are produced by the $k$-sum in $c_g$) is the only feasible prime measure at $q = 1$.

Implications: D1$'$(b) $\Rightarrow$ D1(b) and D1$'$(a) $\Rightarrow$ D1(a) trivially. The two halves are not independent: by Lemma 2 below, (b) implies (a) in both versions. The repo text in section 5e ("global uniqueness in the convex version, together with no positive measure below conductor 1, is equivalent to $\lambda^*(L) \to 0$") is therefore one-sided: $\lambda^*(L) \to 0$ is equivalent to D1$'$(a) alone ([theory/convex/convex_limit.md](theory/convex/convex_limit.md), Theorem 2.3(c)), and D1$'$(b) is the stronger statement that implies it.

"Under RH" is needed in both halves: without RH the primes are not feasible at any conductor (proofs.txt, Lemma 2), and then (b) as stated is false while "no system is feasible at all" is the open question of Theorem C there.

## 2. The primes' own conductor is exactly 1 (PROVED under RH)

**Lemma 1.** Assume RH. Let $c_L = \lambda_{\min}(\text{primes}; 1, L)$. Then $c_L \ge 0$, $c_L$ is non-increasing in $L$, and $c_L \to 0$ as $L \to \infty$. Consequently the primes are feasible at $q$ if and only if $q \ge 1$: at support $L$ they admit exactly the conductors $q \ge e^{-c_L} < 1$, and the infimum over all supports is $q = 1$.

Proof. By the Weil explicit formula (proofs.txt, K2) and RH, $Q_{\text{primes},1}(f) = \sum_\gamma |\hat f(\gamma)|^2$ over the ordinates $\gamma$ of the zeros, with multiplicity. So $c_L \ge 0$, and $c_L$ is non-increasing because the class of test functions grows with $L$. For the limit fix $\varphi \in C_c^\infty(-1/2, 1/2)$, $\varphi \ne 0$, and put $f_T(u) = \varphi(u/T)$, supported in $(-T/2, T/2)$, $\|f_T\|^2 = T\|\varphi\|^2$, $\hat f_T(t) = T\hat\varphi(Tt)$. Since $|\hat\varphi(t)| \le C(1+|t|)^{-1}$ and every $|\gamma| \ge \gamma_1 = 14.13\ldots$,

$$\frac{\sum_\gamma |\hat f_T(\gamma)|^2}{\|f_T\|^2} \le \frac{T^2 C^2 \sum_\gamma (T\gamma)^{-2}}{T\|\varphi\|^2} = \frac{C^2}{T\|\varphi\|^2} \sum_\gamma \gamma^{-2} \to 0,$$

the last sum converging because $N(T) = O(T\log T)$. So $c_T \to 0$. The statement about conductors is the conductor shift. $\square$

(With $\varphi$ of faster Fourier decay the same argument gives $c_L = O_N(L^{-N})$ for every $N$; the measured decay is much faster, see below.)

Computed ([weil.py](weil.py), Fourier basis $|k| \le 24$, 30 digits, [degree1_primes_only_out.txt](degree1_primes_only_out.txt); each value is a Rayleigh–Ritz upper bound for $c_L$, and $c_L \ge 0$ under RH):

| $X = e^L$ | 2 | 2.5 | 3 | 4 | 5 | 6 | 8 |
|---|---|---|---|---|---|---|---|
| $c_L \le$ | $1.3\cdot 10^{-3}$ | $1.1\cdot 10^{-5}$ | $6.3\cdot 10^{-8}$ | $1.0\cdot 10^{-12}$ | $1.4\cdot 10^{-17}$ | $1.3\cdot 10^{-22}$ | $< 10^{-28}$ (rounding floor) |

The value at $X = 3$ agrees with the $5.7\cdot 10^{-8}$ of section 5d (finer basis there). At $X = 2$ no prime enters (first prime power at the boundary) and the value is the smallest eigenvalue of the pole-and-Gamma operator alone, positive as Connes–Consani proved for support $[2^{-1/2}, 2^{1/2}]$. Beyond $X = 4$ several eigenvalues are tiny at once (five below $10^{-10}$ at $X = 8$); this is the near-degenerate low end of the "prolate" spectrum, not a single soft mode.

Comparison: the convex optimum $\lambda^*(L)$ of section 5e, $3.2\cdot 10^{-5}$, $1.6\cdot 10^{-6}$, $10^{-7}$ at $X = 3, 4, 5$, is far above $c_L$. So the measure that is hardest to push below conductor 1 is not the primes at any finite support; the primes become extremal only in the limit.

## 3. (b) implies (a) (PROVED, elementary)

**Lemma 2.** Assume RH. If the primes are the only system (prime measure) feasible at $q = 1$, then no system (prime measure) is feasible at any $q < 1$.

Proof. Feasible at $q < 1$ means $\lambda_{\min}(\nu; 1, L) \ge -\log q > 0$ for every $L$, so $\nu$ is feasible at $q = 1$, so $\nu$ is the primes by hypothesis. But $\inf_L \lambda_{\min}(\text{primes}; 1, L) = 0$ by Lemma 1, a contradiction. $\square$

**Corollary.** D1$'$(b) $\Rightarrow$ D1$'$(a) $\Leftrightarrow$ $\lim_L \lambda^*(L) = 0$ $\Leftarrow$ Johns, Part II, Theorem 1 (the last step is Corollary 3.2 of convex_limit.md; Theorem 1 itself rests on inputs not refereed there). D1(b) $\Rightarrow$ D1(a) likewise. No implication runs from (a) to (b): (a) is a statement about the archimedean datum alone (the primes enter only through RH in its proof), (b) is a rigidity statement about the Euler product.

**Lemma 3 (what a system below conductor 1 would be).** If $\nu$ is feasible at $q = e^{-c} < 1$, then its spectrum (Bochner–Schwartz measure $\mu_\nu$ of the form at $q = 1$, proofs.txt K1) satisfies $\mu_\nu \ge (c/2\pi)\,dt$. So $\mu_\nu$ has an absolutely continuous part of density at least $c/2\pi$ everywhere; in particular it is not purely atomic, and $\zeta_\nu$ has no functional equation of Riemann's shape (that would make the spectrum atomic; Lemma G of [theory/global/global.md](theory/global/global.md) excludes it anyway).

Proof. $Q_{\nu,1}(f) - c\|f\|^2 \ge 0$ for all $f$, so $Q_{\nu,1} - c\,\delta_0$ is positive definite, its Bochner–Schwartz measure $\mu'$ is $\ge 0$, and $\mu_\nu = \mu' + (c/2\pi)\,dt$ since $\|f\|^2 = \int |\hat f|^2\,dt/2\pi$. $\square$

Lemma 3 says where a counterexample to (a) must live: the class G1 of global.md, section 7, or a G2/G3 system whose $\Xi_\nu'/\Xi_\nu$ has real part $\ge c/2$ on the whole critical line (then the absolutely continuous density $(1/\pi)\,\mathrm{Re}\,\Xi_\nu'/\Xi_\nu(1/2+it)$ carries the mass). Nothing in the repo excludes that case directly; it is excluded only through Johns' Theorem 1 (if its inputs hold).

## 4. Where the proof of (b) stands

Everything proved for (b) is in [theory/proofs.txt](theory/proofs.txt) and [theory/global/global.md](theory/global/global.md); the list, in the order a proof would use it:

1. Feasible $\Leftrightarrow$ $\Xi_\nu'/\Xi_\nu$ continues to $\mathrm{Re}\,s > 1/2$ with non-negative real part (Herglotz form, global.md Theorem 1). Gives $\psi_\nu(x) \sim x$, no zeros of $\zeta_\nu$ right of the line.
2. Theorem A (antichain): two feasible systems with comparable spectra are equal. So a second feasible system drops at least one zeta zero from its spectrum.
3. Theorem C: a thin change of the primes ($\sum_{x \in S,\, x \le X} \log x/\sqrt x = o(\log X)$) is never feasible unless it is empty. A second feasible system differs from the primes in about $\sqrt X/\log X$ points up to $X$ at least.
4. Lemma G and Theorem E: a functional equation, or a one-sided polynomial growth comparison of $\Lambda_\nu(1-s)$ against $\Lambda_\nu(s)$ on a half-plane $\mathrm{Re}\,s \ge c' \in (1,3)$, forces $\zeta_\nu = \zeta$. Corollary F: feasible with $\Xi_\nu$ entire of finite order and finitely many zeros off the line $\Rightarrow$ primes.
5. The gap (global.md, section 7): (G1) no continuation of finite order; (G2) entire of finite order with a positive density of zeros left of the line at bounded distance; (G3) finite order with poles (missing trivial zeros). Nothing in these proofs uses integrality of the masses, so the same gap stands for D1$'$(b).

What this note adds to the map:

- (b) is strictly the stronger half; (a) is the half with a claimed proof in print. A referee of Johns II, sections 4, 5(b), 7 and the four computer-assisted inputs would settle (a) (open point 1 of bootstrap.md section 7); it would not touch (b).
- Under (a), every feasible system is extremal: $\inf_L \lambda_{\min}(\nu; 1, L) = 0$. By the Theorem A identity (windowed averages of $\mu_\nu$ with windows $|\hat\psi|^2$, $\psi$ supported in $(-a/2, a/2)$, $a = \log\min(x_1, 2)$, are those of the zeta zeros), every feasible spectrum shares the zeros' hole below $\gamma_1$ up to the small leakage $c_a$ of the table, and admits a sequence of near-null vectors. A proof of (b) along this line would have to show that near-null vectors together with a positive Euler product force the spectrum to be atomic with integer masses (then item 5 of global.md section 5d finishes). Not attempted here; it is a reformulation of G1, not a way around it.
- The one quantity that distinguishes the two halves numerically is the ratio $\lambda^*(L)/c_L$: $5\cdot 10^{2}$, $1.6\cdot 10^{6}$, $7\cdot 10^{9}$ at $X = 3, 4, 5$. (a) is about $\lambda^* \to 0$ (slow, polynomial in the truncation lemma, $\le 194/M^2$ given Johns); the primes' own margin $c_L$ vanishes super-exponentially. A second feasible measure, if it exists, has margin between the two.

Labels: Lemmas 1 to 3 and the Corollary PROVED (Lemma 1 and 2 under RH; Lemma 3 unconditional); the table COMPUTED (upper bounds, one code, float-free mpmath at 30 digits, no interval arithmetic); the last three bullets are reading, not results.
