# The two layers of the primes: the sieve layer as a theorem, and a registered search for a third layer (round 199, 22 Dec 2026)

Registration: [round199.txt](../../../data/study/preregister/round199.txt). Code: [r199.py](../r199.py), check [r199_check.py](../r199_check.py), results [r199.json](../../../data/study/r199.json).

Status: **pass** (all 12 registered readings within $|z| \le 2.0$; no third layer at the registered precision; the two-layer prediction $r = 0$ at this precision holds). Sections 1–4 were written before the run; the far-field check of section 4.3 was run after the registration and before the main statistics (it does not use the primes).

## 0. The claim (hypothesis H-D)

After 195 pre-registered rounds, every *local* statistic of the primes that this study measured (gaps, their classes, cumulants of counts in short intervals, information constants, k-th neighbours, non-abelian labels) is given by the Hardy–Littlewood correlation functions $\mathfrak S(B)/\ln^k x$ (layer 1), and round 196 showed that the *macroscopic* variance of $\psi$ in $(x, (1+\delta)x]$ is given by the zeros of $\zeta$ with corners the sieve cannot produce (layer 2). H-D says:

1. Layer 1 is a theorem about a product measure: $\mathfrak S(B)$ *is* the $k$-point function of the measure in which the residues $n \bmod p$ are independent and uniform, "prime" meaning "no residue $0$", normalised by the density (section 1). The Hardy–Littlewood conjecture is then the single statement "the primes have the local correlation functions of that measure".
2. Layer 2 is the explicit formula.
3. There is no third layer: no statistic of the primes carries information beyond the two.

Section 1 proves (1) in the precise sense below, including the maximum-entropy reading. Section 2 says what is classical (almost everything) and what is a formulation of ours. Sections 3–6 register, derive and run one test of (3).

## 1. Layer 1 as a theorem

### 1.1 The product measure

Fix $z \ge 2$ and let $P_z = \prod_{p \le z} p$. For $n \in \mathbb Z$ write $r_z(n) = (n \bmod p)_{p \le z} \in \Omega_z = \prod_{p \le z} \mathbb Z/p$.

**Lemma 1 (Chinese remainder theorem as independence).** Under the uniform measure $\mu_z$ on $\mathbb Z/P_z$, the coordinates $n \bmod p$, $p \le z$, are independent and each is uniform on $\mathbb Z/p$; that is, $r_z$ pushes $\mu_z$ forward to the product of the uniform measures on the $\mathbb Z/p$.

*Proof.* $r_z$ is a bijection $\mathbb Z/P_z \to \Omega_z$ (CRT); the push-forward of the counting measure under a bijection is the counting measure, which on a product of finite sets is the product of the counting measures. $\square$

**Lemma 2 (maximum entropy).** Among all probability measures on $\Omega_z$ whose marginals on every $\mathbb Z/p$ are uniform, the product measure is the unique measure of maximal Shannon entropy, and its entropy is $\ln P_z = \sum_{p \le z} \ln p$.

*Proof.* Subadditivity: $H(\nu) \le \sum_p H(\nu_p) = \sum_p \ln p$, with equality if and only if $\nu$ is the product of its marginals (the mutual information between the coordinates is $\sum_p H(\nu_p) - H(\nu) \ge 0$, zero exactly for the product). $\square$

So the uniform measure on a period $P_z$ of the integers is the *maximum-entropy* measure on residue vectors given only the congruence constraints "each residue $n \bmod p$ is equidistributed". This is the sense in which the sieve layer is "the most random thing compatible with the congruences".

### 1.2 The k-point functions

Let $A_z(n) = \prod_{p \le z} [n \not\equiv 0 \ (p)]$ be the indicator of the $z$-rough numbers and $W(z) = \prod_{p \le z}(1 - 1/p)$ its density (its mean under $\mu_z$). For a finite set $B = \{b_1, \ldots, b_k\} \subset \mathbb Z$ of distinct integers let $\nu_p(B) = |B \bmod p|$ be the number of residue classes mod $p$ that $B$ occupies, and define the *normalised $k$-point function*

$$\mathfrak S_z(B) = \frac{\mathbb E_{\mu_z}\bigl[\prod_{i=1}^k A_z(n + b_i)\bigr]}{W(z)^k}.$$

**Theorem 1 (exact product formula).** For every $z$ and every $B$,

$$\mathfrak S_z(B) = \prod_{p \le z} \frac{1 - \nu_p(B)/p}{(1 - 1/p)^k}.$$

*Proof.* By Lemma 1 the factors $\prod_i [n + b_i \not\equiv 0 \ (p)]$ for different $p$ are independent functions of the independent coordinates $n \bmod p$, so the expectation of the product over $p$ is the product of the expectations over $p$. For one $p$, $n + b_i \not\equiv 0$ for all $i$ means $n \bmod p$ avoids the $\nu_p(B)$ classes $-b_i \bmod p$: probability $1 - \nu_p(B)/p$. Divide by $W(z)^k = \prod_p (1 - 1/p)^k$. $\square$

**Theorem 2 (the limit is the Hardy–Littlewood singular series).** For every $B$ the limit $\lim_{z \to \infty} \mathfrak S_z(B)$ exists and equals

$$\mathfrak S(B) = \prod_{p} \frac{1 - \nu_p(B)/p}{(1 - 1/p)^k},$$

the singular series of Hardy and Littlewood (1923) for the tuple $B$. The product converges absolutely: for $p > \max_{i \ne j}|b_i - b_j|$ one has $\nu_p(B) = k$ and $\frac{1 - k/p}{(1 - 1/p)^k} = 1 - \binom{k}{2}p^{-2} + O(p^{-3})$.

*Proof.* The partial products of an absolutely convergent product converge. $\square$

**Corollary (configurations by inclusion–exclusion).** For disjoint finite sets $B$ (to be "prime") and $Q$ (to be "composite"), the $\mu_z$-probability of the configuration, normalised by $W(z)^{|B|}$, is
$$\frac{\mathbb P_{\mu_z}\bigl(A_z = 1 \text{ on } n + B,\ A_z = 0 \text{ on } n + Q\bigr)}{W(z)^{|B|}} = \sum_{T \subseteq Q} (-1)^{|T|}\, W(z)^{|T|}\, \mathfrak S_z(B \cup T),$$
so *all* finite-dimensional distributions of the field $A_z$ are determined by the $k$-point functions of Theorem 1, and in the limit by $\mathfrak S$. The gap law, the count distributions in short intervals, the residue-class chains and the cumulants of rounds 1–195 are instances of this formula with $W(z)$ replaced by $1/\ln x$ (this replacement is the content of the Hardy–Littlewood conjecture, see 1.3, and is where "layer 1" stops being a theorem about $\mu_z$ and becomes a statement about the primes).

### 1.3 The exact sense of the limit, and what the primes have to do with it

Theorem 1 is a statement about $\mu_z$ for each finite $z$: a periodic, deterministic object. Two different limits are in play.

* **The correlation functions converge** (Theorem 2): for each fixed $B$, $\mathfrak S_z(B) \to \mathfrak S(B)$. This is the only limit needed to identify the singular series as a $k$-point function.
* **The field does not converge to a point process with density $1/\ln x$.** $W(z) \to 0$ as $z \to \infty$, and for a fixed $z$ the rough numbers near $x$ have density $W(z) = e^{-\gamma}(1 + o(1))/\ln z$ (Mertens), which equals $1/\ln x$ at $z = x^{e^{-\gamma}} = x^{0.5615\ldots}$, not at $z = \sqrt x$. This is Granville's observation (1995): the model that matches the primes' density and their local correlations stops the sieve at $z = x^{e^{-\gamma}}$, and the $k$-point functions of that model are $\mathfrak S_z(B)$ with this $z$, which differ from $\mathfrak S(B)$ by the tail $\prod_{p > z}$, i.e. by a factor $1 + O(k^2/(z \ln z))$ for $|B| < z$. The Banks–Ford–Tao model (2019) randomises the sieved residue class per prime and keeps this structure.

**Layer 1, stated.** *The primes near $x$ have the local correlation functions of $\mu_z$, normalised to density $1/\ln x$*: for every finite $B$,
$$\frac{1}{X}\sum_{n \le X} \prod_{i} \Lambda(n + b_i) \to \mathfrak S(B) \qquad (X \to \infty),$$
which is the Hardy–Littlewood prime $k$-tuple conjecture in its weighted form. Nothing in Theorems 1–2 proves it; what the theorems prove is that the right-hand side is not an ad-hoc Euler product but the $k$-point function of the maximum-entropy measure given the congruences (Lemma 2 and Theorem 1). All of rounds 1–195 test consequences of this one statement through the Corollary.

### 1.4 A remark on the normalisation and the sieve's "second-order" terms

The sums over $B$ of $\mathfrak S(B) - 1$ that carry the second-order terms of this study (the $-\tfrac12 \ln H$ of Montgomery–Soundararajan, the Lambert-series constants of rounds 194–195, the conductor law of round 192) are properties of the limit object $\mathfrak S$ alone. For finite $z$ the same sums are truncated at $z$: for example $\sum_{d \le L}(\mathfrak S_z(d) - 1)$ is periodic in $L$ with period $P_z$ and has mean $0$ over a period (the mean of a normalised $2$-point function over the second point is $1$ exactly), so the $-\tfrac12 \ln L$ is a statement about the regime $L \ll z$, i.e. about correlations at distances well inside the sieve range. This is why the sieve law extrapolated to $L = \delta x$ fails (round 196): at distances comparable to $x$ the sieve has no information, and the zeros take over.

## 2. What is classical, what is ours

* Lemma 1 is the Chinese remainder theorem read probabilistically; it is the basis of the Kubilius model (Kubilius 1964; Kac 1959 for the additive functions; Tenenbaum, *Introduction to analytic and probabilistic number theory*, ch. III.6).
* That the singular series is the product of local factors $\prod_p \frac{1 - \nu_p/p}{(1 - 1/p)^k}$, each the probability of avoiding the class $0$ at $p$ relative to independent trials, is in Hardy–Littlewood (1923, *Partitio numerorum III*, where it arises from the circle method), is made into the heuristic derivation of the conjecture by Pólya (1959, *Heuristic reasoning in the theory of numbers*, twin primes), and is the standard textbook derivation: Soundararajan, *The distribution of prime numbers* (NATO School Montréal 2005, arXiv math/0606408, lecture 1: the Cramér model, its local failure, and the Hardy–Littlewood correction as the product of local densities; Gallagher's theorem that the two models agree on average); Tao, blog post *The prime tuples conjecture, sieve theory, and the work of Goldston–Pintz–Yıldırım, Motohashi–Pintz, and Zhang* (3 June 2013), where $\mathfrak S$ is defined through exactly the counts $\nu_p(B)$; Granville, *Harald Cramér and the distribution of prime numbers* (Scand. Actuarial J. 1995), who stops the sieve at $z = x^{e^{-\gamma}}$ and shows that this model satisfies the Hardy–Littlewood asymptotics; Banks–Ford–Tao, *Large prime gaps and probabilistic models* (Invent. Math. 2023), the random-residue sieve model.
* Lemma 2 is Shannon's subadditivity; we did not find the *maximum-entropy* wording for the Cramér–Kubilius layer in print (searches for "maximum entropy" with Cramér model / singular series / prime tuples on 22 Dec 2026 returned nothing; Blank, arXiv 2403.04490, measures the entropy of the prime sequence itself, a different question). It is a one-line reformulation, not a new fact; we claim only the formulation and its use: it makes "the sieve layer is the most random process compatible with the congruences" a theorem rather than a slogan, and it says precisely what a "third layer" would be: a dependence between $n \bmod p$'s that is not forced by the marginals, or a correlation across distances where $\mu_z$ carries no information.
* The division of the primes' statistics into exactly two layers with nothing in between, and the registered test for the third, are ours (this round).

## 3. The registered test

A third layer would be information shared by a local statistic and a macroscopic one that neither layer forces. Layer 1 fixes the local statistics; layer 2 fixes the macroscopic errors $\Delta$; the two-layer principle predicts that their correlation is the *boundary term* that layer 1 itself forces (section 4), which is of relative size $1/\sqrt x$, i.e. zero at the precision of the test.

Data: every prime $p \in [10^7, 10^9)$ ($N = 50{,}182{,}955$). Far window, buffered so that it does not touch the local configuration: $M(p) = \psi(1.3p) - \psi(1.1p) - 0.2p$ (prime powers included; the buffer $0.1p$ is $10^6$–$10^8$ integers, the local statistics live within $2000$). Local statistics at $p$: A the gap $g$ after $p$; B the class $[6 \mid g]$; C the count $N_H$ of primes in $(p, p + 2000]$; D the parity $(-1)^{N_H}$. Standardised in bins of $\log_{10} p$ of width $0.1$; $r = \frac1n \sum \tilde L \tilde M$ per decade and pooled; the null standard error from 200 cyclic shifts of $\tilde L$ against $\tilde M$ by multiples of $20{,}000$ primes (this keeps every autocorrelation of $L$ and of $M$ and only breaks their alignment). Pass: $|z| < 3$ pooled (4 readings), $|z| < 3.5$ per decade (8 readings).

## 4. The two-layer prediction

### 4.1 Layer 2: the size of $M$

Under RH and simple zeros, the mean over $\ln x$ of $M(x)^2/x$ is $\sum_\rho \bigl|\frac{1.3^\rho - 1.1^\rho}{\rho}\bigr|^2$ (the identity of fact 2050 with $(1+\delta)^s - 1$ replaced by $1.3^s - 1.1^s$; same proof). From the 40,000 zeros: $0.13336$, so $\mathrm{Var}\,M \approx 0.2\,\mathfrak D_{\rm buf}\,x$ with $\mathfrak D_{\rm buf} = 0.667$ (tail above $\gamma = 33{,}190$ about $+0.003$): $\mathrm{sd}\,M = 3{,}660$ at $x = 10^8$ and $11{,}600$ at $10^9$.

### 4.2 Layer 1: the far field of a local configuration (heuristic of Hardy–Littlewood type)

Let a prime stand at $p$ and let $W = (p + a, p + b]$ be a window with $a \to \infty$, $b/a$ fixed. Under layer 1, $\mathbb E[\psi(W) - |W| \mid p \text{ prime}] = \sum_{d \in (a, b]} (\mathfrak S(\{0, d\}) - 1) + o(1)$, and by Montgomery–Soundararajan $\sum_{d \le L} \mathfrak S(\{0,d\}) = L - \tfrac12 \ln L + O(1)$, so

$$\text{charge of a prime on } W: \quad -\tfrac12 \ln (b/a).$$

A number $m$ conditioned *composite* has the opposite charge scaled by the odds: $\mathbb P(n \in \mathcal P \mid m \notin \mathcal P) - \mathbb P(n \in \mathcal P) = -\frac{\mathbb P(m \in \mathcal P)}{1 - \mathbb P(m \in \mathcal P)}\bigl(\mathbb P(n \in \mathcal P \mid m \in \mathcal P) - \mathbb P(n \in \mathcal P)\bigr)$, so its charge is $+\tfrac12 \ln(b/a)\, \pi_m/(1 - \pi_m)$ with $\pi_m$ the local probability of $m$ ($1/\ln x$ on average).

**Far fields add** (the step that makes this a heuristic): for a configuration $C$ with primes $B$ and composites $Q$, inclusion–exclusion over $Q$ (Corollary of 1.2) gives $\mathbb E[\psi(W) - |W| \mid C] = \sum_{T \subseteq Q} (-1)^{|T|} \mathbb P(B \cup T) F(B \cup T)/\mathbb P(C)$ with $F$ the far field of the set $B \cup T$; if $F(B \cup T) = -\tfrac12 \ln(b/a)\,(|B| + |T|) + o(1)$, i.e. if the far field of a set is the sum of the far fields of its points, then
$$\mathbb E[\psi(W) - |W| \mid C] = -\tfrac12 \ln\frac{b}{a}\Bigl[\,|B| - \sum_{m \in Q} \frac{\pi_m}{1 - \pi_m}\Bigr] + o(1).$$
Additivity holds for the leading $\ln(b/a)$ term because $\mathfrak S(B \cup \{n\})/\mathfrak S(B) - 1$ is, prime by prime, a sum of terms each depending on one difference $n - b_i$ plus products of such terms, and the products average out over $n$ at the next order (checked numerically on the exact triple singular series in 4.3: the far field of a pair $\{0, g\}$ is $-\ln(b/a)$ for $g = 2, 6, 30, 210$).

**Consequences for the registered statistics** ($b/a = 3$, $\ln 3 = 1.0986$; $\lambda = \ln p$):

* A, the gap $g$ after $p$: primes at $p$ and $p + g$, $g - 1$ composites between: $\mathbb E[M \mid g] = \tfrac{\ln 3}{2}\bigl[-2 + \tfrac{g-1}{\lambda - 1}\bigr]$. Sum rule: the Palm mean of $g$ is $\lambda$, so the mean over $g$ is $-\tfrac{\ln 3}{2}$, the charge of the one prime $p$ (the second prime's charge is paid for by the composites before it). Slope $\tfrac{\ln 3}{2(\lambda - 1)} = 0.029$ at $10^8$; $\mathrm{Cov}(g, M) = $ slope $\times \mathrm{Var}\, g$; $r_A = \tfrac{\ln 3}{2(\lambda-1)}\tfrac{\mathrm{sd}\,g}{\mathrm{sd}\,M} = +1.6\cdot10^{-4}$ at $10^8$, $+5\cdot10^{-5}$ at $10^9$, pooled about $+7\cdot10^{-5}$.
* C, the count $N_H$ in $(p, p+H]$: $\mathbb E[M \mid N_H] = -\tfrac{\ln 3}{2}\bigl(1 + \tfrac{1}{\lambda - 1}\bigr)(N_H - H/\lambda)$, slope $-0.58$ per prime; with $\mathrm{Var}\,N_H = \tfrac{H}{\lambda^2}(\ln\tfrac{p}{H} + 1 - \gamma - \ln 2\pi) = 55$ (Montgomery–Soundararajan): $r_C = -1.2\cdot10^{-3}$ at $10^8$, $-3.7\cdot10^{-4}$ at $10^9$, pooled about $-5\cdot10^{-4}$.
* B and D: no first-order term (parity carries no density; the class carries density only through the mean gap of the class, $r_B$ below $10^{-5}$).

Expected standard errors: $1/\sqrt n = 1.4\cdot10^{-4}$ for A and B (independent gaps), about $\sqrt{H/\lambda}/\sqrt n = 1.4\cdot10^{-3}$ for C and D (the windows overlap over $\approx 100$ primes). Every two-layer value is within one standard error of zero. The test therefore reads: **under the two-layer principle $r = 0$ at this precision**; a correlation of $|r| \ge 4.3\cdot10^{-4}$ (A, B) or $\ge 4\cdot10^{-3}$ (C, D) is seen at $3$ SE and would be a third layer, unless a larger layer-1 boundary term is found. A third layer that is not a boundary effect would also not shrink from the first decade to the second.

### 4.3 Numerical check of the far-field step on the exact singular series

With sharp edges the sums fluctuate at $O(1)$ (the parity of $d$ alone moves $\sum_{d \le L}(\mathfrak S(d) - 1)$ by $1.3$ at every step): $\sum_{A < d \le 3A}(\mathfrak S(d) - 1) = -0.134$ at $A = 2\cdot10^4$ and $+0.426$ at $10^5$ against $-\tfrac12\ln 3 = -0.549$. This is why the far field must be read with a smooth window; the primes' own far window $(1.1p, 1.3p]$ is sharp for each $p$ but its edges are averaged over $5\cdot10^7$ values of $p$. With the cosine window $\phi$ (ramps on $[0.8, 1.2]$ and $[2.6, 3.4]$, target $-\tfrac12\int \phi(t)\,dt/t = -0.5504$ for one point, twice that for two):

| | $A = 2\cdot10^4$ | $A = 10^5$ | target |
|---|---|---|---|
| one prime: $\sum_d \phi(d/A)(\mathfrak S(d) - 1)$ | $-0.5493$ | $-0.5441$ | $-0.5504$ |
| pair $\{0, 2\}$: $\sum_d \phi(d/A)(\mathfrak S(0,2,d)/\mathfrak S(2) - 1)$ | $-1.0957$ | $-1.0747$ | $-1.1007$ |
| pair $\{0, 6\}$ | $-1.0934$ | $-1.0860$ | $-1.1007$ |
| pair $\{0, 30\}$ | $-1.0951$ | $-1.0920$ | $-1.1007$ |
| pair $\{0, 210\}$ | $-1.1019$ | $-1.0890$ | $-1.1007$ |

The far field of a pair is the sum of two single far fields to $1$–$2.5\,\%$, independent of the pair's distance $g$ (exact singular series: $\mathfrak S(0, g, d) = \prod_p (1 - \nu_p/p)/(1 - 1/p)^3$ with $\nu_p$ the number of distinct residues of $0, g, d$ mod $p$, $C_3 = \prod_{p \ge 5}(1 - 3/p)/(1 - 1/p)^3 = 0.63517$). Additivity, the step that made section 4.2 a heuristic, holds at the leading order for $k = 2$ (computed; the $k = 1$ row is Montgomery–Soundararajan's theorem in smoothed form).

## 5. Controls

Injection: $\tilde M' = \tilde M + 10^{-3}\tilde L_A$ must return $r_A = 10^{-3} \pm$ SE through the same code. Variance reading: $\mathrm{Var}\,M/(0.2\,x)$ per decade against $\mathfrak D_{\rm buf} = 0.667$ (the prime-weighted mean over $x$ keeps part of the finite-window cross terms; expected within 5 %). Slopes $b_A$, $b_C$ against the far-field values (the SE of the slopes, about $0.5$ and $3$, only bounds them).

## 6. Results

All 12 registered readings pass. Shift-test standard errors in brackets.

| statistic | $[10^7, 10^8)$ | $[10^8, 10^9)$ | pooled |
|---|---|---|---|
| A: gap $g$ after $p$ | $-7.77\cdot10^{-4}$ ($3.89\cdot10^{-4}$, $z = -2.00$) | $-6.72\cdot10^{-4}$ ($4.94\cdot10^{-4}$, $z = -1.36$) | $-6.83\cdot10^{-4}$ ($4.43\cdot10^{-4}$, $z = -1.54$) |
| B: class $[6 \mid g]$ | $-1.53\cdot10^{-4}$ ($4.53\cdot10^{-4}$, $z = -0.34$) | $-1.12\cdot10^{-4}$ ($1.26\cdot10^{-4}$, $z = -0.89$) | $-1.16\cdot10^{-4}$ ($1.27\cdot10^{-4}$, $z = -0.92$) |
| C: count $N_H$, $H = 2000$ | $+101.13\cdot10^{-4}$ ($50.47\cdot10^{-4}$, $z = +2.00$) | $+75.10\cdot10^{-4}$ ($56.26\cdot10^{-4}$, $z = +1.33$) | $+77.75\cdot10^{-4}$ ($50.26\cdot10^{-4}$, $z = +1.55$) |
| D: parity $(-1)^{N_H}$ | $+0.68\cdot10^{-4}$ ($3.41\cdot10^{-4}$, $z = +0.20$) | $+0.24\cdot10^{-4}$ ($1.13\cdot10^{-4}$, $z = +0.21$) | $+0.28\cdot10^{-4}$ ($1.05\cdot10^{-4}$, $z = +0.27$) |
| A2 (post hoc): $g/\ln p$ | $-1.24\cdot10^{-4}$ ($1.92\cdot10^{-4}$, $z = -0.64$) | $-0.03\cdot10^{-4}$ ($0.51\cdot10^{-4}$, $z = -0.06$) | $-0.15\cdot10^{-4}$ ($0.48\cdot10^{-4}$, $z = -0.32$) |
| C2 (post hoc): $N_H \ln p/H$ | $+19.82\cdot10^{-4}$ ($24.53\cdot10^{-4}$, $z = +0.81$) | $-0.28\cdot10^{-4}$ ($6.15\cdot10^{-4}$, $z = -0.05$) | $+1.76\cdot10^{-4}$ ($5.87\cdot10^{-4}$, $z = +0.30$) |

*Pass.* Pooled: $z_A = -1.54$, $z_B = -0.92$, $z_C = +1.55$, $z_D = +0.27$ (rule $|z| < 3$); per decade the largest is $|z| = 2.0$ (rule $3.5$). Checked by [r199_check.py](../r199_check.py): own sieve to $1.33\cdot10^8$, raw $g$, $N_H$ exactly equal and $M$ to $1.1\cdot10^{-5}$ for the first $10^6$ primes above $10^8$; $N = 50{,}182{,}955 = \pi(10^9) - \pi(10^7)$; every correlation recomputed from the raw dump with its own binning to $10^{-7}$; the predictions recomputed from the registered formulas.

*What the shift test found about the noise.* For A and C the shift-null SE is $3$–$4$ times the independent-sample value ($4.4\cdot10^{-4}$ against $1.4\cdot10^{-4}$; $5.0\cdot10^{-3}$ against $1.4\cdot10^{-3}$), and $r_A$ and $r_C$ come out with opposite signs and the same $|z|$. The cause is the registered standardisation: inside a bin of width $0.1$ in $\log_{10} p$ the mean gap still rises by $1.1\,\%$ of $\ln p$ (and $N_H$ falls), and this deterministic trend, multiplied by the smooth $\tilde M$ (whose correlation length is $10^5$–$10^7$ primes), contributes a term as large as the counting noise. The shift test includes it correctly in the null (the trend is a property of $L$ alone), so the registered $z$ are right, but the test is less sharp than registered. The post-hoc rows A2 and C2 remove the trend by the local scale ($g/\ln p$, $N_H \ln p/H$): their SE are $4.8\cdot10^{-5}$ and $5.9\cdot10^{-4}$ pooled, and the readings are $z = -0.32$ and $z = +0.30$. These two rows were not registered; they are reported as the sharper reading of the same question, with the same answer.

*Rigidity lowers the noise below $1/\sqrt n$.* The SE of A2 ($4.8\cdot10^{-5}$) is below the independent-gap value $1/\sqrt n = 1.4\cdot10^{-4}$. Under the null the variance of $\frac1n\sum \tilde L_i \tilde M_{i+k}$ is $\frac{1}{n^2}\sum_{i,j} c^L_{i-j} c^M_{i-j}$; since $\tilde M$ is nearly constant over $K \sim 10^5$–$10^6$ consecutive primes, this is $\frac1n \cdot \frac{\mathrm{Var}(g_1 + \cdots + g_K)}{K\,\mathrm{Var}\,g}$, and the sum of $K$ gaps is the position of the $K$-th next prime, whose variance is the Montgomery–Soundararajan $\lambda^2 \mathrm{Var}\,N_{K\lambda} = K\lambda(\ln(x/K\lambda) + 1 - \gamma - \ln 2\pi)$ against $K \cdot 0.74\,\lambda^2$ for independent gaps: a ratio of $0.2$–$0.3$ at $K = 10^5$–$10^6$, $\lambda = 20$, i.e. an SE of $(0.45$–$0.55) / \sqrt n$, as measured. The sub-Poisson rigidity of layer 1 (rounds 10, 34, 39, 192) is what makes the local statistic such a quiet probe of the macroscopic error.

*The far-field term of layer 1 (section 4.2) is not resolved.* In natural units the detrended slopes are $b_A = -0.0187 \pm 0.0290$ (first decade) and $-0.0015 \pm 0.0241$ (second) in $\psi$ per unit gap against the far-field value $+0.033$, $+0.029$; and $b_C = +0.603 \pm 0.747$, $-0.031 \pm 0.681$ per prime against $-0.58$. Pooled, $r_{A2} = -1.5\cdot10^{-5} \pm 4.8\cdot10^{-5}$ against the predicted $+7.6\cdot10^{-5}$ ($1.9$ SE below it, $0.3$ SE from zero) and $r_{C2} = +1.76\cdot10^{-4} \pm 5.9\cdot10^{-4}$ against $-6.6\cdot10^{-4}$ ($1.4$ SE above it, $0.3$ SE from zero). Both measured values sit between zero and the far-field value and are compatible with both; the boundary term predicted by layer 1 is neither confirmed nor excluded here (the pre-registration said it would be within $1$ SE of zero; it is). A sharper test of this term would shrink the far window (the charge scales as $\ln(b/a)$ while $\mathrm{sd}\,M$ scales as $\sqrt{(b-a)\,\mathfrak D}$: a window $(1.01p, 1.03p]$ gains a factor $\sqrt{10}$).

*Controls.* Injection: $r_A$ with $\tilde M + 10^{-3}\tilde L_A$ returns $+3.169\cdot10^{-4} = r_A + 10^{-3}$ exactly (unit variance of $\tilde L_A$ per bin). Layer 2: at every 5000th prime ($10{,}037$ points) $M(p)$ against the explicit formula $-\sum_\rho (y_2^\rho - y_1^\rho)/\rho$ truncated at the $40{,}000$ zeros: correlation $0.9993$ overall ($0.9992$, $0.9993$ per decade), $\overline{M^2}/(0.2p) = 0.663$ and $0.714$ on the primes against $0.660$ and $0.712$ from the zeros at the same points (the $\ln x$-mean is $0.667$; the decade means differ from it by the finite-window cross terms, which the zeros reproduce), residual variance $0.0011$, i.e. $0.16\,\%$ of $\mathrm{Var}\,M$ (the zeros above $33{,}190$). So $M$ is the layer-2 object to $99.84\,\%$ of its variance. The per-bin variances $\mathrm{Var}_{\rm bin} M/(0.2x)$ in [r199.json](../../../data/study/r199.json) range from $0.24$ to $1.27$: a bin of $0.23$ in $\ln x$ is half a period of the first zero ($2\pi/14.13 = 0.44$), so this spread is the first zero's oscillation, not noise.

## 7. What this round adds, and what it does not

*Classical.* Everything in section 1 except the wording: the CRT as independence (Kubilius), the singular series as a product of local avoidance probabilities (Hardy–Littlewood, Pólya, Soundararajan, Tao, Granville), subadditivity of entropy (Shannon).

*Ours.* (a) The formulation: layer 1 is the maximum-entropy measure on residue vectors given the congruence marginals, so the Hardy–Littlewood conjecture is the statement "the primes have the local correlation functions of the maximum-entropy sieve", and a third layer would have to be a dependence among residues not forced by the marginals, or information at distances beyond the sieve's reach (section 1.4), where the zeros take over. (b) The registered test of the third layer: on $5\cdot10^7$ primes the gap after a prime, its class mod 6, the count and the parity of primes in the next $2000$ integers share no measurable information with the error of $\psi$ in $(1.1p, 1.3p]$: $|r| < 1.4\cdot10^{-4}$ for the gap ($3$ SE of the detrended reading), $< 4\cdot10^{-4}$ for its class, $< 1.8\cdot10^{-3}$ for the count, $< 3\cdot10^{-4}$ for the parity, while the error itself is the explicit formula to $99.84\,\%$ of its variance. (c) The far-field calculus of charges ($-\tfrac12\ln(b/a)$ per prime, $+\tfrac12\ln(b/a)\,\pi_m/(1-\pi_m)$ per composite, with its sum rule), checked on the exact triple singular series; its first-order prediction for the gap ($+7.6\cdot10^{-5}$) is $1.9$ SE from the measurement and remains open. (d) The observation that layer-1 rigidity makes the per-prime local statistic a probe of the macroscopic error with an SE $0.35$ of the independent-sample value.

*Limits.* One window pair $(0.1, 0.3)$, one range $[10^7, 10^9)$, four local statistics; a third layer that lives at other scales (for example between the gap and the error on $(p, 1.001p]$, where layer 1 and layer 2 overlap) or in other statistics is not excluded. The registered statistics A and C were less sharp than planned because of the within-bin trend; the detrended rows fix this post hoc. The test says nothing about a third layer in the *mean* (a bias of the primes relative to both predictions): it tests shared information between the layers only.

*What the main session must check.* The pass of the registered rule (12 readings, max $|z| = 2.0$); that the post-hoc rows A2, C2 are labelled as such wherever they are quoted; the sub-$1/\sqrt n$ SE argument of section 6 (rigidity), which is a reading of the measured SE, not a derived law; and the $1.9$ SE gap between the far-field prediction and $r_{A2}$ before the far-field calculus is used anywhere else.
