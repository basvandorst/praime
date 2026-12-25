# The parity of a short window of primes: what one day of lattice counting proved, measured and ruled out (25 December 2026)

Synthesis of [GAP_25DEC.md](GAP_25DEC.md) sections 1–46 under the plan [PLAN_GAP_25DEC.md](PLAN_GAP_25DEC.md). Every number below is taken from those sections, which are cited in brackets. Labels: *proved* (complete argument plus checks), *derived* (from a stated classical input or the repo's measured cost rule), *computed* (exact enumeration on the stated range), *registered* (prediction written and hashed before the data), *heuristic*, *refuted*, *conditional*.

## 1. The question and the rungs

The plan asks for the next prime gap $p_{n+1} - p_n$ exactly and deterministically, without testing any candidate $p + 2, p + 4, \dots$ for divisibility or primality, at a cost that is a power of $\log p$. Scale 0–50; 50 is that procedure, 40 is "given the zeros as data, the gap in time polynomial in $\log p$". The one candidate-free principle known is counting: $\pi(y) \bmod 2$ flips exactly at the primes.

| rung | target | status at 11:52 UTC |
|---|---|---|
| A (5–12) | the conditional gap law and the information budget, registered | complete: 48/48, 72/72, 40/40, 16/16 [1, 2, 23 add., 28 add.]; unreviewed by an adversary |
| B (12–20) | a working exact locator with its cost law | real locator, 0 wrong on 8675 primes to $10^{14}$ with the full-count oracle [18, 23 add.] and 675 primes to $10^{20}$ with the window oracle [39]; query law proved [18, 46] |
| C (20–30) | the parity of $(p, p + h]$ at $h^\alpha(\log p)^\beta$, $\alpha < 1$ | reached in the computed sense with a power of $x$ left: $x^{1/3}h^{1/6}\log x$ [32, 44] |
| D (30–40) | the window from the zeros | the plan's claim refuted: height $1.5\,x$ is needed, independent of $h$ [5] |
| E (40–50) | polylog per gap, or a lower bound | impossible for hull-organised algorithms, open for every other class; no query lower bound exists [38, 41] |

Score **31** of 50 [43].

## 2. Main results

### (i) The window-parity decomposition and the law $x^{1/3}h^{1/6}$

**Theorem (decomposition)** *(proved; 150 windows by enumeration, 0 mismatches [32])*. With $D_{\rm half}(Y) = \#\{a < b : ab \le Y\}$ and $W = (p, p + h]$,

$$PP(W) \equiv \sum_{s\ \text{squarefree}}\Bigl[D_{\rm half}\bigl(\lfloor (p + h)/s^2\rfloor\bigr) - D_{\rm half}\bigl(\lfloor p/s^2\rfloor\bigr)\Bigr] \pmod 2,$$

$PP$ the number of prime powers in $W$. A row $s$ contributes only if a multiple of $s^2$ lies in $W$: all $s \le \sqrt h$ and about $\sqrt h$ larger ones in total.

**Cost law** *(derived from the repo's hull rule; registered 5/5 at $10^{14}$ [32]; the $\theta$-law registered 4/6 [44])*: each surviving row is a hull difference at scale $x/s^2$, so the parity costs about $7\,x^{1/3}h^{1/6}$ hull operations times a logarithm. Measured: ratio to two full parities $8.0, 9.7, 12.5, 16, 21.9$ at $x = 10^9, \dots, 10^{14}$, $h = 20$; $h$-exponent $0.165$ at $10^{14}$ [32]; for $h = x^\theta$, $\theta = 0.1, \dots, 0.5$, fitted $\alpha = 0.150$ at $10^{12}$ and $0.136$ at $10^{14}$, and at $\theta = 1/2$ the window costs $0.29$–$0.31$ of two full parities [44]. Checks: 580 windows against sympy [32], 50 sieve checks to $h = 10^7$ [44], 0 mismatches.

**Comparison.** Polymath 4 Theorem 1.2 (arXiv 1009.3956): the odd-count decision for an interval of length at most $N^{1/2 + c}$ in $O(N^{1/2 - c + o(1)})$, flat in the length; Lelechenko: $x^{7/15}$, flat. Ours is $x^{1/3 + \theta/6}$: below Polymath 4 for all $\theta \le 1/2$ when $c < 1/12$ and at their maximal length when $c < 1/14$ [44]. The algebra is Polymath 4's identity (2.1); the square coordinate as a window filter and the falling cost are not in that paper, which was read in full [33 add.]. **The sentence: a deterministic interval-parity algorithm whose cost falls with the length.** Status of novelty: "not found by us" (the gate for this claim did not run [44 add.]).

Files: [`../gap/h13/`](../gap/h13/), [`../gap/h22/`](../gap/h22/).

### (ii) The real locator

**Procedure** *(proved exact [36])*. With the residue wheel at level $z$ (the offsets $d$ with $\gcd(p + d, z\#) = 1$), the window between two consecutive $z$-rough offsets contains exactly one $z$-rough integer; every other integer in it is a prime power only if it is a power of a prime at most $z$ (finite set, removed). So its parity equals the primality of that one integer: **each query is a candidate-free primality decision of one rough integer by a lattice count over a window of length 2–6.**

**Query law** *(proved mean by telescoping; registered 33/33 [18 add.] and 5/5 [46])*: queries per unit gap $= s_z = \prod_{l \le z}(1 - 1/l)$, hence queries per prime $Q = u\,\omega(u)$, $u = \ln x/\ln z$, $\omega$ Buchstab's function; this is the same function as rung A's information budget $R(z) = h(s_z)/s_z$ [2, 18]. Measured per unit gap $0.149$–$0.156$ against $0.1529$ at $z = 31$ from $10^{10}$ to $10^{20}$ [39].

| $x$ | primes | wrong | queries per prime | ops per prime | seconds per prime |
|---|---|---|---|---|---|
| $10^{12}$ | 200 | 0 | 4.32 | $9.0\cdot10^6$ | 0.024 |
| $10^{16}$ | 50 | 0 | 6.66 | $4.5\cdot10^8$ | 1.4 |
| $10^{20}$ | 5 | 0 | 7.80 | $1.6\cdot10^{10}$ | 35 |

(C engine, registered 5/6: the one failed clause registered an absolute query count where the per-unit-gap form holds [39].) Against the full-count oracle the window oracle saves a factor 18.6 at $10^{12}$ and 27.9 at $10^{14}$ in Python operations [36]. A larger wheel halves the queries ($z = 1000$: $4.3 \to 2.3$ at $10^{12}$) at the price of candidates that are prime with probability $1/(u\,\omega(u))$: 23 % at $z = 31$, 58 % at $z = 10^4$, 100 % at $z = \sqrt x$, where the wheel is the sieve [46]. The cost per prime is $x^{0.37}$–$x^{0.43}$ including logarithms [39]: no new rung.

Files: [`../gap/b/`](../gap/b/), [`../gap/h2/`](../gap/h2/), [`../gap/h16/`](../gap/h16/), [`../gap/h19/`](../gap/h19/), [`../gap/h24/`](../gap/h24/).

### (iii) The wall at $x^{1/3}$ and its three faces

The remaining cost is the $s = 1$ row: the parity of the pair count $\#\{a < b : ab \in W\}$, equal to ($h$ cheap residue rows) plus the near-divisor count $N(p, h; z, A) = \#\{a \in (z, A] : (-p) \bmod a < h\}$, about $h\ln(A/z)$ nonzero rows among $\sqrt x$ [34, 41].

- **Affine invariance** *(affine part proved; registered 4/4 [38])*: the hull-walk cost on a convex arc is $c\int f''(a)^{1/3}\,da$, the affine perimeter, $(2x)^{1/3}\ln K$ for the band $a \in (\sqrt x/K, \sqrt x]$; measured ratio $1.94$–$1.96$ for $K = 2 \to 4$ (predicted 2), sublattice of index 4 at $0.61$–$0.62$ (predicted $4^{-1/3} = 0.63$). Every lattice re-parametrisation of the pair set is an affine image or a coset split of the hyperbola, so $x^{1/3}$ is a floor for the whole class "hull walk in any lattice coordinates".
- **Filaseta–Trifonov is the hull** *(proved; constant computed; 5/7 registered [40])*: three shell rows spanning $D$ with $D^3p/4a^3 + 2hD/a < 1$ are collinear; the divided-difference block scale $(4a^3/p)^{1/3}$ is the hull-edge scale; hull vertices divided by $\int (p/a^3)^{1/3}\,da$ equal $0.74$–$0.79$ from $10^8$ to $10^{14}$; about 2500–2700 empty edges per shell row at $h = 20$. The $x^{1/3}$ is the number of empty blocks visited.
- **Two hulls, one window** *(proved; registered 6/6 [45])*: the hull of $ab = p + h$ is the hull of $ab = p$ with one local re-routing per shell row (about 4 edges each; identical-edge fraction $0.995$ at $10^{12}$, $h = 20$), and every shell row is a hull vertex. So "where do the two hulls disagree" and the window count are the same information. Along an edge from $(a, b)$ with direction $(dx, dy)$ the residuals are $r_j = (ab - p) + j(a\,dy - b\,dx) - j^2\,dx\,dy$; the sharp sub-problem is **strip-filtered vertex listing**: list the hull vertices with residual at most $h$ without visiting the edges.

Also the two-faced evaluation (residues for $a \le z$, hull for the band) saves 21–22 % in operations and nothing in the exponent [34]; $D(x) \bmod 4$ is no cheaper than $D(x)$ [31].

Files: [`../gap/h15/`](../gap/h15/), [`../gap/h18/`](../gap/h18/), [`../gap/h20/`](../gap/h20/), [`../gap/h23/`](../gap/h23/), [`../gap/h14/`](../gap/h14/).

### (iv) The frontier

- **No query lower bound** *(proved, checked to $3\cdot10^5$ [41])*: three residues $p \bmod a$ with $a$ near $\sqrt p$ and pairwise coprime determine $p$ by the Chinese remainder theorem, so in any model that returns exact residues or floors the window parity costs 3 queries. The information content is one bit; the hardness is computational. Known straight-line lower bounds with floor division are of order $\sqrt{\log\log n}$ (Mansour–Schieber–Tiwari 1991), so a floor $x^{1/3}$ is provable only for hull-organised algorithms [38, 41].
- **Lattice against per-candidate arithmetic** *(derived; exponents verified in print [40, 41])*: lattice tower $x^{1/3}h^{1/6}$; AKS $h\,\mathrm{polylog}$; deterministic factoring (Harvey) $h\,x^{1/5}$, Pollard–Strassen $h\,x^{1/4}$. The lattice wins iff $h > x^{4/25}$; measured with Pollard–Strassen at $10^{12}$–$10^{14}$ factoring wins only for $h \le 2$–$3$ (constants) [40]. The next-gap window $h \sim \ln x$ lies in the per-candidate regime; the candidate-free locator is a method for long intervals.
- **Batched Pollard–Strassen refuted** *(computed [40])*: reducing shared block products modulo $h$ consecutive moduli does the same bit-work as $h$ separate runs (ratio $5.00$ for $h = 100$ against $20$), and the shared products cost $x^{1/2}$.
- The pure-count function $F(p) = N \bmod 2$ is a fair coin ($0.4996$) with lag-1 autocorrelation $0.075$, explained by the parity of $d(n)$ in the band, and nothing else [41].

Files: [`../gap/h20/`](../gap/h20/), [`../gap/h21/`](../gap/h21/).

### (v) Coordinate choice: counts modulo 3

**Identity** *(proved; 510 window counts mod 3, 0 wrong [42])*: $3^{\omega} = d_3 \ast g$ with $g$ supported on $s^2t^3$, $g = (-3)^{\omega(s)}2^{\omega(t)}$, and $\sum_{n \in W}3^{\omega(n)} \equiv 3\,PP(W) \pmod 9$. Three linear coordinates are forced for modulus 3 ($3 \mid f(p)$), two for modulus 2. **Cost** *(registered 2/4; the failed clauses omitted the hull's logarithm)*: mod 2 pins the square coordinate ($\sqrt h$ rows, $x^{1/3}h^{1/6}$); mod 3 pins the smallest linear coordinate ($h$ rows, $x^{1/3}h^{2/3}\ln x$, measured $h$-ratio $9.94$ for $20 \to 1000$). **The full-range barrier $x^{5/9}$ for $\pi \bmod 3$ is a coordinate choice, absent on windows.** For the locator mod 3 loses by a factor 5.6–7 [42]. The class parities $\pi(x; k, a) \bmod 2$ are candidate-free lattice counts in $x^{1/2}$ (in print in substance, Polymath 4) and give the locator nothing [30].

Files: [`../gap/h17/`](../gap/h17/), [`../gap/h12/`](../gap/h12/).

### (vi) $\mathbb F_q[t]$

A window is a Hayes class; its exact irreducible count costs $q^m\,\mathrm{poly}(n) = (x/h)\,\mathrm{poly}(n)$ [9]. The mod-2 tower transfers *(proved [22])*; the pair count has uniform fibres off the core, the variance law $h(1 - 1/q)\min(j - k, m - j)$, the partial-sum theorem $D_j(c) = q^k[1 + \sum_L q^{-L}F_L(c)]$ *(derived [24])* and the closed form $F_L(c) = q^{L - k}[ND_L(c) - ND_{L-1}(c)]$ *(proved [27])*: pair counts, near-divisor counts and class transforms are one self-dual object at cost $\min(h, q^L, q^m)$. The near-divisor count is the point count of a variety $X_G \subset \mathbb A^L$ of dimension $\log_q h$ *(proved [35])*, with pure Frobenius weights; the known point-counting algorithms are exponential in $L$. Dictionary *(derived [29])*: $\mathbb Z$ has an order (convexity), $\mathbb F_q[t]$ a valuation (uniform fibres); neither shortcut transfers. A window needs genus at least $c\,p/h$ *(proved for cosets and polynomial images [19])*.

Files: [`../gap/c3/`](../gap/c3/), [`../gap/h3/`](../gap/h3/), [`../gap/h6/`](../gap/h6/), [`../gap/h9/`](../gap/h9/), [`../gap/h11/`](../gap/h11/), [`../gap/h10/`](../gap/h10/).

### (vii) Rung A

**Gap law** *(pair factor derived; thinning heuristic; registered 48/48 [1])*: $P_z(g = d_i \mid p \bmod z\#) = q(d_i)\prod_{j < i}(1 - q(d_j))$, $q(d) = m_z c_z f_z(d)/\ln p$, no fitted constant; log-loss within $0.005$ bits at eight levels on two fresh cells. **Information budget** *(derived; registered 72/72 and 40/40 [2, 23 add.])*: $R(z) = h(s_z)/s_z$, zero at $z = \sqrt x$; previous gaps carry $\sum_{l > z}1/(2\ln 2\,(1 - s_z)\,l^3)$ bits, Legendre symbols and zero phases nothing at the noise. **Hardy–Littlewood correction** *(registered 16/16 [28 add.])*: in-between pair factors are worth about $10^{-3}$ bits. Unreviewed: the adversarial review did not run [17].

Files: [`../gap/a1/`](../gap/a1/), [`../gap/a2/`](../gap/a2/), [`../gap/h4/`](../gap/h4/), [`../gap/h7/`](../gap/h7/).

### (viii) Refuted or closed routes

Zeros: the truncation error carries no factor $h$; a certificate needs height $T \approx 1.5\,x$ (measured $1.64$–$1.68$ at $x \le 4\cdot10^4$) [5]. Voronoi: about $x$ terms whatever $h$ [8]. Positivity: the LP dual certificate saves a factor $\ln x$, never a power [12]. Prescribed coefficients [11], family relations [14], algebraic orders [19]: the same $x/h$. Parity bisection is not monotone, so a parity oracle is candidate-by-candidate *(proved [3])*.

## 3. Honest assessment

Classical: Polymath 4's identity $2^{\omega(n)} = \sum_{d^2 \mid n}\mu(d)\tau(n/d^2)$ and its interval version; the hyperbola hull walk (Sladkey 2012) and the $N^{1/3}\log N$ vertex count (Balog–Bárány 2026); Buchstab's function; the Hardy–Littlewood pair factor; Filaseta–Trifonov's divided differences; Harvey's and Hittmeir's factoring exponents; Bombieri–Pila and Huxley; Hayes classes; Li's $N^{9/28}$ (abstract only). Ours: the square coordinate as a window filter and the law $x^{1/3}h^{1/6}$; the one-rough-integer locator and $Q = u\,\omega(u) = 1/s_z$; the three faces of the wall and the strip-filtered vertex listing; the CRT collapse and the class-restricted floor; the frontier $h = x^{4/25}$ and the batching refutation; the mod-3 coordinate law; the $\mathbb F_q[t]$ self-dual theory and $X_G$; rung A's constant-free law and budget. Gate-checked: sections 1–5 (weak gate), rung B (snippets), sections 20, 23, 30; not gate-checked: the falling-cost claim of sections 32 and 44 and the $\mathbb F_q[t]$ theory. Conditional: with Li's $Y^{9/28}$ in every row, $x^{9/28}h^{5/28}$ randomised [45]. Score 31 of 50: rungs A–C done in the computed sense, rung D refuted as stated, rung E mapped. The plan's 40 needs the window from global data in time polynomial in $\log p$; 50 needs polylog per gap, impossible for hull-organised algorithms and open for all others.

## 4. Open problems, ranked

1. **Strip-filtered vertex listing**: list the vertices of the hull of $ab = p$ with residual at most $h$ without walking the edges; any method with cost in the number of shell rows breaks $x^{1/3}$ [45].
2. **A floor outside the hull class**: a model that forbids division by individual window numbers and in which $x^{1/3}$, or any power of $x$, is provable; the CRT collapse shows query models are too weak [41].
3. **Li's edge factoring on the window band**: the conditional $x^{9/28}h^{5/28}$ needs Li 2026 read and implemented; whether the difference of two hyperbolas can be paid once is open (block transforms cannot) [45, 38].
4. **The squarefree-testing pin**: a polylogarithmic exact shell count for arbitrary windows of length 1 would give $d(n)$ and settle squarefree testing; the converse direction is unexplored [23].
5. $\mathbb F_q[t]$ **(function field)**: evaluate $F_L(c)$ for one class without visiting the window, equivalently count $X_G(\mathbb F_q)$ below $q^L$ [27, 35]; the growth of the Betti number with $n$ beyond $n = 8$ [35].
6. **Long intervals**: the law above $\theta = 1/2$ is extrapolated, not measured; the comparison with Lelechenko for $\theta < 4/5$ rests on that extrapolation [44].
7. **Rung A**: an adversarial review with its own code; the hit-rate deficit of $0.002$–$0.004$ at $10^9$ [1, 17].

## 5. Lessons on method

The failed clauses were of three kinds. Absolute forms where a ratio was the law: queries per prime at $10^{16}$ and $10^{18}$ failed because the sample gaps ran 10–16 % above $\ln x$, while the per-unit-gap form held at every scale [39]. Models that omitted the hull's logarithm: the $x$-ratio and constant clauses of the mod-3 count [42], the step-count clause of the Filaseta–Trifonov comparison [40], the $10^{14}$ ratio of the $\theta$-sweep [44]. Bands set where the truth was better than predicted: the window at $\theta = 1/2$ predicted equal to two full parities, found $0.3$ [44]. No exponent clause failed. Two briefs carried a hypothesis that the test refuted (batched Pollard–Strassen [40]; $h^{1/6}$ for any row exponent [45]); the refutations carry the same weight as the confirmations. All registration hashes precede their runs.

## 6. Inconsistencies between sections, for the record

- Section 4's verdict "the parity of $\pi$ on $(p, p + h]$ costs $p^{5/12}$ whatever $h$ is" is corrected by sections 20 and 32; it stands for the two-dimensional hull alone.
- Section 38 states the conditional window parity as $x^{9/28}h^{1/6}$; section 45 corrects the exponent of $h$ to $5/28$.
- The plan's score line still describes rung C(i) as "no gain from a short window on the lattice route", superseded by section 32.
- Section 36 (Python counter) and section 39 (C counter, $1.68\times$) give different operation counts for the same locator at $10^{14}$ ($3.4\cdot10^7$ against $6.4\cdot10^7$); the ratio to the full-count oracle is $27.9$ in section 36 and about $15$ by section 39's numbers against section 18's C run.
- Section 44 compares with Lelechenko for $\theta < 4/5$ while its measurements stop at $\theta = 1/2$.
- Section 41's asymptotic crossover $h = x^{4/25}$ (about 83 at $10^{12}$) and section 40's measured crossover ($h \le 2$–$3$ with Pollard–Strassen) differ by constants and by the factoring exponent used.

## 7. Closing the lattice model (sections 49–60)

The lattice-count model is now bounded from both sides: the law $x^{1/3}h^{1/6}$ is attained [32, 44] and, inside the model, sharp. The chain, each link with its status and its section:

- **Slicing theorem and the exponent rule** *(derived; exponent arithmetic proved within the model's cost assignments)* [58]. Slicing the three-dimensional set $\{s^2ab \in W\}$ by a coordinate entering with exponent $e$ pays dense fibres $x^{1/3}\sum_{c \le h^{1/e}} c^{-e/3}$, that is $x^{1/3}h^{2/3}$, $x^{1/3}h^{1/6}$, $x^{1/3}\ln h$, $x^{1/3}O(1)$ for $e = 1, 2, 3, \ge 4$, plus the location of the sparse fibres, which is cheap only for $e \ge 2$: a linear coordinate's 0/1 fibres cost the full hyperbola band $(2Y)^{1/3}\ln(\sqrt Y/r_1)$ per range count. Hence the minimum over slicings is $\Theta(x^{1/3}h^{1/6}) + O(\sqrt h\,x^{1/4}\log x)$ for $h \le x^{1/6}$, attained by the $s$-slicing with the window filter; at $x = 10^{12}$, $h = 20$ the $a$-slicing costs at least 35 times more. The three-dimensional hull without slicing has $Y^{1/2}$ vertices up to a slow factor (local exponents $0.45$–$0.49$ at $Y = 10^4$–$10^8$), as Bárány–Larman predicts.
- **The square coordinate is forced** *(proved)* [59]. A lattice prime detector mod $M$ is a multiplicative $f$ vanishing mod $M$ off prime powers, with $f(p) \not\equiv 0$, whose local factor is $\prod_e(1 - T^e)^{-m_e}$ mod $M$. Then $f(p)^2 \equiv 0$ forces $M$ non-squarefree and $|m_1| \ge u_{\min}(M)$: two linear coordinates only at $M = 4$. Mod 4 the $T^2$ coefficient $\binom{m_1 + 1}{2} + m_2$ is odd plus $m_2$, and $f(p^2)$ must be even, so $m_2$ is odd for every representation (enumeration: 4140 admissible vectors, every $m_2$ odd). Mod 9 the square may vanish but the cube is then forced and three linear coordinates cost $x^{1/3}h^{2/3}$. **Theorem**: among lattice prime detectors the window cost is at least $\min(x^{1/3}h^{1/6},\ x^{1/3}h^{2/3})$, attained by the mod-4 tower; $x^{1/3}h^{1/6}$ is sharp in the sliced hull model.
- **Polynomial level sets** *(proved, with classical input)* [54]. If $G(y) = \#\{(a, b) \in \text{band} : f(a, b) \le y\}$ with $f \in \mathbb Z[a, b]$ and $G(p + h) - G(p) \bmod 2$ determines the window parity for all $p, h$, then $\deg f = 2$: degree at least 3 represents $O(x^{2/d})$ integers (Erdős–Mahler; $a^3 + 2b^3$ represents 14874 integers up to $10^6$, 1.3 % of random windows), degree 1 is periodic, and a conic of size $\sqrt y$ has affine perimeter $\asymp y^{1/3}$. Measured on three conics at $y = 10^6$–$10^{10}$: $0.53$–$0.65$ hull vertices per unit affine perimeter. The circle is not even faithful: $r_2(45) = 8 = r_2(13)$.
- **Flat encodings** *(proved)* [50]. Polytopes whose facet data are floors with fixed denominators give counts that are polynomial on each class modulo the lcm (Ehrhart–Macdonald), so a 0/1 count depends on $n$ modulo a fixed $M$ and by Dirichlet decides neither primality nor the window parity. Direct divisor-pair regions separate $\{ab \le p\}$ from $\{ab > p + h\}$ and cost $p^{1/3}$ by Balog–Bárány. The Dedekind-sum second moment carries $\sigma$-type information but costs $k$ to evaluate and its error term equals the prime–semiprime difference at $k \approx 2000$.
- **Indirect encodings, tested** *(computed)* [51]. One-modulus lattices $\{u \equiv pv \bmod q\}$ give counts depending on $p \bmod q$ only (AUC $0.496$); three Dedekind sums carry $0.018$ bits of mutual information against a null of $0.017 \pm 0.003$; representation numbers in dimension $d \ge 3$ cost $p^{d(d - 1)/(2(d + 1))}$, so the plane is the best dimension. Every Dirichlet-convolution expression of primality lands on the divisor-pair shell.
- **Rung E in two readings** [51]. *Cost*: per-candidate deterministic testing already gives $(\ln x)^{7 + o(1)}$ per gap unconditionally (about $u\,\omega(u) = 2.3$ rough candidates at $z = 1000$, $x = 10^{12}$, each at AKS cost $(\log n)^{6 + o(1)}$), $(\ln x)^{5 + o(1)}$ under ERH. *Structure*: an **endpoint encoding** is $G(p + h) - G(p)$ for one lattice-count function $G$ of a single integer; the tower is one, per-candidate tests are not. The clarified rung E: an endpoint encoding of the window parity, a lattice count of regions with polylog description or small affine perimeter, computable in $p^{o(1)}$. Known: direct encodings cost $\Theta(p^{1/3})$, periodic flat encodings are impossible, higher dimensions are worse, one-modulus lattices are impossible; for indirect encodings there is no lower bound [41] and no construction.

What is left is structural, not a cost barrier: whether a global quantity of the two endpoints yields the window parity in $p^{o(1)}$. Nothing forces an indirect encoding to have area $\gtrsim p$, and nothing constructs one. The lattice route's real theorem is the long-interval one [44]: an endpoint encoding beats $h$ polylog for $\theta > 2/5$ and per-number factoring for $\theta > 4/25$, and falls below Polymath 4's $N^{1/2 - c}$ for all lengths up to $N^{1/2 + c}$ when $c < 1/14$.

## 8. A by-product: the vertex law of lattice hulls (sections 49, 52, 56 and the prior-art reading)

**Residuals** *(computed)* [49]. The shell rows of a window are the vertices of the lower hull of $ab = p$ over the band with residual $r = ab - p \le h$ (proved identity). Along an edge $r_j = r_v + jC - j^2\,\delta x\,\delta y$, and the edge runs to the last lattice point above the curve, so the vertex sequence is a deterministic parabola-root system. Interior residuals scale as $p^{1/3}$, flat in $a$, with a hard cap near $1.2\,p^{1/3}$ (maxima $1.15$–$1.20$ at $10^8$–$10^{11}$). The sequence has lag-1 autocorrelation $0.17$–$0.23$ and $|\rho| \le 0.035$ at lags 2–20; the shell rows form a 1-dependent point process with density $h/(c'p^{1/3})$ per vertex, not a rotation, so the continued-fraction shortcut to return times does not apply. Registered 10/11.

**Derivation** *(derived; edge criterion and the first part of the edge law proved)* [52]. Near $a_0$ the curve is a parabola with $\kappa = 2p/a_0^3$; for a primitive direction $(q, p')$ the lattice lines are spaced $1/q$, the first line above the tangent sits at gap $(m + \varphi)/q$, and a direction is a hull edge iff that line carries at least two points above the curve. With $\lambda = \kappa q^3$, $P_{\rm edge}(\lambda) = 1 - \lambda/4$ for $\lambda \le 2$ and $0.195, 0.045, 0.0055$ at $\lambda = 4, 8, 16$. Counting coprime directions gives
$$V = \frac{2}{\pi^2}\,I\int\kappa^{1/3}\,da,\qquad I = \int_0^\infty\lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda = 2.709,\qquad C_v = \frac{2I}{\pi^2} = 0.549,$$
so $c' = 2^{1/3}C_v = 0.692$ vertices per unit $p^{1/3}\ln(A/z)$ for the hyperbola; measured $0.686$ and $0.689$ on two fresh primes, with mean, median, quantiles, cap and two-point-edge fraction ($0.583$ predicted) inside their bands: 10/10. The residual density is monotone decreasing from 0 with density $1.440$ there against the exact $1/c' = 1.446$; the hump of section 49 was the first-bin deficit of a single prime.

**Universality** *(registered 7/7)* [56]. For a $C^2$ strictly convex curve dilated by $R$,
$$V(R) = C_v\,\Omega(\Gamma_R)\,(1 + o(1)),\qquad \Omega = \int\kappa^{1/3}\,ds = R^{2/3}\,\Omega(\Gamma),$$
measured on the disc ($R = 10^4, 10^5$: ratios $1.002, 0.978$), the ellipse $x^2/4 + y^2$ ($1.051, 0.997$) and the cubic arc $y = x^3/3R^2$ with a zero-curvature end ($0.997, 0.991$); fourteen further cells give $C_v$ from $0.533$ to $0.555$, mean $0.547$. For the full disc the law reads $3.45\,R^{2/3}$. The one unproved input is an equidistribution statement: over primitive directions with slope in a fixed sub-arc and $\lambda$ in a fixed range, the triple (tangent phase between lattice lines, point phase on the first line, line-to-line shift $(p')^{-1} \bmod q$ over $q$) is equidistributed in $[0, 1)^3$; its Fourier form is the Legendre-transform exponential sum of Huxley's B-process with Kloosterman equidistribution. A proof of the averaged version (over $Y$ in a dyadic range) is being attempted.

**Prior art, read from the source** (Bárány, *Random points and lattice points in convex bodies*, Bull. AMS 2008, author copy at [`../../../../references/web/barany_random_lattice_points_survey_2008.txt`](../../../../references/web/barany_random_lattice_points_survey_2008.txt), section 13). Andrews 1963: $f_0(P) \ll (\mathrm{Vol}\,P)^{(d - 1)/(d + 1)}$ for lattice polytopes; Balog–Bárány 1991 ($d = 2$) and Bárány–Larman 1998: the matching lower order for the integer hull $P_r$ of the ball. Verbatim: "while $Ef_0(K_n)$ is known asymptotically, only the order of magnitude of $f_0(P_r)$ has been established. A little more is known in the planar case. Balog and Deshouillers [7] determined the limit, as $R \to \infty$ of the average of $r^{-2/3}f_0(P_r)$ on the interval $r \in [R, R + H]$. Here $H$ slowly goes to infinity with $R$." ([7]: *On some convex lattice polytopes*, Number theory in progress, Vol. 2, de Gruyter 1999, 591–606.) From the companion survey ([`../../../../references/web/barany_extremal_lattice_polytopes_survey.txt`](../../../../references/web/barany_extremal_lattice_polytopes_survey.txt), Theorem 11.1, Bárány–Prodromou 2006): the maximal convex lattice polygon inscribed in $tK$ has $\lim t^{-2/3}M(K, t) = 3(2\pi)^{-2/3}A^{\ast}(K)$ vertices, $0.881$ per unit affine perimeter, $5.54\,R^{2/3}$ for the disc.

**Status.** The pointwise asymptotic for the disc was open as of 2008; the averaged asymptotic for the disc is in print (Balog–Deshouillers 1999) with a constant not yet read, and our $3.45\,R^{2/3}$ must agree with it if both are right: that is the first check once the paper is reachable. Ours: the general-curve law with the derived constant $0.549\,\Omega$ (the survey states only the order for other smooth bodies), the pointwise conjecture, the mechanism ($P_{\rm edge} = 1 - \lambda/4$), the residual law, the two-point-edge fraction, and the ratio $0.62$ between the full hull and the maximal inscribed polygon. The conjecture is not gate-checked beyond this reading.

$\mathbb F_q[t]$ **base change** *(proved and classical, registered 5/5)* [55]. For $G$ over $\mathbb F_q$ and the window over $\mathbb F_{q^r}$ with $G$'s top coefficients (size $h = q^{rk}$), the mod-2 tower is an ordered point count $PP \equiv (\#Y - \#Z)/2$ of varieties over $\mathbb F_q$, so by Grothendieck–Lefschetz the parity over every extension is an integer linear recurrence in $r$ of order $B$: after $2B$ small counts it costs $O(B^3\log r) = \mathrm{polylog}(h)$. At $q = 2$, $n = 6$, $k = 1$, all sixteen registered predictions for $r = 14$–$20$ were exact, with $B = 4, 6, 5$ and closed forms such as $PP(r) = (2^r + 1)/3$ for odd $r$. The scope is honest and narrow: rung E's cost holds for the measure-zero family of windows defined over the small field, by the Weil conjectures, and says nothing about generic windows over $\mathbb F_{q^r}$ [27] or about $\mathbb Z$, which has one parameter and no base change.

## 9. Open problems after section 60, ranked

1. **An indirect endpoint encoding**, or a proof that none has area $o(p)$: the only exit left inside the lattice model, with neither construction nor lower bound [50, 51].
2. **The equidistribution input of the vertex law**: the averaged version over $Y$ (Kusmin–Landau on the Voronoi phase $2\sqrt{Yqp'}$) and the pointwise version with its resonance term at $m = k^2Y$ [52, 56].
3. **Balog–Deshouillers' constant**: read the 1999 paper and compare its averaged limit for the disc with $3.45\,R^{2/3}$ [56, prior-art addendum].
4. **The field-of-definition law** in $\mathbb F_q[t]$: how the recurrence order grows with the degree $d$ of the window's field of definition, and the crossover with enumeration [55, 35].
5. **Li's edge factoring on the window band**: the conditional $x^{9/28}h^{5/28}$ needs Li 2026 read and implemented [45].
6. **Long intervals** above $\theta = 1/2$: the law is extrapolated there; the Lelechenko comparison for $\theta < 4/5$ rests on it [44].
7. **Rung A**: an adversarial review with its own code [1, 17].

Superseded from the earlier list: the strip-filtered vertex listing is now understood as a 1-dependent point process with no exploitable correlation beyond one block [49], and the floor outside the hull class is now the question of indirect encodings [50, 51].

**Lessons, updated.** The failed clauses of sections 49–59 repeat the earlier pattern and add one. Absolute forms where a ratio was the law: the single-prime fraction of residuals below $h$ failed because it assumed the triangular mean while the near-divisor count of one prime varies by 25–45 % [49]. A feature read into noise: the hump at $0.2$–$0.3\,p^{1/3}$ was the first-bin deficit of an individual prime, and the derived law is monotone [52]. Models that omitted the hull's logarithm: the step-count clause in the Filaseta–Trifonov comparison [40], the mod-3 ratios [42]. New: a brief carrying a hypothesis that the test refuted ($h^{1/6}$ for every row exponent [45]; uniform residuals [49]) was as useful as a confirmation, since each refutation fixed the next derivation. Every registration hash precedes its run.

## 10. The vertex law in the plane: theorem, constant, pointwise status (sections 61–81)

**Theorem (real-radius average)** *(proved modulo the routine assembly listed by the referee [70, 72, 73])*. Let $K$ be strictly convex with $\partial K$ of class $C^3$, $\kappa > 0$, $0 \in \operatorname{int}K$, and $H \to \infty$ with $H = o(R^{1/3})$. Then

$$\frac1H\int_R^{R+H} r^{-2/3} f_0\bigl(\operatorname{conv}(rK \cap \mathbb Z^2)\bigr)\,dr \ \longrightarrow\ C_v\,\Omega(K), \qquad C_v = \frac{2I}{\pi^2} = 0.54967, \qquad \Omega(K) = \int_{\partial K}\kappa^{1/3}\,ds.$$

**The constant** *(reduction proved; value computed)* [68]. $I = \int_0^\infty \lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda = 2.712520 \pm 0.000010$, where $P_{\rm edge}$ is the measure of a finite union of arcs: with $d_m = \|\theta_0 + ms\|$ and $W_m = 2\sqrt{2(m + \varphi)/\lambda}$, line $m$ is non-empty iff $d_m < W_m/2$ and carries two points iff $1 - d_m < W_m/2$. Closed piece $P_{\rm edge} = 1 - \lambda/4$ on $[0, 2]$; tail $P_{\rm edge} \sim 8/(3\lambda^2)$ *(derived, checked to four digits)*. **Disc corollary**: $4I/\pi = 3.45368$, which is the Balog–Deshouillers limit as quoted by Bárány, "$3.453\ldots$", in every quoted digit [64, 68].

**Proof structure** [70, 72, 73]. Six lemmas: edge criterion; local phases $\theta_j = \theta_0 - js_v$, $s_v = N_v/t^2$, $N_v^2 \equiv -1 \pmod{t^2}$; the Diophantine lemma $\|hN_v/t^2\| \ge 1/(\sqrt2\,t)$ for $h \le t/\sqrt2$, which makes the radius average an Erdős–Turán Riemann sum; Möbius density; deterministic tails. Hypothesis S (sector equidistribution of the shifts) is *proved* by the reciprocity $\nu/n \equiv a/(bn) - \bar a/b \pmod 1$, $n = a^2 + b^2$, and incomplete Kloosterman sums under Weil–Estermann [72]. **Referee**: publishable after routine fixes; registered test on a rotated ellipse (axes $1$, $0.6$, angle $0.3$): $2.9091, 2.9113, 2.9142$ at $R = 3000, 6000, 12000$ against $2.9129$, 3/3 [73].

**Almost every radius** *(proved modulo the same assembly)* [77]. The exceptional set of real $r$ has Lebesgue density zero, disc included: pairs of directions are linear flows on $\mathbb T^4$, and the resonant pairs number $\ll Q^5T^{-1/12}D^2 = o(D^2)$ by the sector equidistribution; the disc's same-norm resonances are $\asymp T^2\log T = o(D^2)$.

**Theorem L** *(proved; input: the disc's lattice remainder is $o(R^{2/3})$)* [80]. For $c = \varepsilon^4/(12(4\pi)^4)$, all $r \in [R, 2R]$ and $0 < \Delta \le cR^{-1/3}$: $|f_0(r + \Delta) - f_0(r)| \le 5\varepsilon R^{2/3}$. **Reduction**: the pointwise theorem for every $r$ follows from **(V)**: $\mathrm{Var}_{[R, R+H]}f_0 \le \delta(R)R/H$ for some $H \to \infty$, $H = o(R^{1/3})$; the large sieve gives $T^3\log T/H$, one logarithm short [80].

**Variance law** *(registered 2/3; constant derived)* [75]. $\mathrm{sd}/f_0 \propto r^{-1/3}$, Gaussian shape; $\mathrm{Var}_r f_0 \approx |\Gamma_K|\,F\,C_{\rm var}\,\Omega\,r^{2/3}$ with $C_{\rm var} = 0.19210$, $F = 0.34 \pm 0.01$ from the Farey-neighbour anticorrelation ($-0.203$ at $|\det| = 1$, one-parabola model), $|\Gamma_K|$ the lattice-symmetry orbit size; ellipse ratios $0.35, 0.34, 0.36$, the disc drifts upward through its arithmetic far field.

**Integer radii are a different theorem** [79]. A step $r \to r + 1$ moves the phases by the Kronecker point $(\sqrt n, s_v\sqrt n)$, at scale $n^{-1/2}$ in the roots of $-1 \bmod n$; directions with an integer-length lattice vector in their first lines freeze (fraction $(\log T)^2/T$). Measured at $R = 20000$: $3.43047 \pm 0.00091$, deficit $-0.0234 \pm 0.0013$ *(registered; predicted sign refuted)*. The parametrisation $x^2 + y^2 \le N$ is covered by the real-radius proof *(proved)*. The mixed sums $W(a, b) = \sum_v e(a|v| + bN_v/|v|)$ (Hypothesis M) are the open input.

## 11. Three dimensions: the facet law (sections 76, 82, 84)

**Law** *(derived; shape confirmed on ball and ellipsoid)* [76]. For a smooth strictly convex body $K \subset \mathbb R^3$ with Gaussian curvature $K_g$,

$$f_2\bigl(\operatorname{conv}(rK \cap \mathbb Z^3)\bigr) \approx C_3\,\Omega_3(rK), \qquad \Omega_3 = \int_{\partial K}K_g^{1/4}\,dS, \qquad C_3 = \frac{J}{2\zeta(3)}, \quad J = \int_0^\infty\mu^{-5/2}P_{\rm facet}(\mu)\,d\mu,$$

$\mu = 1/(|v|^2\sqrt{K_g})$. For the ball $\Omega_3 = 4\pi r^{3/2}$, the Bárány–Larman order. Only the order was in print.

**Exact criterion** *(proved; verified 3/3)* [82]. A facet with primitive outer normal $v$ exists iff the first non-empty lattice plane orthogonal to $v$ holds three non-collinear points; the per-direction sum equals the Qhull facet count exactly: $2756, 5180, 11348$ at $r = 60, 90, 150$.

**Constants** [76, 82]. Haar model (shapes of $L_v = \mathbb Z^3 \cap v^\perp$ Haar-random, translations uniform): $C_3 = 0.4942 \pm 0.0026$. Registered hull test at $r = 60$–$240$: **refuted**, real $0.484 \pm 0.002$. Diagnosis: the inter-plane translation $\sigma_v$ is a torsion point of order $|v|^2$ in $\mathbb R^2/L_v$ whose equidistribution is slow; with exact $L_v$ and $\sigma_v$ the model gives $0.4802, 0.4830, 0.4862, 0.4891, 0.4901$ at $r = 70, 120, 240, 1000, 3000$. Shell averages at fixed $\mu$ agree with Haar for $T \ge 80$. **Registered at $r \in [1000, 1200]$** (120 real radii, exact counts): $0.4894 \pm 0.0008$ against the model's $0.4891$, 3/3; fit $C_3(r) = a - br^{-\beta}$ with $a = 0.4911 \pm 0.0014$, consistent with Haar at one sigma *(supported, not proved)*.

**Glue-vector Diophantine lemma** *(proved, exact; 1 107 924 pairs, 0 violations)* [84]. For primitive $v$, $n = |v|^2$, $\sigma_v = w - v/n$ with $\langle w, v\rangle = 1$, and $1 \le k < n$ with $n \nmid k^2$:

$$\operatorname{dist}(k\sigma_v, L_v)^2 = \min\{|y|^2 : y \in \mathbb Z^3,\ \langle y, v\rangle = k\} - k^2/n \ \ge\ 1 - \{k^2/n\} \ \ge\ 1/n.$$

The constraint is the discriminant form $|\xi|^2 \equiv -k^2/n \pmod 1$ on $L_v^{\ast}/L_v$: the analogue of $N^2 \equiv -1 \pmod{t^2}$. With it the run average over $m_0 = \lfloor r|v|\rfloor$ equals the orbit average over $L_v^{\ast}/L_v$ with error $\ll H^{-1/2}(1 + n^{1/8}/\ell_1(v)^{1/2})$ *(proved, mollification in outline)*; the orbit average is not the Lebesgue integral on the torus.

**Theorem A** *(unconditional, proved modulo routine assembly)* [84]: for $H \to \infty$, $H = o(R)$, $\frac1H\int_R^{R+H}f_2(rB)\,dr = \sum_v P_v(R/|v|^2) + o(R^{3/2})$, $P_v$ the per-direction orbit-and-depth average: the registered finite-$r$ law. **Hypothesis E**: equidistribution of the grid $[L_v', \sigma_v']$ in $\mathrm{ASL}(2, \mathbb Z)\backslash\mathrm{ASL}(2, \mathbb R)$ over primitive $v$ in a shell and a direction cell. *Recalled*: Aka–Einsiedler–Shapira, *Integer points on spheres and their orthogonal lattices* (Invent. Math. 2016) and *…and their orthogonal grids* (J. London Math. Soc. 2016) treat exactly this object for fixed $n$ under congruence and split-prime conditions or GRH; the shell version is weaker and not checked. **Theorem B** (ball: $4\pi C_3$) and **Theorem C** (general $K$: $C_3\Omega_3$, by $\mathrm{SL}(2)$-invariance of Haar) are *conditional on E*. Integer radii are not covered.

## 12. Dictionary $\mathbb Z \leftrightarrow \mathbb F_q[t]$: additions (sections 67, 71)

**Field-of-definition law** *(proved from classical theorems; $B$ computed)* [67]. For $G$ whose non-constant coefficients lie in $\mathbb F_{2^d}$, $d$ minimal over the affine orbit, the tower sets over $\mathbb F_{2^{dj}}$ are points of varieties over $\mathbb F_{2^d}$, so $N(j)$ and $PP(j)$ are linear recurrences of order $B$, a geometric invariant of the window's shape. Cost $2^{2Bd} + O(B^3\log r)$ against enumeration $2^r$: **the zeta route wins iff $r > 2Bd$**. At $q = 2$, $n = 6$, $k = 1$: $d = 1$, $B = 4$–$6$, crossover $r > 10$–$12$ (passed); $d = 2$, a window with no affine image over $\mathbb F_2$: $B \ge 5$ on corrected data, crossover $r > 24$, not reached; generic $d = r$: never. Density of such windows $2^{(d - r)(n - k)}$: measure zero. The $\mathbb Z$ side has nothing analogous: $PP(2^r, 2^r + 100]$ for $r = 2, \dots, 60$ has Berlekamp–Massey profile $1, 1, 2, 2, \dots, 30$ *(computed)*.

**Affine symmetry** *(proved; orbit counts registered and matched)* [71]. $\mathrm{AGL}(1, \mathbb F_Q)$ acts on monic polynomials by $F(x) \mapsto \lambda^{-n}F(\lambda x + a)$, preserving the factorisation type, and on windows by an explicit rule (char 2, $n = 6$: $c_1 \mapsto c_1/\lambda$, $c_2 \mapsto (a^2 + c_1a + c_2)/\lambda^2$, $c_3 \mapsto c_3/\lambda^3$). $PP$ is constant on orbits (13 random windows, 0 mismatches). Two prescribed coefficients: exactly 3 orbits for every $r$ (invariant: $c_1 = 0$, or the Artin–Schreier trace of $c_2/c_1^2$), with irreducible count $(Q^4 - Q^2)/6$ in two of them, exact at $r = 3, 4, 5$; three coefficients: $2Q + 1 + \gcd(3, Q - 1)$ orbits (66 at $r = 5$, registered); five: a closed formula matched by enumeration ($104, 650, 4632$ at $r = 2, 3, 4$). So $Q^{n-k}$ windows fold into about $Q^{n-k-2}$ orbits and the parity profile is a function on orbits; for a single generic window this gives nothing. $\mathbb Z$ has no automorphism: every window $(p, p + h]$ is its own case.

**A lesson** [71]. Section 67's "identical counts for $\zeta$ of order 3 and 7 at $r = 12, 18$" was an artefact: PARI's `ffgen(2^r)` is not primitive at $r = 4, 8, 10, 12, 16, 18$, so the element taken as $\zeta$ was $1$. Six terms of two sequences were corrupted and are corrected in [`../gap/h43/seq_d2_corrected.json`](../gap/h43/seq_d2_corrected.json); of a registered 3/3 only one clause was a genuine test, though the equivalence it supported is proved independently. Generators from a library must be checked for the property the derivation uses.

## 13. Where this leaves the gap goal (score 43 of 50, 16:46 UTC, 25 December 2026)

**What the vertex and facet theory is for the gap question.** The window parity costs one hull difference per surviving row [32], the hull's size is the vertex law, and the vertex law is a refereed theorem with an explicit constant: $V = C_v\,\Omega$ for every $C^3$ strictly convex curve averaged over real dilations [70, 72, 73], $C_v = 2I/\pi^2 = 0.54967$ with $I = 2.712520$ an exact union-of-arcs integral [68]. **The hull-size law is the query-cost law of the $x^{1/3}$ wall.** Its universality says that no change of curve, coordinate or normalisation moves the exponent: the affine perimeter is an affine invariant [38], the three faces of the wall are identical [38, 40, 45], the lattice model is closed from both sides [50, 54, 58, 59]. At the primes themselves: **Theorem P** [90, 92] gives, for almost every prime $p$ (density one in every window of length $p^\theta$, $\theta > 7/12$), exactly $c'p^{1/3}\ln(A/z)$ vertices at $p$ and at $p + h$, $c' = 0.69253$, by the integer-$Y$ lemma, Theorem L for the hyperbola *(proved)*, Brun–Titchmarsh and Huxley; refereed, registered 3/3. The three-dimensional law $f_2 \sim C_3\int K^{1/4}dS$ with $C_3 = 0.4900 \pm 0.0004$ [76, 82, 84, 95] is the same statement one dimension up, proved modulo routine assembly and the Einsiedler–Mozes–Shah–Shapira equidistribution on the closed $\mathrm{ASL}(2)$ orbit [87] *(recalled citation)*; registered hulls at $r = 1000$ sit within $0.7\sigma$ of the constant [95].

**The every-prime statement.** It needs one variance bound (V$'$): a power saving in the cluster large sieve, whose trivial bound has no logarithm [86]. The pure-norm cells are a long shifted convolution against a smooth phase at the critical scale; the smooth half is proved (second-derivative test, plain weights done) [94]; the arithmetic fluctuation is Lemma SC$^{\ast}$, equivalent to the binary additive divisor problem in short intervals of length $\le N^{1/2 - \varepsilon}$ with a linear twist (SC$^{\ast\ast}$) [100]; the $s$-dependent weights carry $0.6$ % of the mass [100]. The mixed cells: the integer hull of the hyperbola is the Bombieri–Iwaniec dissection at its critical scale, object for object, but the mechanism does not transfer (floor-coupled multiplier; spacing lemmas count coincidences where phases must cancel); the exact obstruction is a Diophantine pair statement $M_R^{\rm hyp}$ on near-dependent square roots of rationals [97]. The truth: window variance $\asymp T^2$ with no $H$-dependence, the only non-cancelling off-diagonal part the exact same-$n$ resonance, a constant factor $1.4$–$1.6$ [75, 99]; the data satisfy (V$'$) with $\delta \to 1$ [63, 64]. Integer radii of the disc are a different theorem (Kronecker point, frozen orbits, an $(R, H)$-dependent deficit) [79, 93]; $x^2 + y^2 \le N$ and integer $Y$ for the hyperbola are covered [79, 90].

**Prior art** [98] *(recall and local references only; gate agents blocked)*: the disc limit is Balog–Deshouillers 1999 (Zakopane proceedings), unread by us: our formula is a new explicit expression for a known limit, matching all quoted digits; the general-curve constant, the three-dimensional constant, the almost-all theorems and Theorem P: nothing recalled.

**What is open, ranked.**

1. **SC$^{\ast\ast}$** [100]: the short-interval binary additive divisor problem with a linear twist, averaged over sub-blocks; no method below interval length $x^{1/2 + \varepsilon}$ is known to us.
2. **$M_R^{\rm hyp}$** [97]: the weighted count of near-resonant direction pairs with $\|2a\sqrt{\sigma_v} - 2b\sqrt{\sigma_w}\| < C/H$; shares its floor coupling with Hypothesis M [79] and $M_R$ [86].
3. **Reading Balog–Deshouillers** [98]: method, closed form, integer or real radii; our integer-radius deficit [79, 93] says their average is presumably real, $N$-type, or at $H \gg R$.
4. **A closed form for $I$** [68]: the piece on $[0, 2]$ is $\frac32 2^{2/3} - \frac{3}{20}2^{5/3}$; the rest resists identification.
5. **Rung E** [50, 51]: an indirect endpoint encoding of area $o(p)$ or a proof that none exists; the only exit inside the lattice model, unchanged.

**What 43 means.** No step toward polylog cost; the $x^{1/3}$ wall is now a theorem-grade law with its constant, exact at almost every prime, not beaten.

**Lessons, added.** A fixed-direction indicator over consecutive radii is frozen, not averaged [66]; a Cauchy–Schwarz shortcut can be the original sum in disguise [100]; a conflict between two numerics can be two objects with the same name [99]; a Monte Carlo constant quoted to three digits can be noise at the third [95]; the exclusion of a parameter class by analogy can be wrong, and checking the step size settles it [89, 90].
