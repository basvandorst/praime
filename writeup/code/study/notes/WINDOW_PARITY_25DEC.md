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
