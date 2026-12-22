# Where the parity theory can go

Written 21 December 2026, after [README.md](README.md) (Theorem A mod 2, the hull counter, the measured cost law) and the prior-art reading (Polymath4 2012, Lelechenko 2013). This is the map of what the idea can still unravel, ranked by expected size, each with its status and the barrier it meets. Nothing here is a result unless it says so; "tested" means a script in this folder ran it.

## The idea in one line

A sum of a multiplicative function is hard because of signs. Modulo $m$ the signs disappear into multiplicities: every $1$-unit of $(\mathbb{Z}/m)[[T]]$ is $\prod_k (1-T^k)^{-m_k}$ with $m_k \in \{0,\dots,m-1\}$, so every summatory function $\sum_{n \le x} f(n)$ with $f(p^e) \bmod m$ independent of $p$ is, modulo $m$, a count of lattice points $\#\{\prod_k \prod_{i \le m_k} n_{k,i}^k \le x\}$. Counts under convex curves are cheap (hull walks, $y^{1/3}$ for a plane region). Everything below follows from asking which counts are cheap and which arithmetic quantities become counts.

## 1. Theorem A for every modulus (proved; tested by `theorem_a_modm.py`)

**Statement.** Let $f$ be multiplicative, $f(p^e) \equiv a_e \pmod m$ for all $p$. Define $m_k \in \{0,\dots,m-1\}$ greedily: with $S = 1 + \sum_{e \ge 1} a_e T^e \in (\mathbb{Z}/m)[[T]]$, for $k = 1, 2, \dots$ let $m_k$ be the coefficient of $T^k$ in the current series and replace it by itself times $(1-T^k)^{m_k}$. Then $S = \prod_k (1-T^k)^{-m_k}$ and

$$\sum_{n \le x} f(n) \equiv N(x) := \#\{(n_{k,i})_{k \ge 1,\, i \le m_k} : \prod_{k,i} n_{k,i}^k \le x\} \pmod m .$$

*Proof.* The right-hand side is the summatory function of the multiplicative function with Dirichlet series $\prod_k \zeta(ks)^{m_k}$, whose local factor at every prime is $\prod_k (1-T^k)^{-m_k} = S$, the local factor of $f$ modulo $m$. Both summatory functions are sums over $n \le x$ of values that agree modulo $m$. The greedy step clears the coefficient of $T^k$ because $(1-T^k)^{c} = 1 - cT^k + O(T^{2k})$, and it never disturbs lower coefficients. $\square$

Mod 2 this is Theorem A of the README (all $m_k \in \{0,1\}$). Finitely many exceptional primes are handled as there, by a $P$-smooth correction.

**Instances.**

| $f$ | $m$ | multiplicities $m_k$ ($k = 1, 2, 3, \dots$) | leading count | expected cost |
|---|---|---|---|---|
| $\mu$ | 2 | $1, 1, 0, 1, 0,0,0,1,\dots$ (powers of 2) | $\#\{n_1 n_2^2 n_4^4 \cdots \le x\}$ | $x^{1/4}\log x$ (README) |
| $\mu$ | 3 | $2$ at $k = 1, 3, 9, 27, \dots$ | $\#\{ab\,(cc')^3 (dd')^9 \cdots \le x\}$ | $x^{1/3}\log^2 x$ |
| $\mu$ | 4 | $3$ at $k=1$, $2$ at $k = 2, 4, 8, \dots$ | $\#\{abc\,(mm')^2 \cdots \le x\}$ | $x^{5/9}$ or worse (3-dimensional) |
| $\mu$ | $p$ prime | $p-1$ at $k = 1, p, p^2, \dots$ ($(1-T)^p \equiv 1 - T^p$) | $(p-1)$-dimensional divisor count | grows to $x^{1-o(1)}$ |
| $2^{\omega}$ | 4 | $2$ at $k=1$, $1$ at $k = 2, 4, 8, \dots$ | $\#\{ab\, m_2^2 m_4^4 \cdots \le x\}$ | $x^{5/12}$ ($\pi \bmod 2$, README) |
| $2^{\omega}$ | 8 | $2$ at $k=1$, $7$ at $k=2$, $4$ at $k = 4, 8, \dots$ | seven square coordinates | about $x^{1/2}$ ($\pi \bmod 4$) |
| $3^{\omega}$ | 9 | $3$ at $k = 1$, then higher | 3-dimensional | $x^{5/9}$ ($\pi \bmod 3$) |

The rows for $\mu$ mod 3 and $2^\omega$ mod 8 are new; the $3^\omega$ row is the monograph's "$\pi \bmod 3$ in $x^{5/9}$" and Polymath4's remark that $\pi \bmod 3$ needs $\tau_3$ sums, now with the reason: $3^{\omega(n)} \bmod 9$ is $1$, $3$, $0$ for $\omega = 0, 1, \ge 2$, and the unit-exponent multiplicity is $3$.

**Checks** (`python3 theorem_a_modm.py check`): for $m \in \{2,3,4,5,6,8\}$ and nine functions each ($\mu$, $|\mu|$, $d_2$, $d_3$, $2^\omega$, $\lambda$, three random $a_e$), the representation count $\mathrm{rep}(n) = \#\{\prod n_{k,i}^k = n\}$ equals $f(n)$ modulo $m$ for every $n \le 20000$: 0 failures in 54 cases (pointwise, so every partial sum agrees). Side products read off the multiplicity table: $\sum_{n \le x} d_3(n) \equiv \lfloor x^{1/3} \rfloor \pmod 3$ (multiplicity $1$ at $k = 3$ only), the cube analogue of $\sum d(n) \equiv \lfloor \sqrt{x} \rfloor \pmod 2$; and $\sum_{n \le x} \lambda(n) \equiv \lfloor x \rfloor \pmod 2$, trivially.

**Consequence.** $M(x) \bmod 6$ in about $x^{1/3}$ operations and $O(\log x)$ memory, while $M(x)$ itself costs $x^{3/5}$ (Helfgott–Thompson) and is known only to $10^{23}$ (A084237, [`A084237.txt`](../../../data/study/parity/A084237.txt)). Validation of the mod-3 instance (`python3 theorem_a_modm.py m3 16`): 30 random $x \le 10^6$ and $x = 10^k$, $k \le 7$, against a sieve, 0 failures; $M(10^k) \bmod 3$ for $k \le 16$ against A084237, all agree. Operation counts (Python, `Stat.ops` of the hull walks and direct columns):

| $k$ | $M(10^k) \bmod 3$ | ops | ops$/x^{1/3}$ | time |
|---|---|---|---|---|
| 10 | 1 | 205,197 | 95 | 0.06 s |
| 12 | 2 | 1,446,292 | 145 | 0.44 s |
| 14 | 2 | 9,605,490 | 207 | 3.0 s |
| 16 | 1 | 60,941,932 | 283 | 21.0 s |

ops$/x^{1/3}$ grows by a factor $1.17$ per decade, consistent with $\log^2 x$ ($(16/15)^2 = 1.14$). The C twin (`parity m3 x`) agrees with Python at $10^8, 10^{12}, 10^{16}$ and runs $10^{16}$ in 0.7 s; its results for $k = 17..25$ are in [`results_m3.txt`](../../../data/study/parity/results_m3.txt):

| $k$ | $M(10^k) \bmod 3$ | ops | ops$/x^{1/3}$ | time | agrees with A084237 |
|---|---|---|---|---|---|
| 17 | 2 | 585,039,975 | 1,260 | 2 s | yes |
| 18 | 1 | 1,516,186,170 | 1,516 | 4 s | yes |
| 19 | 0 | 3,891,675,022 | 1,806 | 11 s | yes |
| 20 | 2 | 9,906,002,975 | 2,134 | 28 s | yes |
| 21 | 2 | 25,026,788,058 | 2,503 | 69 s | yes |
| 22 | 2 | 62,805,425,654 | 2,915 | 170 s | yes |
| 23 | 0 | 156,567,788,692 | 3,373 | 415 s | yes |
| 24 | 1 | 388,082,453,266 | 3,881 | 1,012 s | value unknown |
| 25 | 2 | 956,680,232,675 | 4,441 | 2,448 s | value unknown |

All seven known values agree. ops$/x^{1/3}$ grows by a factor $1.15$ per decade, again $\log^2 x$. With the parities $Q(10^{24}) \bmod 2 = 1$ and $Q(10^{25}) \bmod 2 = 0$ (`parity q`, 1.7 s and 3.2 s, in the same file) this gives two residues of Mertens values beyond the last computed one, $M(10^{23})$:

$$M(10^{24}) \equiv 1 \pmod 6, \qquad M(10^{25}) \equiv 2 \pmod 6 \qquad \text{(computed; no independent check exists)} .$$

## 2. The barrier, explained (heuristic, two exact ingredients)

Why can the method get only the lowest bit of $\pi(x)$, and of $M(x)$ only the residues mod 2 and 3 below the square root?

1. **Dimension is forced** (exact). Suppose the building blocks are counts twisted by Dirichlet characters: local factors $(1 - \chi(p)T^k)^{-1}$. A residue mod $m$ of $\mu$ needs the coefficient of $T$ to be $-1 \equiv m-1$ at every prime. At primes $p \equiv 1 \pmod q$ every character is $1$, so the number of unit-exponent factors is $\equiv m-1 \pmod m$, hence at least $m-1$. For $\pi(x) \bmod p$ via $p^{\omega}$ mod $p^2$ the coefficient of $T$ is $p$, so at least $p$ factors. Characters cannot lower the dimension; they can only redistribute it.
2. **Hull size grows with dimension** (two theorems, one heuristic transfer). Andrews (1963): a lattice polytope of volume $V$ in $\mathbb{R}^d$ has $O(V^{(d-1)/(d+1)})$ vertices. Bárány–Larman (1998): for a ball, and more generally a convex body with smooth boundary of positive curvature, dilated by $r$, the hull of its lattice points has $\asymp r^{d(d-1)/(d+1)} = V^{(d-1)/(d+1)}$ vertices, so the upper bound is attained. For $d = 2$ the exponent is $1/3$, for $d = 3$ it is $1/2$, for $d \ge 4$ above. The regions here, $\{ab \le x\}$ and $\{abc \le x\}$ cut to a box, are neither compact nor of bounded curvature, so the transfer is heuristic; for the hyperbola it agrees with Sladkey's $x^{1/3}$ step count, for $\{abc \le x\}$ nothing is proved. The statement "a walk cannot beat the number of vertices" holds for algorithms that visit every hull vertex (all the walks in this folder do); an algorithm that summed over hull edges in batches would not be bound by it. Self-review of 21 December 2026, main session: the earlier text called this ingredient exact; it is exact only for smooth bodies.
3. **Combination** (heuristic). The lowest bit of $\pi(x)$ is the only residue of $\pi$ whose count is $2$-dimensional. $M(x) \bmod 2$ and $\bmod 3$ are $2$-dimensional; $\bmod 4$ and $\bmod 5$ are $3$- and $4$-dimensional. So the square-root barrier for the full functions reappears for every residue except these, and it reappears for a geometric reason: the hull of a $3$-dimensional convex body is as large as the body's square root. Also under review: ingredient 1 assumes count-type building blocks (nonnegative multiplicities); cheap blocks with $p$-dependent local factors such as $n \mapsto n^j$ reduce, modulo $m$, to characters of $(\mathbb{Z}/m)^{\ast}$ and are covered, but the class is an assumption, not a theorem about all sublinear algorithms.

What would break it: a way to count lattice points under a $3$-dimensional convex surface ($abc \le x$) in time $x^{1/2-c}$ by something other than its hull. That is the open problem behind "$\pi(x) \bmod 3$ below the square root" and behind Polymath4's remark that the three-dimensional hyperbola method is poorly understood. Any such algorithm would be a result on the divisor summatory function $D_3(x)$ first, and on primes second.

## 3. Numbers nobody has (computed, cheap to extend)

- $\pi(10^k) \bmod 2$ for $k = 23, \dots, 29$ checks the published records (the last, $\pi(10^{29})$, took years of core time) by an independent method at the cost of days: about 1.2 h for $10^{23}$ on this machine, times 2.8 per decade, so $10^{29}$ in about 25 core-days. $\pi(10^{30}) \bmod 2$ (about 70 core-days) would be the first known bit of an unknown number.
- $M(10^k) \bmod 6$ for $k = 24, \dots, 30$, the first residues of Mertens values beyond $10^{23}$, after a C version of `M_mod3`.
- Equidistribution of $M(x) \bmod 6$ at random $x$ near $10^{27}$: a first statistical look at Mertens values far beyond where they can be computed. Expected: uniform. A deviation would matter; uniformity is a sanity check of the random-walk picture at a new scale.
  - **Done at $10^{21}$–$10^{22.5}$ (night of 21/22 Dec 2026, pre-registered in [`sample_mod6.sh`](sample_mod6.sh), analysed with [`mod6_analyze.py`](mod6_analyze.py); data [`mod6_samples.txt`](../../../data/study/parity/mod6_samples.txt)).** 102 of the planned 120 samples finished before the 12-hour timeout (about 8 minutes per sample, each with $M(x)$ and $M(2x)$ mod 6; $x$ log-uniform in $[10^{21}, 10^{22.5}]$, seed 1). $M(x) \bmod 6$: counts 13, 15, 22, 14, 19, 19 over the classes 0–5, $\chi^2 = 3.65$ on 5 degrees of freedom (rule: below 11.07): uniform. $M(2x) \bmod 6$: 15, 8, 17, 26, 18, 18, $\chi^2 = 9.88$: uniform. The pair $(M(x), M(2x)) \bmod 6$: $\chi^2$ of independence 14.89 on 25 degrees of freedom (rule: below 37.65; cells of 2.8 expected, so the approximation is rough): independent; $M(x) \equiv M(2x)$ in 14 of 102 cases (17.0 expected). Both registered readings pass. These are the first statistics of Mertens values beyond the computed range ($10^{23}$); the random-walk picture holds there to the precision of 102 draws (a class frequency is known to about $\pm 0.04$).

## 4. The cost law: one rule (heuristic with a proved half; measured)

[PROOF_512.md](PROOF_512.md): the number of hull vertices above a convex curve $f$ on $[c_1, c_2]$ is about $\int \min(1, |f''|^{1/3})\,dx$ (one vertex per column while the curve bends more than two units per column, proved; heuristic between one and two, the affine-perimeter density after that). Exact vertex counts (`hull_vertices.py`) confirm it over eight decades for the hyperbola ($Y^{1/3}\log Y$) and for $y = Y/x^2$ ($Y^{1/4}$, not the $Y^{1/3}$ a naive affine perimeter gives). Under this rule the whole cost bookkeeping follows: $G(Z)$ in $Z^{5/12}\log Z$, $\pi \bmod 2$ in $x^{5/12}\log x$, $Q$ in $y^{1/4}\log y$, $M \bmod 3$ in $x^{1/3}\log^{2..3}x$, and Theorem B's $1/(2k_1+k_2)$ by one integral.

With multiplicities the exponents are read with repetition: $\zeta(s)^2\zeta(3s)^2$ has $k_1 = k_2 = 1$, hence $1/3$; $\zeta(s)^3$ has a third unit coordinate whose slices sum to $x^{5/9}$; seven square coordinates ($\pi \bmod 4$) push the swapped part up to about $x^{1/2}$. Measurements with [`nk_mult.py`](nk_mult.py) (validated against the representation table, 2380 checks, 0 failures):

| case (multiplicities) | predicted | ops at $10^8, 10^{10}, 10^{12}, 10^{14}, 10^{16}$ | local slopes |
|---|---|---|---|
| $D_2$ $\{1{:}2\}$ | $1/3$ ($+\log$) | 8,063; 49,939; 299,549; 1,717,040; 9,595,075 | 0.396, 0.389, 0.379, 0.374 |
| $D_3$ $\{1{:}3\}$ | $5/9$ ($+\log$) | 542,430; 9,399,871; 152,619,969; 2,391,597,615 | 0.619, 0.605, 0.598 |
| $\mu \bmod 3$ $\{1{:}2, 3{:}2\}$ | $1/3$ ($+\log^2$) | 68,387; 597,058; 4,708,258; 34,741,703; 242,568,197 | 0.471, 0.448, 0.434, 0.422 |
| $D_3$ and a cube $\{1{:}3, 3{:}1\}$ | $5/9$ | 924,058; 16,722,753; 280,400,796; 4,490,603,998 | 0.629, 0.612, 0.602 |
| squarefree $\{1{:}1, 2{:}1, 4{:}1, 8{:}1\}$ | $1/4$ ($+\log$) | 3,429; 17,732; 83,495; 356,381; 1,478,619 | 0.357, 0.336, 0.315, 0.309 |
| $\{1{:}1, 3{:}1, 9{:}1\}$ | $1/5$ | 303; 1,025; 3,179; 9,100; 25,547 | 0.265, 0.246, 0.228, 0.224 |
| $\pi \bmod 2$, naive slices $\{1{:}2, 2{:}1, 4{:}1, 8{:}1\}$ | $1/2$ naive ($5/12$ with the swap of `gcount.G`) | 190,743; 2,198,871; 23,966,465 | 0.531, 0.519 |
| $\mu \bmod 4$, naive slices $\{1{:}3, 2{:}2, 4{:}2\}$ | $\ge 5/9$ | 9,608,893; 224,509,752 | 0.684 |

Every slope falls toward its predicted exponent from above, with the logarithms of the rule slowing the approach ($\mu \bmod 3$ carries $\log^2$, hence the slowest). The two naive-slice rows show the $x^{1/2}$ of enumerating square coordinates without the swap; they are not the cost of the method, only of this counter.

## 4b. What the sieve knows about the signs (read 21 December 2026, Helfgott–Thompson arXiv 2101.08773)

Every elementary algorithm for $M(x)$ starts from an identity of Vaughan type,

$$M(x) = 2M(\sqrt x) - \sum_{m_1, m_2 \le \sqrt x} \mu(m_1)\mu(m_2)\left\lfloor \frac{x}{m_1 m_2}\right\rfloor ,$$

computes the table of $\mu(n)$ for $n \le \sqrt x$ by a sieve ($x^{1/2}$ work, the cheap part of a route that costs $x^{3/5}$ in total, and the part that "knows the signs"), and then compresses the bilinear sum; Deléglise–Rivat get $x^{2/3}$, Helfgott–Thompson $x^{3/5}$ by a local linear approximation of $x/(m_1 m_2)$ and Diophantine bookkeeping of the floor. So the sieve knows nothing clever about the signs: it writes down the first $\sqrt x$ of them, and $M(x)$ is a quadratic form in them. The compression is all in the floor function, the same geometry as our hulls, one dimension up.

**Three square roots, one heuristic.** The floor of every route to $M(x)$ or $\pi(x)$ is $x^{1/2}$: the sign table below $\sqrt x$ (elementary), the zeros below height $\sqrt x$ (Lagarias–Odlyzko, error $x/T$), and the hull of the three-dimensional body (section 2). Hypothesis: these are the same count. Specifying the multiplicative structure of $[1, x]$ to unit resolution takes about $\sqrt x$ independent quantities, whichever basis one uses (primes, zeros, or lattice directions), exactly as trial division needs the primes to $\sqrt x$. Below that floor only functions of the signs that forget most of them are reachable, and modulo $m$ the forgetting is total (Theorem A), which is why residues are cheap and the value is not. Status: heuristic; a proof would be a lower bound on the complexity of $M(x)$, which no one has.

## 5. Other rings of coefficients (checked by reasoning, mostly closed)

- $\mathbb{F}_4$ or $\mathbb{Z}[\omega]/(m)$: coefficients outside $\mathbb{Z}/m$ cannot be cleared by $(1-T^k)^c$ with integer $c$; the generators would have to be $(1 - \omega T^k)^{-1}$, whose summatory functions are Liouville-type sums, as hard as $M(x)$. Closed.
- Dirichlet-character twists (values depending on $p \bmod q$): the counts become lattice points in residue classes, still cheap, and this reproduces Polymath4's parity of $\pi(x; a, q)$; but by point 2.1 it cannot lower the dimension. Worth implementing only for the record, not for a gain.
- Polynomial weights $t^n$ (Polymath4's prime polynomial $P_{a,b}(t) \bmod (2, g)$): their Theorem 1.3 is restricted to intervals of length $N^{1/2+c}$ because of the $\mu$ table; the $\mu$-free tower would remove that restriction, giving $P_{a,b}(t) \bmod (2,g)$ for $[N, 2N]$ in $N^{1/2-c}$. It still does not tell $0$ primes from $2$ (their Section 4). Medium effort, modest gain.

## 6. What the parity cannot say (closed)

- Nothing about the size of $M(x)$ or $\pi(x) - \mathrm{li}(x)$: residues carry no size. No route to the Riemann hypothesis or to zero-free regions.
- Nothing about locating primes: parity of an interval cannot distinguish $0$ from $2$ primes (Polymath4). Finding an interval with an odd number of primes deterministically is the open step, unchanged.
- Nothing below $x^{1/3}$ for $2$-dimensional counts: whether $D(x)$ can be computed in $x^{1/3-c}$ is open since Sladkey; every exponent here inherits that floor ($1/4$ for $M \bmod 2$ is below $1/3$ only because the square coordinates shrink the range of the unit one).

## Order of work

1. Done: $M \bmod 3$ validated to $10^{23}$, C version, $M(10^{24}), M(10^{25}) \bmod 6$.
2. Done: the cost rule (PROOF_512.md), Theorem B with multiplicities measured (`nk_mult.py`), the barrier text reviewed.
3. Done (22 Dec 2026): the equidistribution sample of $M(x) \bmod 6$ at $10^{21}$–$10^{22.5}$ (102 samples, uniform and pair-independent, section 3). Open: $M(10^k) \bmod 6$ for $k = 26..28$.
4. Done: the vertex count of H is proved (PROOF_H.md, elementary Farey count, checked). Open: the amortised mediant bound of the walk; then $5/12$ is a theorem and beats Lelechenko's $7/15$.
5. Open: $\pi(10^k) \bmod 2$, $k = 23..29$, in the background over weeks, if wanted.
