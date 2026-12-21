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
2. **Hull size grows with dimension** (exact, Bárány–Larman 1998). The convex hull of the lattice points in a convex body of volume $V$ in $\mathbb{R}^d$ has about $V^{(d-1)/(d+1)}$ vertices. A hull walk cannot beat the number of vertices. For $d = 2$ that is $x^{1/3}$ (Sladkey's exponent); for $d = 3$ it is $x^{1/2}$, the barrier itself; for $d \ge 4$ it is above.
3. **Combination** (heuristic). The lowest bit of $\pi(x)$ is the only residue of $\pi$ whose count is $2$-dimensional. $M(x) \bmod 2$ and $\bmod 3$ are $2$-dimensional; $\bmod 4$ and $\bmod 5$ are $3$- and $4$-dimensional. So the square-root barrier for the full functions reappears for every residue except these, and it reappears for a geometric reason: the hull of a $3$-dimensional convex body is as large as the body's square root.

What would break it: a way to count lattice points under a $3$-dimensional convex surface ($abc \le x$) in time $x^{1/2-c}$ by something other than its hull. That is the open problem behind "$\pi(x) \bmod 3$ below the square root" and behind Polymath4's remark that the three-dimensional hyperbola method is poorly understood. Any such algorithm would be a result on the divisor summatory function $D_3(x)$ first, and on primes second.

## 3. Numbers nobody has (computed, cheap to extend)

- $\pi(10^k) \bmod 2$ for $k = 23, \dots, 29$ checks the published records (the last, $\pi(10^{29})$, took years of core time) by an independent method at the cost of days: about 1.2 h for $10^{23}$ on this machine, times 2.8 per decade, so $10^{29}$ in about 25 core-days. $\pi(10^{30}) \bmod 2$ (about 70 core-days) would be the first known bit of an unknown number.
- $M(10^k) \bmod 6$ for $k = 24, \dots, 30$, the first residues of Mertens values beyond $10^{23}$, after a C version of `M_mod3`.
- Equidistribution of $M(x) \bmod 6$ at random $x$ near $10^{27}$: a first statistical look at Mertens values far beyond where they can be computed. Expected: uniform. A deviation would matter; uniformity is a sanity check of the random-walk picture at a new scale.

## 4. The cost law with multiplicities (open, measurable)

Theorem B of the README gives exponent $1/(2k_1 + k_2)$ for a set $K$. With multiplicities the exponents should be read with repetition: $\zeta(s)^2\zeta(3s)^2$ has $k_1 = k_2 = 1$, hence $1/3$; $\zeta(s)^3$ has a third unit coordinate whose slices sum to $x^{5/9}$; seven square coordinates ($\pi \bmod 4$) push the swapped part up to about $x^{1/2}$. A clean statement with proof of the slice bound is the next piece of theory; `nk.py` can measure each case.

## 5. Other rings of coefficients (checked by reasoning, mostly closed)

- $\mathbb{F}_4$ or $\mathbb{Z}[\omega]/(m)$: coefficients outside $\mathbb{Z}/m$ cannot be cleared by $(1-T^k)^c$ with integer $c$; the generators would have to be $(1 - \omega T^k)^{-1}$, whose summatory functions are Liouville-type sums, as hard as $M(x)$. Closed.
- Dirichlet-character twists (values depending on $p \bmod q$): the counts become lattice points in residue classes, still cheap, and this reproduces Polymath4's parity of $\pi(x; a, q)$; but by point 2.1 it cannot lower the dimension. Worth implementing only for the record, not for a gain.
- Polynomial weights $t^n$ (Polymath4's prime polynomial $P_{a,b}(t) \bmod (2, g)$): their Theorem 1.3 is restricted to intervals of length $N^{1/2+c}$ because of the $\mu$ table; the $\mu$-free tower would remove that restriction, giving $P_{a,b}(t) \bmod (2,g)$ for $[N, 2N]$ in $N^{1/2-c}$. It still does not tell $0$ primes from $2$ (their Section 4). Medium effort, modest gain.

## 6. What the parity cannot say (closed)

- Nothing about the size of $M(x)$ or $\pi(x) - \mathrm{li}(x)$: residues carry no size. No route to the Riemann hypothesis or to zero-free regions.
- Nothing about locating primes: parity of an interval cannot distinguish $0$ from $2$ primes (Polymath4). Finding an interval with an odd number of primes deterministically is the open step, unchanged.
- Nothing below $x^{1/3}$ for $2$-dimensional counts: whether $D(x)$ can be computed in $x^{1/3-c}$ is open since Sladkey; every exponent here inherits that floor ($1/4$ for $M \bmod 2$ is below $1/3$ only because the square coordinates shrink the range of the unit one).

## Order of work

1. Validate $M \bmod 3$ (running), add the table, commit.
2. C version of $M \bmod 3$; $M(10^k) \bmod 6$ for $k = 24..27$; the equidistribution sample.
3. Theorem B with multiplicities: statement, slice bound, measurements with `nk.py`.
4. Proof of the $x^{5/12}$ bound for the mod-2 walk (needed to claim anything over Lelechenko's $7/15$).
5. $\pi(10^k) \bmod 2$, $k = 23..29$, in the background over weeks, if wanted.
