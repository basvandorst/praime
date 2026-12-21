# The exponent law $\theta(m)$: what each residue of $M(x)$ costs (21 December 2026)

Question: Theorem A ([RESEARCH.md](RESEARCH.md) section 1) turns $\sum_{n \le x} f(n) \bmod m$ into a lattice count. Which residues are cheap, which are not, and can the cheap ones be combined to recover $M(x)$ exactly? Code: [`theorem_a_modm.py`](theorem_a_modm.py) (`mult_from_a`), [`nk_mult.py`](nk_mult.py) (measured slopes in section 4 of RESEARCH.md).

## 1. The multiplicity vectors (computed, $E = 20$)

Greedy clearing of $1 - T$ (for $\mu$) and of $(1+T)/(1-T)$ (for $2^{\omega}$) in $(\mathbb{Z}/m)[[T]]$:

| $m$ | $\mu \bmod m$: $\{k : m_k\}$ | units | $2^{\omega} \bmod m$: $\{k : m_k\}$ | units |
|---|---|---|---|---|
| 2 | 1:1, 2:1, 4:1, 8:1, 16:1 | 1 | (empty: $2^{\omega} \equiv [n = 1]$) | 0 |
| 3 | 1:2, 3:2, 9:2 | 2 | 1:2, 2:2, 6:2, 18:2 | 2 |
| 4 | 1:3, 2:2, 4:2, 8:2, 16:2 | 3 | 1:2, 2:3, 4:2, 8:2, 16:2 | 2 |
| 5 | 1:4, 5:4 | 4 | 1:2, 2:4, 10:4 | 2 |
| 6 | 1:5, 2:3, 3:4, 4:3, 6:2, 8:3, 9:4, 12:2, 16:3, 18:2 | 5 | 1:2, 2:5, 4:3, 6:4, 8:3, 12:2, 16:3, 18:4 | 2 |
| 7 | 1:6, 7:6 | 6 | 1:2, 2:6, 14:6 | 2 |
| 8 | 1:7, 2:4, 4:4, 8:4, 16:4 | 7 | 1:2, 2:7, 4:4, 8:4, 16:4 | 2 |
| 9 | 1:8, 3:6, 9:6 | 8 | 1:2, 2:8, 6:6, 18:6 | 2 |
| 11 | 1:10, 11:10 | 10 | 1:2, 2:10 | 2 |
| 12 | 1:11, 2:6, 3:8, 4:6, 6:4, 8:6, 9:8, 12:4, 16:6, 18:4 | 11 | 1:2, 2:11, 4:6, 6:8, 8:6, 12:4, 16:6, 18:8 | 2 |

Pattern (proved for prime $m = p$): $\mu \bmod p$ is $\{1 : p-1,\ p : p-1,\ p^2 : p-1, \dots\}$, because $(1-T)^{-(p-1)} = (1-T)(1-T)^{-p} \equiv (1-T)(1-T^p)^{-1} \pmod p$, and the same step repeats at $T^p$. The vector of $\mu \bmod m$ is the CRT merge of its prime-power parts only for the units; the higher multiplicities mix.

## 2. Lower bound: the forced dimension (proved for count-type blocks)

**Lemma.** Let $f$ be multiplicative with $f(p) = c$ for all $p$ and let $1 + \sum a_e T^e$ be its local factor. Any representation $\prod_k (1 - T^k)^{-m_k}$ with integers $m_k \ge 0$ (a count of tuples) has $m_1 \equiv c \pmod m$, hence $m_1 \ge c \bmod m$. For $\mu$, $c = -1$, so $m_1 \ge m - 1$; for $2^{\omega}$, $c = 2$, so $m_1 \ge 2$ for every $m \ge 3$.

Proof: the coefficient of $T$ in the product is $m_1$. $\square$

Twists by Dirichlet characters do not help: at the primes $p \equiv 1 \pmod q$ all characters mod $q$ equal $1$, and the lemma applies there (RESEARCH.md section 2, ingredient 1). What the lemma does not cover: algorithms that are not counts of tuples with nonnegative multiplicities. That is an assumption about the method, not a theorem about all algorithms.

So the residue $M(x) \bmod m$ is a $(m-1)$-dimensional unit count (with square and higher coordinates on top), while $\sum 2^{\omega(n)} \bmod m$ is two-dimensional for every $m$, with $m - 1$ square coordinates. The second fact is new to this folder: the dimension of $2^{\omega}$ does not grow with $m$; its cost moves into the squares (Lelechenko's $x^{7/15}$ for the exact sum is the same phenomenon seen from the other side).

## 3. Upper bounds: slicing (proved from the hyperbola walk) and the hull floor (theorem plus transfer)

**Slicing.** Count $\{n_1 \cdots n_d \le x\}$ by its smallest coordinate $a \le x^{1/d}$ and a $(d-1)$-dimensional count of size $x/a$. If the $(d-1)$-dimensional count costs $(x/a)^{\theta_{d-1}}$, the total is $x^{\theta_{d-1}} \cdot x^{(1 - \theta_{d-1})/d}$, so $1 - \theta_d = \frac{d-1}{d}(1 - \theta_{d-1})$, and with $\theta_2 = 1/3$ (the hyperbola walk, PROOF_H.md plus the amortisation assumption of PROOF_512.md):

$$\theta_d^{\mathrm{slice}} = 1 - \frac{4}{3d}: \qquad \tfrac13,\ \tfrac59,\ \tfrac23,\ \tfrac{11}{15},\ \dots$$

Status: proved conditional on the $d = 2$ cost. Measured: $D_3$ slope $0.619, 0.605, 0.598$ falling to $5/9$ (RESEARCH.md section 4).

**Hull floor.** Andrews (1963): a lattice polytope of volume $V$ in $\mathbb{R}^d$ has $O(V^{(d-1)/(d+1)})$ vertices; Bárány–Larman (1998): attained for smooth strictly convex bodies. The region $\{n_1 \cdots n_d \le x\}$ cut to $[1, x]^d$ has volume $x \log^{d-1} x/(d-1)!$. Transfer (heuristic: the region is neither compact nor of bounded curvature) gives

$$\theta_d^{\mathrm{hull}} = \frac{d-1}{d+1} = 1 - \frac{2}{d+1}: \qquad \tfrac13,\ \tfrac12,\ \tfrac35,\ \tfrac23,\ \dots$$

up to logarithms. The two agree only at $d = 2$. For $d = 3$ the hull has about $x^{1/2}$ vertices but no known walk visits them in that time; the gap $5/9$ versus $1/2$ is exactly Polymath4's "three-dimensional hyperbola method is poorly understood". Any algorithm visiting every hull vertex is bounded below by $\theta_d^{\mathrm{hull}}$ (heuristic transfer); slicing is bounded above by $\theta_d^{\mathrm{slice}}$ (proved given $d = 2$).

Per residue of $\mu$, with $d = p - 1$ units (squares and higher coordinates assumed absorbable, as for $\bmod 2$ and $\bmod 3$):

| $p$ | $d$ | $\theta^{\mathrm{hull}}$ | $\theta^{\mathrm{slice}}$ |
|---|---|---|---|
| 2 | 1 (+squares) | $5/12$ (PROOF_512) | $5/12$ |
| 3 | 2 | $1/3$ | $1/3$ |
| 4 ($=2^2$) | 3 | $1/2$ | $5/9$ |
| 5 | 4 | $3/5$ | $2/3$ |
| 7 | 6 | $5/7$ | $7/9$ |

## 4. Recovering $M(x)$ by CRT (computed estimate)

Exact recovery needs $\prod m_i > 2 \max |M(y)|$, $y \le x$. Unconditionally the best elementary bound is $|M(x)| \le x/4345$ (Cohen–Dress–El Marraki 1996, cited in Helfgott–Thompson); under RH $|M(x)| \le x^{1/2 + o(1)}$; the empirical $0.571\sqrt x$ (Hurst 2018) holds only to $10^{16}$, so it is not usable in a proof. In every case the moduli $2, 3, 4$ give at most $12$, and the next residue, mod $5$, already costs at least $x^{3/5}$ (hull floor) and $x^{2/3}$ by slicing. Mod $7$ costs more. So:

- The CRT route is never below $x^{3/5}$, which is Helfgott–Thompson's exponent. The coincidence $\theta_4^{\mathrm{hull}} = 3/5$ is noted, not explained.
- The sieve's advantage is not "knowing signs": its $\sqrt x$ table of $\mu$ is a $2$-dimensional object ($\mu(n)$ for $n \le \sqrt x$ is $\sum_{d^2 \mid n} \mu(d) \cdot$ the parity of $\omega$, computed by a sieve, i.e. by the same hyperbola-type counts) and the $x^{3/5}$ is spent on the bilinear floor sum, one dimension up. Counting mod $m$ forgets the signs by design; the sieve keeps $\sqrt x$ of them and pays $x^{3/5}$ to combine them. Both floors are statements about $3$-dimensional lattice geometry.
- The one residue that could still fall: $M(x) \bmod 4$ (and hence $\bmod 12$) is a $3$-unit count; slicing gives $x^{5/9}$ **if** the square coordinates of multiplicity $2$ can be swapped as in `gcount.G` (not done; the naive counter measures $0.684$). That would put $M(x) \bmod 12$ at $x^{5/9} < x^{3/5}$, below every exact method. Heuristic, and the only concrete target this note produces.

## Verdict

- Forced dimension $m - 1$ for $\mu \bmod m$, and $2$ for $2^{\omega} \bmod m$ at every $m$: **proved** for count-type blocks (Lemma), characters included; not a theorem about all algorithms.
- $\theta_d^{\mathrm{slice}} = 1 - 4/(3d)$: **proved given $\theta_2 = 1/3$**; agrees with the measured $D_3$ slope.
- $\theta_d^{\mathrm{hull}} = (d-1)/(d+1)$: Andrews and Bárány–Larman are **theorems**; the transfer to our unbounded regions is **heuristic**.
- CRT recovery of $M(x)$ from cheap residues: **not possible below $x^{3/5}$** under these bounds (computed from the table; unconditional bound $x/4345$).
- Open: $M(x) \bmod 4$ in $x^{5/9}$ by a swap of the doubled square coordinates; a walk of the $3$-dimensional hull in time $x^{1/2}$.
