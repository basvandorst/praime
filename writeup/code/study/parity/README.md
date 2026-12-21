# Parity of $\pi(x)$ and of $M(y)$ below the square root, without a $\mu$ table

**In short.** Two parities that are usually computed in $\sqrt{x}$ time can be computed from lattice-point counts under convex curves alone, with no sieve and no table of $\mu$:

1. $\pi(x) \bmod 2$ in measured cost $\approx x^{0.45}$ at $x = 10^{14}$ and falling (predicted $x^{5/12}\log x$), memory $O(\log x)$. Checked against the known $\pi(10^k)$ for every $k \le 17$.
2. $Q(y) \bmod 2$, the parity of the number of squarefree integers up to $y$, which equals $M(y) \bmod 2$, the parity of the Mertens function, in cost $\approx y^{1/4}\log y$. Checked against OEIS A071172 for every $10^k$, $k \le 26$ (the b-file reaches $10^{36}$).

Both rest on one identity read modulo 2, $|\mu(k)| = \sum_{e^2 \mid k} \mu(e)$, iterated until no $\mu$ is left, and on one routine: counting lattice points under a convex decreasing curve by walking the lower convex hull of the lattice points *above* the curve (Stern–Brocot refinement, Sladkey-type). The route was proposed, without code, in the generated monograph of 19 December 2026 ([note](../notes/monograph-2026-12-19.md)); the implementation, the decomposition in the form used here and all checks are ours.

**Status.** Computed. The identities are proved (below). The complexity is measured, not proved: the local exponent of the operation count is still above $5/12$ at $10^{15}$ because of the logarithm. Prior art, read on 21 December 2026 (section [Prior art](#prior-art) below): the parity of $\pi$ below the square root is the subject of Polymath4 (Tao–Croot–Helfgott 2012, short intervals only) and of Lelechenko 2013, who sums $2^{\omega(n)}$ exactly in $x^{7/15+\varepsilon}$ and whose framework, read modulo 2, is the finite-product case of Theorem A. What is new to us after that reading: the removal of $\mu$ altogether (no Mertens values, $O(\log x)$ memory), the exponent $5/12$ in place of $7/15$ (measured, not proved), the infinite-product case of Theorem A (Lelechenko's stated open direction), and the $y^{1/4}$ count for $M(y) \bmod 2$. Oliveira e Silva's "Efficient computation of the parity of the prime counting function" (cited as in preparation in 2012) could not be found in print.

## Files

- [`hull.py`](hull.py): the lattice-point counter `hull_count(x_lo, x_hi, fl, inside, steeper)` $= \sum_{c=x_\mathrm{lo}}^{x_\mathrm{hi}} \lfloor f(c) \rfloor$ for a convex decreasing $f$ given by three exact integer predicates; curves `hyperbola` ($y = Y/x$), `inv_square` ($b = Y/r^2$), `sqrt_curve` ($r = \sqrt{Y/b}$). Running it as a script tests 600 random ranges against brute force (0 failures in 1,800 tests over three seeds).
- [`gcount.py`](gcount.py): $D(Y)$ by the hull, $T(Y, r_1, r_2) = \sum_{r=r_1}^{r_2} \lfloor Y/r^2 \rfloor$, and $G(Z) = \#\{a < b : abr^2 \le Z\}$ by the decomposition below; `check` mode compares with the direct sum.
- [`parity.py`](parity.py): the two towers; `pi K` checks $\pi(10^k) \bmod 2$ against A006880 for $k \le K$, `q K bfile` checks $Q(10^k) \bmod 2$ against A071172. [`gscale.py`](gscale.py): operation counts of $G(Z)$ by part.
- [`parity.c`](parity.c): the C twin of the three Python files (128-bit integers, arguments up to about $10^{30}$), about 80 times faster; `g Z [1]` (with the direct check), `pi x`, `q y`, `m3 x` ($M(x) \bmod 3$). [`run_big.sh`](run_big.sh): the large validated runs, output in [`../../../data/study/parity/results_c.txt`](../../../data/study/parity/results_c.txt).
- [`PROOF_512.md`](PROOF_512.md) with [`hull_vertices.py`](hull_vertices.py): the cost rule (hull vertices $\asymp \int \min(1, |f''|^{1/3})$, measured over eight decades) and the conditional proof of the $Z^{5/12}\log Z$ bound; [`PROOF_H.md`](PROOF_H.md): the vertex count of that rule proved (Farey count). [`nk_mult.py`](nk_mult.py): the cost law with multiplicities.
- [`theorem_a_modm.py`](theorem_a_modm.py) and [`RESEARCH.md`](RESEARCH.md): Theorem A for every modulus $m$ (multiplicities instead of a set), its checks, $M(x) \bmod 3$ in $x^{1/3}\log^2 x$, the dimension barrier, and the map of further directions.
- [`../../../data/study/parity/A006880_bfile.txt`](../../../data/study/parity/A006880_bfile.txt): $\pi(10^n)$, $n \le 29$ (OEIS, CC BY-SA 4.0).
- [`../../../data/study/parity/A071172_bfile.txt`](../../../data/study/parity/A071172_bfile.txt): Pawlewicz's table $Q(10^n)$, $n \le 36$ (OEIS, CC BY-SA 4.0).

## The math

**Identity 1** (proved; checked in `../notes/monograph_dec19_check.py`). Let $V(x) = \#\{1 \le u < v : uv \le x,\ \gcd(u, v) = 1\}$ and $D_{half}(Y) = \#\{1 \le a < b : ab \le Y\}$. Each $n \ge 2$ with $\omega(n) = r$ has $2^{r-1}$ coprime factorisations $n = uv$, $u < v$, so $V(x) = \sum_{2 \le n \le x} 2^{\omega(n)-1} \equiv \#\{\text{prime powers} \le x\} = \sum_{j \ge 1} \pi(x^{1/j}) \pmod 2$. Möbius inversion on the gcd gives $V(x) = \sum_{k \le \sqrt{x}} \mu(k) D_{half}(\lfloor x/k^2 \rfloor)$.

**Identity 2** (proved). Modulo 2, $\mu(k) \equiv |\mu(k)| = \sum_{e^2 \mid k} \mu(e)$. Substituting and regrouping,

$$\sum_{k} |\mu(k)|\, F(k^2) = \sum_e \mu(e) \sum_m F(e^4 m^2) \equiv \sum_e |\mu(e)| \sum_m F(e^4 m^2) \pmod 2,$$

and the same step on $e$ with $|\mu(e)| = \sum_{t^2 \mid e} \mu(t)$ produces exponents $8, 16, \dots$ With $F(k^2) = D_{half}(\lfloor x/k^2 \rfloor)$ and $G(Z) = \sum_{m \ge 1} D_{half}(\lfloor Z/m^2 \rfloor) = \#\{(a, b, m) : a < b,\ abm^2 \le Z\}$:

$$\sum_{j \ge 1} \pi(x^{1/j}) \equiv \sum_{t_2^4 t_3^8 t_4^{16} \cdots \le x} G\!\left(\left\lfloor \frac{x}{t_2^4 t_3^8 t_4^{16} \cdots} \right\rfloor\right) \pmod 2 .$$

The depth is $\log_2 \log_2 x$; the number of $G$-terms is about $\zeta(4)\zeta(8)\cdots\, x^{1/4}$; the cost is dominated by the term $t_2 = t_3 = \cdots = 1$ because $\sum_t t^{-4 \cdot 5/12}$ converges. Then $\pi(x) \equiv \sum_j \pi(x^{1/j}) - \sum_{j \ge 2} \pi(x^{1/j})$, with the smaller parities by recursion (sieve table below $2^{20}$).

**Identity 3** (proved). $Q(y) = \sum_{d \le \sqrt{y}} \mu(d) \lfloor y/d^2 \rfloor$. The same two steps give

$$Q(y) \equiv \sum_{e_2^4 e_3^8 \cdots \le y} S_{sq}\!\left(\left\lfloor \frac{y}{e_2^4 e_3^8 \cdots} \right\rfloor\right) \pmod 2, \qquad S_{sq}(Z) = \sum_{t \le \sqrt{Z}} \lfloor Z/t^2 \rfloor ,$$

and $Q(y) = \sum_{n \le y} \mu(n)^2 \equiv \sum_{n \le y} \mu(n) = M(y) \pmod 2$.

**Decomposition of $G(Z)$** (proved; checked against the direct sum for 40 values below $3 \cdot 10^7$ and for $10^8, 10^9, 10^{10}$). Let $H(Z) = \#\{(a, b, m) : abm^2 \le Z\}$ without ordering, $N = \lfloor \sqrt{Z} \rfloor$, $R = \lfloor Z^{1/4} \rfloor$. Then $G(Z) = (H(Z) - D(N))/2$, since the diagonal $a = b$ counts $\#\{am \le N\} = D(N)$, and

$$H(Z) = \sum_{m \le R} D(\lfloor Z/m^2 \rfloor) + 2 \sum_{a \ge 1,\ \lfloor N/a \rfloor > R} \Big[ T\big(\lfloor Z/a \rfloor,\ R+1,\ \lfloor N/a \rfloor\big) - a\,(\lfloor N/a \rfloor - R) \Big] + \sum_{m = R+1}^{N} \lfloor N/m \rfloor .$$

The middle term counts $(a, b, m)$ with $m > R$ and $a < b$: for fixed $a$, $b = \lfloor Z/(am^2) \rfloor$ exceeds $a$ exactly for $m \le N/a$, and $m > R$ forces $a < Z^{1/4}$. The last term is the diagonal with $m > R$.

**Cost bookkeeping** (heuristic, from the curvature integrals; this is what the measurement tests). $D(Y)$ by the hull costs about $Y^{1/3}$ (Sladkey), so the first sum is $\sum_{m \le R} (Z/m^2)^{1/3} \approx 3 Z^{1/3} R^{1/3} = 3 Z^{5/12}$. $T(Y, R+1, \cdot)$ walks $b = Y/r^2$ from the unit-slope point $r_s = (2Y)^{1/3}$ down to $R$, cost $\approx \int_R^{r_s} (6Y/r^4)^{1/3}\, dr \approx 3 (6Y)^{1/3} R^{-1/3}$, and the flat part $r > r_s$ by rows $b$ under $r = \sqrt{Y/b}$, cost $\approx Y^{2/9}$; summed over $a < Z^{1/4}$ with $Y = Z/a$ both give $Z^{5/12}$. The logarithm comes from the Stern–Brocot descents.

**The hull walk** (`hull.py`). Vertices are the lowest lattice points above the curve, $P = (x, \lfloor f(x) \rfloor + 1)$. Walking left, keep a direction `lo` (flatter, pointing below the curve, and whose ray never re-enters the region above the curve) and a stack of directions ending at `hi` (steeper, pointing above the curve), consecutive ones being Farey neighbours. Refine with mediants: a mediant that points above the curve is pushed; one that points below is adopted as `lo` unless the curve at its endpoint is steeper than it, which means its ray never re-enters and `hi` is the edge. Runs on the `lo` side are found by exponential plus binary search (this is what keeps the steep end at $O(\log)$ per column; a run on the `hi` side must push every element, or the neighbour property breaks, which we first got wrong). An edge $(dx, dy)$ from $(x, y)$ contributes $dx\,(y - 1) + (dx - 1)(dy + 1)/2$ points, the number of lattice points strictly below the edge in its $dx$ columns. Why the count is exact (proved): the region $C = \{(x, y) : y > f(x)\}$ above a convex $f$ is convex, so the convex hull of the outside lattice points $O = C \cap \mathbb{Z}^2$ (restricted to the column range) lies inside $C$ and contains no inside point; hence in every column the inside lattice points are exactly those strictly below the lower hull $L$ of $O$, and their number is $\lceil L(c) \rceil - 1$. The remaining claim, that the Stern–Brocot walk produces the lower hull of $O$ edge by edge, is the classical part (Sladkey's successive approximation in the form used for $\sum \lfloor n/i \rfloor$); here it is established empirically by the 1,800 random brute-force tests on three curves and by every validation below.

## Measurements

Operation counts are calls of the two curve predicates plus the lengths of the direct loops. Pure Python on one core.

$G(Z)$ alone (`gscale`), compared with $\sqrt{Z}$ and with $Z^{5/12}$:

| $Z$ | ops | ops$/\sqrt{Z}$ | ops$/Z^{5/12}$ | local exponent | time |
|---|---|---|---|---|---|
| $10^{8}$ | 75,757 | 7.58 | 35.2 | | 0.0 s |
| $10^{9}$ | 231,598 | 7.32 | 41.2 | 0.485 | 0.1 s |
| $10^{10}$ | 699,712 | 7.00 | 47.7 | 0.480 | 0.2 s |
| $10^{11}$ | 2,067,279 | 6.54 | 54.0 | 0.471 | 0.7 s |
| $10^{12}$ | 6,020,920 | 6.02 | 60.2 | 0.464 | 1.9 s |
| $10^{13}$ | 17,315,348 | 5.48 | 66.3 | 0.459 | 5.8 s |
| $10^{14}$ | 49,422,673 | 4.94 | 72.5 | 0.456 | 16.7 s |
| $10^{15}$ | 139,961,416 | 4.43 | 78.7 | 0.452 | 47.9 s |

ops$/Z^{5/12}$ grows by about 6 per decade, linearly in $\log Z$, as $Z^{5/12} \log Z$ predicts; the $m \le R$ slices are 80 % of the cost. The direct computation $\sum_m D_{half}(Z/m^2)$ costs $\sqrt{Z}\,(\ln \sqrt{Z} + \gamma) \approx 17\sqrt{Z}$ at $10^{15}$, so the gain there is a factor 4; it is a factor 10 near $10^{21}$ and grows like $Z^{1/12} \log Z$.

$\pi(10^k) \bmod 2$ (`parity.py pi 17`), all agreeing with A006880:

| $k$ | parity | ops | ops$/\sqrt{x}$ | time |
|---|---|---|---|---|
| 10 | 1 | 1,236,373 | 12.36 | 0.4 s |
| 12 | 0 | 11,426,052 | 11.43 | 3.5 s |
| 13 | 1 | 33,771,791 | 10.68 | 10.4 s |
| 14 | 0 | 98,388,782 | 9.84 | 31.3 s |
| 15 | 1 | 283,809,091 | 8.98 | 94.4 s |
| 16 | 1 | 811,792,263 | 8.12 | 390.7 s |
| 17 | 1 | 2,301,788,634 | 7.28 | 1080.1 s |

C twin (`parity.c`; operation counts are predicate calls, so slightly higher than the Python counts): $\pi(10^{16})$: 1,356,423,948 ops, 3.4 s; $\pi(10^{17})$: 3,860,768,522 ops, 9.3 s; both parities agree with A006880. Larger $k$:

| $k$ | $\pi(10^k) \bmod 2$ | ops | ops$/\sqrt{x}$ | time | agrees with A006880 |
|---|---|---|---|---|---|
| 18 | 0 | 10,923,561,268 | 10.92 | 26 s | yes |
| 19 | 1 | 30,722,306,523 | 9.72 | 74 s | yes |
| 20 | 0 | 85,983,476,314 | 8.60 | 206 s | yes |
| 21 | 0 | 239,599,163,621 | 7.58 | 565 s | yes |
| 22 | 0 | 665,201,260,052 | 6.65 | 1566 s | yes |

$Q(10^k) \bmod 2 = M(10^k) \bmod 2$ (`parity.py q 26`), all agreeing with A071172:

| $k$ | parity | ops | ops$/y^{1/4}$ | time |
|---|---|---|---|---|
| 16 | 1 | 1,394,828 | 139 | 0.6 s |
| 18 | 0 | 5,552,762 | 176 | 2.3 s |
| 20 | 0 | 21,486,268 | 215 | 9.0 s |
| 22 | 0 | 81,468,822 | 258 | 34.5 s |
| 23 | 1 | 157,394,528 | 280 | 67.7 s |
| 24 | 1 | 302,925,330 | 303 | 172.3 s |
| 25 | 0 | 579,832,382 | 326 | 375.2 s |
| 26 | 1 | 1,106,122,866 | 350 | 715.3 s |

C twin: $Q(10^{24})$: 566,832,212 ops, 1.7 s, parity 1, agrees. Larger $k$:

| $k$ | $Q(10^k) \bmod 2$ | ops | ops$/y^{1/4}$ | time | agrees with A071172 |
|---|---|---|---|---|---|
| 26 | 1 | 2,066,151,984 | 653 | 6 s | yes |
| 28 | 0 | 7,432,574,331 | 743 | 22 s | yes |
| 30 | 0 | 26,436,956,795 | 836 | 79 s | yes |
| 32 | 1 | 93,107,518,790 | 931 | 274 s | yes |
| 34 | 0 | 325,167,190,841 | 1,028 | 928 s | yes |
| 36 | 0 | 1,127,106,670,494 | 1,127 | 3,221 s | yes |

ops$/y^{1/4}$ grows by about 20 per decade: $y^{1/4} \log y$.

## The general theorem

Everything above is one instance of a statement about multiplicative functions modulo 2.

**Theorem A** (proved; checked by [`theorem_a.py`](theorem_a.py): 26 functions, every $x < 300$ and 60 random $x \le 3000$ each, 0 failures). Let $f$ be multiplicative and suppose $f(p^e) \equiv a_e \pmod 2$ for all primes $p$ and all $e \ge 0$, with $a_0 = 1$. Then there is a unique set $K \subset \{1, 2, 3, \dots\}$ such that, in $\mathbb{F}_2[[T]]$,

$$\sum_{e \ge 0} a_e T^e = \prod_{k \in K} \frac{1}{1 - T^k},$$

that is, $a_e$ is the parity of the number of partitions of $e$ into parts from $K$. For every $x \ge 1$,

$$\sum_{n \le x} f(n) \equiv N_K(x) := \#\Big\{(n_k)_{k \in K} \in \mathbb{Z}_{\ge 1}^{K} : \prod_{k \in K} n_k^{\,k} \le x\Big\} \pmod 2 .$$

*Proof.* Existence and uniqueness of $K$: in $\mathbb{F}_2[[T]]$ a series $\phi$ with $\phi(0) = 1$ is cleared from below: if $e$ is the least index $\ge 1$ with a nonzero coefficient, $\phi \cdot (1 - T^e)$ has zero coefficients up to $e$; repeating gives $\phi \prod_{k \in K} (1 - T^k) = 1$ with $K$ the set of indices used; uniqueness, because for two different sets the least element of their symmetric difference gives different coefficients. Modulo 2 the Dirichlet series of $f$ is $\prod_p \phi(p^{-s}) = \prod_p \prod_{k \in K} (1 - p^{-ks})^{-1} = \prod_{k \in K} \zeta(ks)$, whose coefficient of $n^{-s}$ is the number of ways to write $n = \prod_k n_k^k$, and the sum of these over $n \le x$ is $N_K(x)$. Only the $k \le \log_2 x$ matter, so the count is finite. $\square$

Two remarks. (i) Squares disappear: $\zeta(ks)^2 \equiv \zeta(2ks)$ (Frobenius), which is why $K$ is a set and not a multiset, and why $\sum_{n \le x} 2^{\omega(n)} \equiv 0$ carries nothing: the prime-power parity of Section 1 is the mod-4 refinement obtained from the half-count $\#\{u < v\}$, not an instance of Theorem A. (ii) Finitely many exceptional primes are harmless: if $f(p^e) \bmod 2$ follows $a_e$ for all $p \notin P$, the Dirichlet series picks up the factor $\prod_{p \in P} \psi_p(p^{-s})/\phi(p^{-s})$, a series supported on $P$-smooth numbers, and $\sum_{n \le x} f(n) \equiv \sum_{m\ P\text{-smooth}} c_m N_K(\lfloor x/m \rfloor)$ with $O((\log x)^{|P|})$ terms.

**Corollaries** (all checked in `theorem_a.py`). With $K(f)$ the set of the theorem:

| $f$ | $a_e$ | $K(f)$ | $\sum_{n\le x} f(n) \bmod 2$ |
|---|---|---|---|
| $d_\ell(n)$ | $\binom{e+\ell-1}{\ell-1} \bmod 2$ | the binary digits of $\ell$: $\{2^i : \text{bit } i \text{ of } \ell\}$ | e.g. $D_3(x) \equiv \sum_{t} \lfloor x/t^2 \rfloor$, $D_5(x) \equiv \sum_t \lfloor x/t^4 \rfloor$, $D_7(x) \equiv \#\{ab^2c^4 \le x\}$ |
| $\mu(n)^2$ (squarefree) | $1, 1, 0, 0, \dots$ | $\{1, 2, 4, 8, \dots\}$ | $Q(x) \equiv M(x) \equiv \#\{n_1 n_2^2 n_4^4 \cdots \le x\}$ |
| $k$-free indicator | $1$ for $e < k$ | $\{1\} \cup \{k, 2k, 4k, \dots\}$ | $Q_k(x) \equiv \#\{n_1 n_k^k n_{2k}^{2k} \cdots \le x\}$ |
| $d(n)$, $d(n^2)$, $\sigma(n)$ | | $\{2\}$, $\{1\}$, (exceptional $p = 2$) | the classical trivialities ($d(n)$ odd iff $n$ square) |

The first row says: the parity of the $\ell$-fold divisor summatory function is a lattice count whose exponents are the binary digits of $\ell$, so it costs $x^{1/(2k_1 + k_2)}$ (next paragraph) against $x^{1 - 4/(3\ell)}$ (Sladkey) or $x^{2/3}$ for the value itself.

**Theorem B** (cost; heuristic from curvature integrals, measured below). Let $k_1 < k_2$ be the two smallest elements of $K$ and $k_3$ the third (or $\infty$). $N_K(x)$ is a sum over the outer coordinates $(n_k)_{k \ge k_3}$ of plane counts $C(Y) = \#\{a^{k_1} b^{k_2} \le Y\}$, each a lattice count under the convex curve $a = (Y/b^{k_2})^{1/k_1}$. Direct columns up to $b_0$ cost $b_0$; the hull above costs the curvature integral $\int_{b_0} |a''|^{1/3}\, db \asymp Y^{1/(3k_1)} b_0^{(k_1 - k_2)/(3k_1)}$; balancing gives $b_0 = Y^{1/(2k_1 + k_2)}$ and

$$\mathrm{cost}\, N_K(x) \asymp x^{\theta(K)} (\log x)^{c}, \qquad \theta(K) = \frac{1}{2k_1 + k_2},$$

with $c = 0$ when $k_3 > 2k_1 + k_2$ (the outer sum converges), $c = 1$ when $k_3 = 2k_1 + k_2$ (the squarefree case, $K = \{1, 2, 4, \dots\}$: $y^{1/4} \log y$), and a joint treatment of three coordinates when $k_3 < 2k_1 + k_2$ (the prime-power case had exponents $\{1, 1, 2\}$ and gave $5/12$). The flat branch of each curve, counted by rows, costs $Y^{1/(2k_2 + k_1)}$ and is smaller. For the hyperbola ($k_1 = k_2 = 1$) the formula returns Sladkey's $1/3$.

Measured by [`nk.py`](nk.py) (exact counts checked against direct enumeration at $x \le 10^8$; `C2` against brute force on 300 random $(Y, k_1, k_2)$):

| $K$ | predicted $\theta$ | ops at $10^{8}, 10^{12}, 10^{16}, 10^{20}$ | local slopes per decade |
|---|---|---|---|
| $\{1,2\}$ ($D_3$ parity) | $1/4$ | 1,191; 16,553; 196,942; 2,228,364 | 0.286, 0.269, 0.263 |
| $\{1,3,6,12,\dots\}$ (cube-free) | $1/5$ | 430; 5,672; 55,696; 479,123 | 0.280, 0.248, 0.234 |
| $\{1,4\}$ ($D_5$ parity) | $1/6$ | 76; 531; 2,852; 14,875 | 0.211, 0.183, 0.179 |
| $\{2,3\}$ | $1/7$ | 146; 733; 3,511; 16,547 | 0.175, 0.170, 0.168 |
| $\{2,4\}$ ($D_6$ parity) | $1/8$ | 56; 317; 1,191; 4,582 | 0.188, 0.144, 0.146 |
| $\{1,2,4\}$ ($D_7$ parity; $k_3 = 2k_1 + k_2$, one log) | $1/4$ | 2,891; 64,755; 1,085,379; 15,795,007 | 0.338, 0.306, 0.291 |
| $\{1,2,4,8,\dots\}$ (squarefree, one log) | $1/4$ | 3,276; 83,444; 1,512,932; 23,135,139 | 0.352, 0.315, 0.296 |

Every slope falls toward its predicted $\theta$ from above, the two cases with $k_3 = 2k_1 + k_2$ by the expected extra logarithm; the Stern–Brocot descents add $\log$ factors everywhere, which is why none has converged by $10^{20}$. The exponents are measured, Theorem B stays heuristic.

## What this gives and what it does not

- For $\pi(x) \bmod 2$ the gain over a $\sqrt{x}$ method is real but slow to grow ($x^{1/12}$ up to logarithms): about 4 at $10^{15}$, about 10 around $10^{21}$. A C version (the inner loop is a few integer multiplications) would reach $10^{20}$ in hours. The full $\pi(x)$ is not touched: the method sees only the lowest bit.
- For $M(y) \bmod 2$ the exponent drops from $2/5$ (via $Q$, Pawlewicz) or $3/5$ (Helfgott–Thompson) to $1/4$. The parity of $M(10^{36})$ is already in A071172 through $Q$; beyond $10^{36}$ the values would be new, but a single bit with no independent check is of limited value. The useful product is the method and its validation to $10^{26}$ here.
- Open: the proof of the $Z^{5/12} \log Z$ bound for this walk (Sladkey's region analysis covers the hyperbola only); whether the $m \le R$ slices can share work across $m$ (they are 80 % of the cost).

## Prior art

Read on 21 December 2026; texts in [`../../../../references/2012_polymath4_deterministic-methods-to-find-primes.txt`](../../../../references/2012_polymath4_deterministic-methods-to-find-primes.txt) and [`../../../../references/2013_lelechenko_parity-sublinear-summation.txt`](../../../../references/2013_lelechenko_parity-sublinear-summation.txt).

- **Why the parity matters** (Polymath4, Tao–Croot–Helfgott, Math. Comp. 81 (2012), arXiv 1009.3956). The best deterministic way to find a prime in $[N, 2N]$ costs $N^{1/2+o(1)}$ (Odlyzko). Their Conjecture 1.1: one can decide in $N^{1/2-c}$ whether a short interval contains a prime, which by bisection would find a prime in $N^{1/2-c}$. Their partial result, Theorem 1.2: the parity of the number of primes in an interval $[a,b] \subset [N,2N]$ of length at most $N^{1/2+c}$ in time $N^{1/2-c+o(1)}$, through $2^{\omega(n)} = \sum_{d^2 \mid n} \mu(d)\tau(n/d^2)$ and the hyperbola method; for the full $\pi(x)$ their method stays at $x^{1/2+o(1)}$ because it needs $\mu(d)$ for $d$ up to $\sqrt{x}$. Bisection on parity needs a starting interval with an *odd* number of primes, and they state that they do not know how to find one deterministically: parity cannot tell $0$ primes from $2$. Nothing here changes that.
- **Closest predecessor** (Lelechenko, arXiv 1305.1639, 2013). Theorem 2: the same interval parity in $O(x^{\max(c,7/15)+\varepsilon})$, by computing $\sum_{n \le x} 2^{\omega(n)}$ *exactly* in $x^{7/15+\varepsilon}$ from the convolution $\mu(d)\tau(n/d^2)$, using Deléglise–Rivat's $M(y)$ in $y^{2/3}$ and $D(y)$ in $y^{1/3}$. His Theorems 3–6 give a cost calculus ("deceleration") for sums of multiplicative functions whose Dirichlet series is a *finite* product of $\zeta(ks)^{\pm 1}$ and $L$-functions; his conclusion names the *infinite sparse product* as the open direction. The prime-power terms $j \ge 2$ he handles by AKS on the short intervals, which is where the length restriction comes from; recursing instead (as `parity.py` does) would give the full $\pi(x) \bmod 2$ in $x^{7/15+\varepsilon}$ with his method.
- **Difference.** Modulo 2 every $\zeta(ks)^{-1}$ becomes $\zeta(ks)\zeta(2ks)\zeta(4ks)\cdots$, a product with positive exponents only: no Mertens values, no $\mu$ table, $O(\log x)$ memory, and the exponent $1/(2k_1+k_2)$ of Theorem B ($5/12$ for $\pi$, $1/4$ for $M$) instead of $7/15$. Theorem A is the mod-2 statement for arbitrary (finite or infinite) sets $K$. The exponents here are measured, his are proved.
- Not found: Oliveira e Silva's parity paper (in preparation 2012, cited by Sladkey). Not read: Helfgott–Thompson (arXiv 2101.08773, $M(y)$ in $y^{3/5}$), Pawlewicz (arXiv 1107.4890, $Q(y)$ in $y^{2/5}$); both compute the full values, not parities.
