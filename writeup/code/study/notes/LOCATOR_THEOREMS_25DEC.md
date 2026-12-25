# The next-gap locator: the window parity law, the hull laws, and the exact cost at almost every prime

Consolidated statement of sections 32, 36, 38, 40, 41, 45, 46, 59, 60, 70, 90, 92, 94, 97, 99, 100, 104 and 109 of `GAP_25DEC.md`, with the referee's fixes of section 92 applied. Sources: [`../gap/h13/`](../gap/h13/) (decomposition), [`../gap/h16/`](../gap/h16/) and [`../gap/h24/`](../gap/h24/) (locator, `winpar.c`), [`../gap/h51/DERIVATION.md`](../gap/h51/DERIVATION.md) (Theorem L), [`../gap/h59/PROOF.md`](../gap/h59/PROOF.md) (Theorem P), [`../gap/h67/DERIVATION.md`](../gap/h67/DERIVATION.md) (Corollary G), [`../gap/h73/DERIVATION.md`](../gap/h73/DERIVATION.md) (the boundary constant), [`VERTEX_THEOREMS_25DEC.md`](VERTEX_THEOREMS_25DEC.md) (the vertex law, cited as [VT]).

Labels. *Proved*: complete here or in the cited source. *Proved modulo routine assembly*: every lemma proved, the assembly written, the bookkeeping of the uniformities not typeset line by line (the sense of [VT]). *Derived*: a formula obtained by a valid argument from a model statement whose own status is given. *Computed*: a number from a quadrature or an exact finite computation. *Registered*: a numerical clause written down with a hash before the data were produced. *Heuristic*: a step without proof. *Recalled*: a literature statement quoted from memory, with a confidence.

## 0. Abstract

The number of prime powers in a window $(p, p + h]$ has the same parity as a signed sum of half-divisor counts $D_{\rm half}(\lfloor (p + h)/s^2\rfloor) - D_{\rm half}(\lfloor p/s^2\rfloor)$ over squarefree $s$; only the rows $s$ whose squares have a multiple in the window contribute, about $\sqrt h$ of them. Each $D_{\rm half}$ is a walk along the integer hull of the hyperbola $ab = N$ over a band of $a$, so the parity of a window costs hull vertices and hull steps, not candidates. A locator that queries the parity of the windows between consecutive $31$-rough offsets decides, candidate-free, the primality of one rough integer per query and finds the next prime in $Q(p)$ queries, $0.1529$ per unit of gap on average. The cost of one query is $2F(h)$ hull walks at scale $p$, with $F(h) = \sum_{s\ \text{sqfree}}\min(1, h/s^2)s^{-2/3} = 2.189h^{1/6} - 0.680 + o(1)$. The hull at scale $N$ has $V(N) = c'N^{1/3}\ln(A/z)$ vertices and $B(N) = c'_BN^{1/3}\ln(A/z)$ boundary lattice points (steps), with $c' = 2^{1/3}\cdot 2I/\pi^2 = 0.69253$ and $c'_B = 2^{1/3}\cdot 2I_B/\pi^2 = 2.89977$, $I = 2.712520$, $I_B = I + 8.6451534 = 11.357673$; both constants are integrals of an exact union-of-arcs measure. The vertex law holds at almost every prime (density one in every window of length $p^\theta$, $\theta > 7/12$), at both endpoints of the gap window at once, by a deterministic oscillation theorem, an almost-all theorem over integers, the Brun–Titchmarsh inequality and the prime number theorem in short intervals. Hence the locator's cost is an exact law at almost every prime: $(1 + o(1))\,2F_p\,c'_B\,p^{1/3}\ln(A/z)\,Q(p)$ hull steps. The instrumented program agrees with the law at $10^{12}$, $10^{14}$ and $10^{16}$ up to its own implementation overhead. The exponent $1/3$ is not lowered by anything here; the statement for every prime needs one variance bound whose two halves are a short-interval twisted binary divisor problem and a Diophantine pair statement on square roots of rationals.

## 1. The window parity law

**Notation.** $D_{\rm half}(Y) = \#\{(a, b) : a < b,\ ab \le Y\}$. $PP(W)$ is the number of prime powers in a window $W = (p, p + h]$ of integers. $\mu$ is the Möbius function, $\omega(n)$ the number of distinct prime factors.

**Theorem 1 (window parity; proved).** For every window $W = (p, p + h]$,
$$PP(W) \equiv \sum_{s\ \text{squarefree}}\Bigl[D_{\rm half}\bigl(\lfloor (p + h)/s^2\rfloor\bigr) - D_{\rm half}\bigl(\lfloor p/s^2\rfloor\bigr)\Bigr] \pmod 2 .$$
Equivalently $PP(W) \equiv \#\{(s, a, b) : s\ \text{squarefree},\ a < b,\ s^2ab \in W\} \pmod 2$.

*Route.* The identity $2^{\omega(n)} = \sum_{d^2 \mid n}\mu(d)\,\tau(n/d^2)$ (Polymath 4, identity (2.1) of arXiv 1009.3956; recalled, high) gives, summed over $n \le Y$ and read modulo $2$, that $\#\{n \le Y : \omega(n) = 1\} \equiv \sum_k\mu(k)D_{\rm half}(Y/k^2) \pmod 2$, since $2^{\omega} \bmod 4$ is $1$ for $\omega = 0$, $2$ for $\omega = 1$ and $0$ otherwise, and $\tau(m) = 2D_{\rm half}(m) + \lfloor\sqrt m\rfloor$ summed over $m \le Y$ splits off the square term, which cancels between the two endpoints up to perfect squares in the window (handled separately in the code). Differencing the two endpoints gives the statement; the Möbius sign is irrelevant modulo $2$ (section 32). Checked: 150 windows by direct enumeration with 0 mismatches, 580 windows against `sympy` (sections 32 and 44), and the locator's queries at every prime it has located, 0 wrong in 8675 primes to $10^{14}$ and 675 primes to $10^{20}$ (sections 36, 39), the latter with the C program `winpar.c` of [`../gap/h24/`](../gap/h24/).

**Lemma 1.1 (surviving rows; proved).** Row $s$ contributes a nonzero difference only if some multiple of $s^2$ lies in $W$. For a window of length $h$ and a uniformly placed start this happens with probability $\min(1, h/s^2)$; all $s \le \sqrt h$ survive and about $\sqrt h$ larger ones in total (section 32).

**Lemma 1.2 (the hull walk; proved, [VT] Lemma 1 and Corollary 2).** $D_{\rm half}(N)$ is computed by a walk along the lower integer hull of the points $(a, \lfloor N/a\rfloor + 1)$, $a$ in the band $(z, A]$ with $A = \sqrt N$ and $z = 2(2N)^{1/3} + 1$ in the program (the columns below the band are summed directly, $2(2N)^{1/3}$ operations), $z = N^{0.41}$ in the theory of [VT]; the two conventions differ in the logarithm $\ln(A/z)$ only, which every formula below carries explicitly. The walk visits every boundary lattice point of the hull once and changes direction at every vertex.

**Corollary 1.3 (cost of a window; derived).** One window of length $h$ costs $2\sum_{s\ \text{surviving}}\,\text{walk}(\lfloor p/s^2\rfloor)$ hull walks. With the hull laws of section 3 this is $2F(h)\,B(p)\,(1 + o(1))$ steps, $F$ as in Theorem 2.2. The earlier form "$7x^{1/3}h^{1/6}$ times a logarithm" of section 32 was a rough operation count; Corollary G below carries the exact constants.

## 2. The locator

**Procedure (proved exact; section 36).** Fix the wheel level $z = 31$ and let $d_0 = 0 < d_1 < d_2 < \dots$ be the offsets $d$ with $\gcd(p + d, 31\#) = 1$, the $31$-rough offsets. For $i = 1, 2, \dots$ query the parity of $PP(p + d_{i-1}, p + d_i]$ by Theorem 1. The window $(p + d_{i-1}, p + d_i]$ contains exactly one $31$-rough integer, namely $p + d_i$; every other integer in it has a prime factor at most $31$ and is a prime power only if it is a power of a prime at most $31$, a finite set removed exactly; perfect powers are skipped. Hence
$$PP(p + d_{i-1}, p + d_i] \bmod 2 = [\,p + d_i\ \text{is prime}\,],$$
and the first $i$ with odd parity gives $p_{\rm next} = p + d_i$. Each query is a candidate-free primality decision of one rough integer by a lattice count over a window whose length is a gap of the $31$-wheel (typically $2$ to $6$, mean $1/s_{31} = 6.54$; the largest wheel gap is the Jacobsthal value of $31\#$ and exceeds this range, which only lengthens a few windows). A certified bisection over blocks of candidates cannot beat one query per candidate: a block with two or more candidates and even parity cannot be certified empty (section 36, variant c, measured).

**Theorem 2.1 (query law; mean proved by telescoping, registered 33/33 and 5/5; sections 18, 46).** The number of queries for the gap $(p, p_{\rm next}]$ is the number of $31$-rough integers in it, so its mean per unit of gap over a range of primes is
$$s_{31} = \prod_{\ell \le 31}\Bigl(1 - \frac1\ell\Bigr) = 0.1529,$$
and the mean number of queries per prime is $Q = g\,s_z \approx u\,\omega(u)$, $u = \ln x/\ln z$, $\omega$ Buchstab's function (agreement within $7$ % down to $u = 3$). Measured per unit gap $0.149$–$0.156$ from $10^{10}$ to $10^{20}$ (section 39) and $0.1615, 0.1662, 0.1592$ in the registered runs of section 104 (clause band $0.153 \pm 0.013$; one miss by $0.001$). A larger wheel halves the queries at $z = 1000$ but makes the rough candidates prime with probability $1/(u\,\omega(u))$, $100$ % at $z = \sqrt x$, where the wheel is the sieve; the exponent is unchanged for every $z = x^\varepsilon$ (section 46).

**Theorem 2.2 (row factor; derived; section 104).** For a window of length $h$ with uniformly placed start, and with $B(N/s^2) = B(N)\,s^{-2/3}(1 + o(1))$ from the hull law of section 3 (the logarithm changes by $O(\ln s/\ln N)$), the expected hull cost of one query is $2F(h)\,B(p)\,(1 + o(1))$ steps with
$$F(h) = \sum_{s\ \text{squarefree}}\min\Bigl(1, \frac{h}{s^2}\Bigr)s^{-2/3} = \frac{6}{\pi^2}\cdot\frac{18}{5}\,h^{1/6} + \frac{\zeta(2/3)}{\zeta(4/3)} + o(1) = 2.189\,h^{1/6} - 0.680 + o(1),$$
from $\sum_{s\ \text{sqfree} \le S}s^{-2/3} = (18/\pi^2)S^{1/3} + \zeta(2/3)/\zeta(4/3) + o(1)$ and the tail $\sum_{s > S}(h/s^2)s^{-2/3} \sim (6/\pi^2)(3/5)hS^{-5/3}$ at $S = \sqrt h$. Exact values: $F(6.5) = 2.221$, $F(20) = 2.862$, $F(100) = 4.020$, $F(1000) = 6.246$; the asymptotic form is within $0.2$ % from $h = 100$. The same formula with $V$ in place of $B$ gives the vertex cost. For a locator run write $F_p = Q^{-1}\sum_i F(d_i - d_{i-1})$, the mean over the run's windows; measured $1.87$–$1.94$ at $z = 31$ (model from the actual windows) against $1.92$–$1.96$ from the step counters (section 104).

## 3. The hull: two laws, two constants

Setting of [VT] for the hyperbola arc: the hull of $\{(a, \lfloor N/a\rfloor + 1) : a \in (z, A]\}$, edge directions $(q, p')$ primitive, $n = qp'$, $\lambda_v = 2n^{3/2}/\sqrt N$, shift $s_v = (p'^{-1} \bmod q)/q$, depth phase $\varphi$, along-line phase $\theta_0$; the lattice-line model: line $m = 0, 1, 2, \dots$ above the tangent carries points at $\theta_0 + ms + k$ ($k \in \mathbb Z$, unit the point spacing) inside the chord $(-W_m/2, W_m/2)$, $W_m = 2\sqrt{2(m + \varphi)/\lambda}$; $N_{\rm first}$ is the number of points on the first non-empty line.

**Theorem 3.1 (vertex law; [VT] Theorems 1, 2, Corollary 2; proved modulo routine assembly for the average and for almost all real and integer $N$).**
$$V(N) = c'N^{1/3}\ln(A/z)\,(1 + o(1)), \qquad c' = 2^{1/3}\,\frac{2I}{\pi^2} = 0.69253, \qquad I = \int_0^\infty\lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda = 2.712520 \pm 10^{-5},$$
where $P_{\rm edge}(\lambda) = P(N_{\rm first} \ge 2)$ under uniform $(\varphi, \theta_0, s)$ is an exact union-of-arcs measure ([VT] Lemma 0, section 68): $P_{\rm edge} = 1 - \lambda/4$ on $(0, 2]$, $P_{\rm edge} \le 4/\lambda$ everywhere, $P_{\rm edge} \sim 8/(3\lambda^2)$. The constant $4I/\pi = 3.45368$ for the disc reproduces every digit of the published average "$3.453\ldots$" (section 69).

**Theorem 3.2 (boundary-count law; derived from the same direction sum, constant computed; sections 104, 109).** Let $B(N)$ be the number of boundary lattice points of the hull, the sum over edges of their lattice lengths, equal to the number of primitive steps of the hull walk. Per direction the walk takes $(N_{\rm first} - 1)^+$ steps, so the direction sum of [VT] Lemma 6 with $\mathbb E[(N_{\rm first} - 1)^+]$ in place of $P_{\rm edge}$ gives
$$B(N) = c'_BN^{1/3}\ln(A/z)\,(1 + o(1)), \qquad c'_B = 2^{1/3}\,\frac{2I_B}{\pi^2}, \qquad I_B = \int_0^\infty\lambda^{-1/3}\,\mathbb E[(N_{\rm first} - 1)^+]\,d\lambda .$$
The replacement is allowed in the proof of [VT] Lemma 6 verbatim since $\mathbb E[(N_{\rm first} - 1)^+] \le W_0 + 1$ is integrable against $\lambda^{-1/3}$ at $0$ ($\mathbb E \sim (4\sqrt2/3)\lambda^{-1/2}$); the almost-all transfer is identical.

**Lemma 3.3 (the boundary constant exactly; reduction proved in the model, numbers computed; section 109).**
1. A unit lattice with uniform shift cut by an open interval of length $W$ holds $\lfloor W\rfloor$ or $\lfloor W\rfloor + 1$ points, the latter with probability $\{W\}$; so $\mathbb E[N] = W$, $P(N \ge 1) = \min(W, 1)$, $P(N \ge 2) = \min((W - 1)^+, 1)$.
2. For $\lambda > 8$ the first non-empty line has $W^2 < 1 + 8/\lambda < 2$ ([VT] Lemma 0), so $N_{\rm first} \le 2$ and $(N_{\rm first} - 1)^+ = \mathbf 1[\text{edge}]$: the integrands of $I_B$ and $I$ coincide, and $I_B - I$ is an integral over $\lambda \le 8$.
3. For $\lambda \le 8$ the first non-empty line is line $0$ ($\varphi \ge \lambda/8$, $\mathbb E = W_0 - 1$) or line $1$; in the second case Fubini over the shift $s$ makes the phase of line $1$ uniform off the arc of line $0$, so $\mathbb E = (1 - W_0)(W_1 - 1)$. With $\varphi = \lambda t/8$,
$$\int_0^8\lambda^{-1/3}\,\mathbb E\,d\lambda = 10.8 + 8^{2/3}\int_1^\infty\mu^{-8/3}G(\mu)\,d\mu, \qquad G(\mu) = \int_0^1(1 - \sqrt t)(\sqrt{t + \mu} - 1)\,dt,$$
the first term exact ($16 - 6 + 4/5$), the second $0.428918379432578$ (two orders of integration agree to 30 digits).
4. Numbers: $\int_0^8\lambda^{-1/3}\mathbb E = 11.2289183794325783$, $\int_0^8\lambda^{-1/3}P_{\rm edge} = 2.58376502408928$ (its piece on $[0, 2]$ is $\frac32 2^{2/3} - \frac{3}{20}2^{5/3} = 1.904881$ to 22 digits), so
$$I_B = I + 8.64515335534330 = 11.357673 \pm 10^{-5}, \qquad C_B = \frac{2I_B}{\pi^2} = 2.301546, \qquad c'_B = 2.899766, \qquad \frac{B}{V} = \frac{I_B}{I} = 4.187130 .$$
An independent Monte Carlo ($10^8$ samples, own code) gives $I_B = 11.35695 \pm 0.00158$, and the section-104 Monte Carlo $11.356 \pm 0.004$ is $0.4$ standard errors away. No closed form was found for the $G$-piece.

**Lemma 3.4 (edge-length law; derived, computed; section 109).** The direction-weighted distribution of the lattice length $k = N_{\rm first} - 1$ of an edge is $p_k = 0.5836, 0.1590, 0.0755, 0.0435, 0.0280, 0.0194, 0.0141, 0.0107$ for $k = 1, \dots, 8$ (quadrature and Monte Carlo agree to $2\cdot10^{-4}$; $p_1$ is the two-point-edge fraction of section 68), with tail $p_k \sim (4.8/I)(k + 1)^{-7/3} = 1.77(k + 1)^{-7/3}$: finite mean $4.187 = B/V$, infinite second moment. Heuristically the longest of the $\asymp N^{1/3}$ edges has lattice length $\asymp N^{1/6}$ in the band normalisation (the chord of a flat direction).

**Lemma 3.5 (finite size; computed; section 104).** The integrand of $I_B$ behaves like $1.886\lambda^{-5/6}$ at $0$, so the directions below the smallest $\lambda$ present in a finite hull remove a share $\sim\lambda_{\min}^{1/6}$: the direction-exact model $B_{\rm model}(N) = \sum_{(q, p')}\mathbb E[\text{steps}](\lambda_v)$ over the primitive directions with tangent in the band is $0.80, 0.86, 0.87, 0.89$ of the asymptotic law at $N = 10^9, 10^{12}, 10^{14}, 10^{16}$ and matches exact hulls to $0.03$–$0.1$ % at $10^{13}$–$10^{14}$ ($-6, +1, -4$ % at $10^9$–$10^{11}$, single-$N$ scatter). For $V$ the cutoff costs $\lambda_{\min}^{2/3}$ and is negligible; $V_{\rm model}$ over-predicts by $0.7$–$1.3$ % at $10^{13}$–$10^{14}$ (uniform-phase model). Finite-size statements below use $B_{\rm model}$; asymptotic statements use $c'_B$.

## 4. Deterministic oscillation

**Theorem L (closed curves; proved; [`../gap/h51/`](../gap/h51/)).** For $K$ strictly convex and $C^3$ with the lattice remainder $o(\rho^{2/3})$ (van der Corput for the disc; recalled, high), for every $\varepsilon \in (0, 1)$ there is $c(\varepsilon) = \varepsilon^4/(12(4\pi)^4)$ such that $|f_0(r + \Delta) - f_0(r)| \le 5\varepsilon R^{2/3}$ for all $r \in [R, 2R]$ and $0 < \Delta \le c(\varepsilon)R^{-1/3}$. The proof counts entering points (lattice remainder), shows gained edges carry an entering point as a vertex, lost edges lie in directions of support increase within a visibility arc of a new vertex, and counts primitive vectors in thin arcs.

**Theorem L$_{\rm hyp}$ (hyperbola arc; proved, elementary; [`../gap/h59/PROOF.md`](../gap/h59/PROOF.md) section 2).** Let $\mathcal D(Y) = \max_{m \le 2Y}d(m) = Y^{o(1)}$. For every $\varepsilon_0 \in (0, 1)$ there are $\eta, \Lambda, M_0$ depending only on $\varepsilon_0$ such that for all large $Y$ and all $0 < \Delta \le Y^{1/3}/\mathcal D(Y)$,
$$|V(Y + \Delta) - V(Y)| \le \varepsilon_0\,Y^{1/3}\ln Y .$$
In the band normalisation $V = 0.09c'Y^{1/3}\ln Y$ this is relative $16\varepsilon_0$. No lattice remainder is used: the entering points $\{(a, m) : Y < am \le Y + \Delta\}$ number at most $\sum_{Y < m' \le Y + \Delta}d(m') \le \Delta\mathcal D(Y) \le Y^{1/3}$; the rest is the convexity argument of Theorem L for nested convex sets, with the key quantity (visibility half-width times the squared cutoff length) affine-invariant and independent of $z$ and $Y$. The bound is asymptotic with an $\varepsilon_0$-dependent threshold and weak constants (the referee of section 92: $5$ % relative needs $\ln Y \gtrsim 3\cdot10^{10}$ through the large-$\lambda$ perimeter bound), but it is sharp in kind: the hull size is frozen on blocks of length $Y^{1/3 - o(1)}$.

**Observation 4.1 (constancy across a run; computed, registered; section 104).** All endpoints $p + d_i$ of one locator run lie within the gap $g \le p^{0.525}$, far inside one block $\Delta = p^{1/3 - o(1)}$. Measured: the $s = 1$ hull counts of one run differ by at most $0.11$ %, $0.02$ %, $0.005$ % at $10^{12}, 10^{14}, 10^{16}$ (mean spread $0.03$ %, $0.005$ %, $0.001$ %), far below the registered bound. Within a run the law of Theorem 3.1 is therefore one number per prime.

## 5. The vertex law at almost every prime

**Theorem 5.1 (integer parameters; proved modulo routine assembly; h59 section 1).** For integer $Y$ in a window $[Y_0, Y_0 + H_Y]$ with $H_Y/\sqrt{Y_0} \to \infty$ and $H_Y = o(Y_0^{2/3})$, the mean of $V(Y)$ is $\mu(Y_0)(1 + o(1))$, $\mu(Y) = c'Y^{1/3}\ln(A/z)$, and $\mathrm{Var}_{\rm int}V = o(\mu^2)$, with the rate $\ll\mu^2T^{-1/252}$ from the explicit bounds of [VT] Theorem 2 ($T = Y^{1/6}$). The two substitutions in the real-parameter proofs: a step $Y \to Y + 1$ moves the tangent value $G_v = 2\sqrt{nY}$ by $h_v/(2r) \asymp Y^{-1/3} \ll 1$ (a sampled Riemann sum with discrepancy $\ll q/(h_vH) + Y^{-1/3} + 1/H_Y$, uniform in the direction), and the pair phases $e(2c\sqrt Y)$ over integers obey Kusmin–Landau with the same bound $\min(1, 1/(H|c|))$ as the real window (slope condition $Q \le T^2/16$, cap for tiny $c$ made explicit per section 92).

**Theorem P (almost all primes; proved modulo the routine assembly of Theorem 5.1; refereed, registered 3/3; sections 90, 92).** Fix $\theta \in (7/12, 2/3)$, $H_Y = Y_0^\theta$, $\delta > 0$. Then
$$\#\{p\ \text{prime} \in [Y_0, Y_0 + H_Y] : |V(p)/\mu(p) - 1| > \delta\} = o\bigl(\pi(Y_0 + H_Y) - \pi(Y_0)\bigr),$$
with exceptional fraction at most $128\,\delta^{-2}\,\mathrm{Var}_{\rm int}V/\mu^2 + o(1) \ll \delta^{-2}Y_0^{-1/1512}$. The same holds for $\{p + h\}$ with $h$ fixed, hence for both endpoints of the gap window simultaneously (union bound).

*Proof.* Cut the window into blocks of $\Delta = Y_0^{1/4}$ consecutive integers; $\Delta \le Y_0^{1/3}/\mathcal D(Y_0)$, so Theorem L$_{\rm hyp}$ with $\varepsilon_0$ chosen so that $\varepsilon_0Y^{1/3}\ln Y \le (\delta/2)\mu$ makes $|V(Y') - V(Y)| \le (\delta/2)\mu$ across a block.
(a) A block containing a prime $p$ with $|V(p) - \mu(p)| > \delta\mu$ has every integer $Y$ with $|V(Y) - \mu(Y)| > (\delta/2 - o(1))\mu$: the block is bad as a whole.
(b) After centring by Theorem 5.1 (mean $= \mu(1 + o(1))$), Chebyshev at level $\delta/4$ bounds the bad integers by $16H_Y\mathrm{Var}_{\rm int}V/(\delta^2\mu^2) =: H_Y\beta$, $\beta = o(1)$; bad blocks number at most $H_Y\beta/\Delta$.
(c) Brun–Titchmarsh in the Montgomery–Vaughan form $\pi(x + \Delta) - \pi(x) \le 2\Delta/\ln\Delta = 8\Delta/\ln Y_0$ (recalled, high) bounds the primes in the bad blocks by $8\beta H_Y/\ln Y_0$.
(d) The window holds $(1 + o(1))H_Y/\ln Y_0$ primes for $\theta > 7/12$ (Huxley 1972; recalled, high; a lower bound $\gg H_Y/\ln Y_0$ already for $\theta \ge 0.525$ by Baker–Harman–Pintz 2001, recalled, high).
Dividing, the exceptional fraction is $8\beta(1 + o(1)) = 128\delta^{-2}\mathrm{Var}_{\rm int}V/\mu^2 + o(1)$. No equidistribution of primes in blocks, no variance rate beyond $o(1)$, no cluster large sieve and no statement (V$'$) is used. $\blacksquare$

*Numerics.* Section 90: over 300 primes against 300 random reals in the same range, means $535.2$ against $535.4$ at $10^8$ and $1293.2$ against $1292.0$ at $10^9$, equal standard deviations, prime mean $V/\mu = 1.004$ and $1.001$. Section 92 (registered, own hull code, $Y_0 = 2\cdot10^9$, $\mu = 1682$): reals $1685.2 \pm 22.1$, primes $1676.7 \pm 22.0$, 50 consecutive integers $1637.5 \pm 3.2$; ratio $0.9950$, no prime off $5$ %, integer-block sd ratio $0.146 < 1/3$: 3/3. Caveat recorded there: consecutive primes span only a few decorrelation lengths, so prime samples must be spread over the window.

## 6. Corollary G: the exact cost of the locator

**Corollary G (vertex form proved modulo the routine assembly of Theorem P; step form derived and computed; sections 104, 109).** For almost all primes $p$ in the sense of Theorem P, the locator of section 2 at level $z = 31$ visits
$$(1 + o(1))\,2F_p\,c'\,p^{1/3}\ln(A/z)\,Q(p) \quad\text{hull vertices and}\quad (1 + o(1))\,2F_p\,B_{\rm model}(p)\,Q(p) \to 2F_p\,c'_B\,p^{1/3}\ln(A/z)\,Q(p) \quad\text{hull steps},$$
with $F_p$ the run's mean row factor (Theorem 2.2), $Q(p)$ its query count (Theorem 2.1), $c' = 0.69253$, $c'_B = 2.899766$. The program's operation count is $4.9$ to $5.0$ inside-or-steeper tests per step times an implementation factor ($1.07$ at $10^9$ rising to $1.18$ at $10^{16}$, see below). In operations this reads $2 \times 2.189h^{1/6} \times 4.9 \times 2.90 \times 0.87 \approx 54\,h^{1/6}p^{1/3}\ln(A/z)$ per query at $10^{12}$–$10^{16}$, i.e. $430$–$490\,h^{1/6}p^{1/3}$ with $\ln(A/z) = 8$–$9$ there.

*Proof of the vertex form.* Every $D_{\rm half}$ call of a run has argument $\lfloor (p + a)/s^2\rfloor$ with $0 \le a \le p_{\rm next} - p$. For $s = 1$ all arguments lie in one block of Theorem L$_{\rm hyp}$ at $p$, so every such hull has $V = V(p)(1 + o(1))$, and Theorem P gives $V(p) = \mu(p)(1 + o(1))$ for almost all $p$. For $s \ge 2$ the arguments are hulls at scale $p/s^2$; Theorem P applies to $\lfloor p/s^2\rfloor$ for each fixed $s$ (the map $p \mapsto \lfloor p/s^2\rfloor$ sends a window of primes into a window of integers of length $H_Y/s^2$, and the block argument is unchanged), and the rows beyond any fixed $S$ contribute $O(S^{-1/3})$ of the total by Theorem 2.2. Summing the surviving rows with Lemma 1.1 gives $2F_p\,c'p^{1/3}\ln(A/z)$ per query up to the stated $o(1)$, and $Q(p)$ queries. $\square$ The step form replaces $P_{\rm edge}$ by $\mathbb E[(N_{\rm first} - 1)^+]$ in the direction sum (Theorem 3.2) and uses Lemma 3.5 at finite size.

**Registered test (section 104; sha `efdf167b…` at 16:53:54 UTC before the runs).** 200 starts uniform in $[X, X + X^{0.6}]$; counters per $D_{\rm half}$ call in the instrumented `winpar.c`: direction changes (vertices) and primitive steps.

| $X$ | calls | vertices / $V_{\rm model}$ | steps / $B_{\rm model}$ | $s = 1$ spread, mean / max | off $5$ % | queries per unit gap | mean $Q$ | mean gap | s per prime |
|---|---|---|---|---|---|---|---|---|---|
| $10^{12}$ | 5262 | $1.104$ | $1.117$ | $0.03$ % / $0.11$ % | 0 | $0.1615$ | $3.86$ | $23.9$ | $0.020$ |
| $10^{14}$ | 5696 | $1.110$ | $1.146$ | $0.005$ % / $0.02$ % | 0 | $0.1662$ | $4.26$ | $25.6$ | $0.119$ |
| $10^{16}$ | 7972 | $1.114$ | $1.177$ | $0.001$ % / $0.005$ % | 0 | $0.1592$ | $5.77$ | $36.2$ | $0.905$ |

Clauses: vertex ratio in $[1.07, 1.15]$ pass 3/3; step ratio in $[1.04, 1.14]$ pass at $10^{12}$, fail at $10^{14}$ and $10^{16}$; spread pass 3/3; no call off $5$ % from the law after the overhead, pass 3/3; total steps against $1.09\,B_{\rm model}$ in $[0.96, 1.04]$ pass at $10^{12}$, fail above; queries per unit gap in the $s_{31}$ band pass 2/3 (miss by $0.001$); wall-time exponent $0.414$ pass, operation exponent $0.423$ fail by $0.003$: 15 of 21. *Diagnosis (computed after registration):* $B_{\rm model}$ is exact to $0.1$ % against Python hulls at $10^{13}$–$10^{14}$, while the C walk takes $1.07 \to 1.16$ times $B$ from $10^9$ to $10^{14}$ (extrapolated $1.18$ at $10^{16}$): the Stern–Brocot stack walk spends steps searching the next edge direction that are not hull steps. The registered constant overhead $1.09$ was wrong; the hull law was not. The vertex-side overhead grows slowly ($1.11 \to 1.12$) inside its band. Wall time $\sim x^{0.414}$ is $1/3$ plus the logarithms ($\ln(A/z)^2$ contributes $0.063$ to the local exponent) plus the $x^{1/4}$ part of the rows above $x^{1/4}$.

## 7. What every prime would need

The statement for every integer $Y$, hence every prime, is conditional on one variance bound (V$'_{\rm hyp}$) for the window variance of the direction sum over cells of the frequency plane (sections 86, 89): a power saving $\delta > 0$ over the trivial cluster large-sieve bound, which has no logarithm to spare. Its two halves:

**(SC$^{\ast\ast}$) Pure-norm cells (section 94, 100).** With smooth frequency cells the second moment is exactly a long shifted convolution
$$\sum_c|A_c|^2 = \sum_hW(h/L)\,S(h), \qquad S(h) = \sum_{n \sim N}a_n\overline{a_{n + h}}\,e\bigl(2k_1R(\sqrt n - \sqrt{n + h})\bigr), \qquad N \sim Y^{1/3},$$
and pure-norm (V$'$) is equivalent to $\sum_{h \le L}|S(h)| \ll L^{1 - \delta}N$. The smooth main term of the band-restricted binary divisor problem is handled by a second-derivative test, $\ll (hN)^{1/2} + (N/h)^{1/2}$ per $h$, so the plain-weight case is proved (Lemma A, section 94). The arithmetic fluctuation $r_h(n)$ needs Lemma SC$^{\ast}$: $\sum_{n \sim N}r_h(n)e(f_h(n))w(n/N) \ll N^{1 - \delta''}$ uniformly in $h \le L$. Near each of the $\sim h$ stationary points of $f_h$ the phase is linear on sub-blocks of length $M \sim (N/h)^{1/2}$, and SC$^{\ast}$ is equivalent to (SC$^{\ast\ast}$): $\sum_{n \in J}r_h(n)e(\rho n) \ll M^{1 - \delta_1}$ on average over the $N/M$ sub-blocks and over $h \le L$, the binary additive divisor problem in short intervals of length $M \le N^{1/2 - \varepsilon}$ with a linear additive twist, for the band-restricted divisor function. Known results (recalled, medium) give untwisted asymptotics only for intervals of length $\ge x^{1/2 + \varepsilon}$; the only slack is the average over sub-blocks. A Cauchy–Schwarz shortcut is circular (section 100). The $s$-dependent weights carry $0.6$ % of the $\ell^2$ mass, so SC$^{\ast}$ for plain divisor weights settles the pure-norm half up to $1 + O(0.006L^\delta)$.

**($M_R^{\rm hyp}$) Mixed cells (section 97).** In the floor form $E_v(r) = \sum_k\hat c_v(k)e(k_1G_v + k_2\lfloor G_v\rfloor\bar p'/q)$ the arithmetic multiplier is coupled to the direction by a floor. The integer hull of the hyperbola is the Bombieri–Iwaniec dissection at its critical scale object for object (edge direction = Farey fraction of $F'$, edge extent = arc length, $\lambda \asymp 1$ the self-consistent scale, $\bar p'/q$ the modular inverse of the complete sum, near-resonant pairs = first-spacing coincidences), but the mechanism does not transfer: there is no inner sum, the multiplier is not the dual integer, and the spacing lemmas count coincidences where the phases must cancel. The window average of a near-resonant pair is a 2-torus function sampled along a line of direction $(h_v, h_w)$ over length $H$, equidistributed unless $\|2a\sqrt{\sigma_v} - 2b\sqrt{\sigma_w}\| < C/H$ for some $a \le q_v$, $b \le q_w$ ($\sigma$ the slope). Statement $M_R^{\rm hyp}$: the weighted count of near-resonant pairs with this near-dependence of square roots of rationals is $\ll (T/H)^{1 - \delta}D$, $D$ the number of directions. A two-dimensional Diophantine pair problem; open.

**The truth at finite size (section 99; registered 3/4).** The window variance of the exact hull count is $\asymp T^2$ with no $H$-dependence ($\mathrm{Var}/T^2 = 0.34$–$0.40$ at $Y_0 = 10^9$ to $1.6\cdot10^{10}$, $H = 20$–$200$; $H$-exponent $0.00 \pm 0.05$); the only non-cancelling off-diagonal part is the exact same-$n$ resonance, a bounded multiple ($1.37$–$1.55$) of the diagonal; the $n \ne n'$ near-resonant part is $0.3$ % of the diagonal on average. The data satisfy (V$'$) with $\delta \to 1$. The two halves above are the proof gap, not a gap in the data.

## 8. What this means for the gap goal

The locator's cost per query is $x^{1/3}h^{1/6}$ up to logarithms, with every constant derived: the query count $s_{31}$ per unit gap, the row factor $F(h)$, the hull constants $c'$ and $c'_B$. Theorem P and Corollary G make this an exact law at almost every prime, at both endpoints of the gap window, and the data at $10^{12}$–$10^{16}$ agree to the implementation factor. Nothing here lowers the exponent $1/3$:

- **Affine invariance (section 38; registered 4/4).** The hull-walk cost on a convex arc is a constant times the affine perimeter $\int f''(a)^{1/3}da$, equal to $(2x)^{1/3}\ln K$ on the band $a \in (\sqrt x/K, \sqrt x]$; every lattice re-parametrisation of the pair set is an affine image or a coset split of the hyperbola (a sublattice of index $m$ scales the cost by $m^{-1/3}$ and costs $m$ cosets). So $x^{1/3}$ is a floor for the class "hull walk in any lattice coordinates". The vertex law of [VT], valid for every $C^3$ strictly convex curve with the same constant per unit affine perimeter, is the same statement with its constant.
- **Filaseta–Trifonov is the hull (section 40; 5/7).** Three shell rows spanning $D$ with $D^3p/(4a^3) + 2hD/a < 1$ are collinear; the divided-difference block scale $(4a^3/p)^{1/3}$ is the hull-edge scale; the $x^{1/3}$ counts the empty blocks visited.
- **Two hulls, one window (section 45; 6/6).** The hull of $ab = p + h$ is the hull of $ab = p$ with one local re-routing of about four edges per shell row; identical-edge fraction $0.995$ at $10^{12}$, $h = 20$. The window count and "where do the two hulls disagree" are the same information; block transforms (Voronoi, B-process) do not pay $h$ once. The sharp sub-problem is strip-filtered vertex listing: list the hull vertices with residual $r_j = (ab - p) + j(a\,dy - b\,dx) - j^2dx\,dy$ in $(0, h]$ without walking the edges.

Within the lattice model the law is also sharp: among lattice prime detectors modulo $M$ (multiplicative $f$ vanishing off prime powers), the square coordinate is forced at $M = 4$ and the window cost is at least $\min(x^{1/3}h^{1/6}, x^{1/3}h^{2/3})$, attained by the parity tower (section 59). No lower bound exists outside the model: three residue queries determine $p$ by the Chinese remainder theorem, so the hardness is computational, not informational (section 41). The exits named there (indirect endpoint encodings, per-candidate arithmetic, data-dependent floor programs) are untouched by this manuscript. For the next-gap window $h \sim \ln x$ the locator sits deep in the per-candidate regime, where deterministic factoring costs $x^{1/5}$ per number (recalled, high); the lattice route wins only for $h > x^{4/25}$ (section 41).

## 9. Status table and open list

| statement | label |
|---|---|
| Theorem 1, window parity | proved; 0 mismatches to $10^{20}$ |
| Procedure of section 2 (one rough integer per window) | proved exact |
| Theorem 2.1, query law $s_{31} = 0.1529$ per unit gap | mean proved; registered 33/33, 5/5, 2/3 |
| Theorem 2.2, $F(h) = 2.189h^{1/6} - 0.680$ | derived; exact values computed |
| Theorem 3.1, vertex law, $c' = 0.69253$ | proved modulo routine assembly [VT]; $I$ computed |
| Theorem 3.2, boundary law, $c'_B = 2.899766$ | derived (same direction sum); $I_B$ computed to $10^{-5}$ |
| Lemma 3.3, $I_B = I + 8.64515335534330$ | reduction proved in the model; two routes to 30 digits; MC $0.46$ se |
| Lemma 3.4, $p_k \sim 1.77(k+1)^{-7/3}$ | derived, computed |
| Lemma 3.5, finite-size factor $0.80$–$0.89$ | computed |
| Theorem L (closed curves) | proved, with the lattice remainder as input |
| Theorem L$_{\rm hyp}$ | proved, elementary |
| Theorem 5.1, integers | proved modulo routine assembly |
| Theorem P | proved modulo routine assembly; refereed; registered 3/3 |
| Corollary G, vertex form | proved modulo the same assembly |
| Corollary G, step form | derived and computed; registered 15/21, failures = implementation factor |
| (V$'_{\rm hyp}$) = SC$^{\ast\ast}$ + $M_R^{\rm hyp}$ | open; data satisfy it with $\delta \to 1$ |
| Floor $x^{1/3}$ in the hull class | proved (affine invariance) |
| Sharpness among lattice detectors | proved within the sliced-hull model |

**Open.**
1. SC$^{\ast\ast}$: the short-interval binary additive divisor problem with a linear twist, averaged over sub-blocks (section 100).
2. $M_R^{\rm hyp}$: the near-dependent square-root pair count (section 97).
3. A closed form for $I$ and for $I_B - I$ (the $G$-piece $0.428918379\ldots$).
4. The implementation factor of the C walk ($1.07 \to 1.18$): a walk that takes exactly $B$ steps would make the step form testable without a free constant.
5. Strip-filtered vertex listing, the only sub-problem whose solution would lower the exponent inside the hull class (section 45).
6. Rung E: an indirect endpoint encoding of area $o(p)$, or a proof that none exists (sections 50, 51).

## 10. References (recalled; confidence in brackets)

- Polymath 4, *Deterministic methods to find primes*, arXiv 1009.3956, identity (2.1) and Theorem 1.2 [high; read in full, section 33].
- Balog, Deshouillers, *On some convex lattice polytopes*, Number Theory in Progress vol. 2, de Gruyter 1999, 591–606 [high for the citation; the paper itself unread].
- Bárány, *Random points and lattice points in convex bodies*, Bull. AMS 2008, section 13 [high; copy in `references/web/`].
- Montgomery, Vaughan, *The large sieve*, Mathematika 1973: $\pi(x + y) - \pi(x) \le 2y/\ln y$ [high].
- Huxley, *On the difference between consecutive primes*, Invent. Math. 1972: exponent $7/12$ [high].
- Baker, Harman, Pintz, *The difference between consecutive primes II*, Proc. LMS 2001: exponent $0.525$ [high].
- van der Corput 1923, lattice remainder of the disc $o(\rho^{2/3})$; Huxley 2003, exponent $131/208$ [high].
- Filaseta, Trifonov, divided differences for $\lceil p/a\rceil$ [high for the method].
- Bombieri, Iwaniec, *On the order of $\zeta(1/2 + it)$*, Ann. Sc. Norm. Pisa 1986 [high for the structure recalled in section 97].
- Duke, Friedlander, Iwaniec, *A quadratic divisor problem*, Invent. Math. 1994 [medium for the range of weights quoted in section 94].
- Harvey, deterministic integer factorisation in $x^{1/5 + o(1)}$, Math. Comp. 2021 [high].
