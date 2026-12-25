# gapH103: rung E as a complexity problem: the half count $D_{1/2}(Y) = \sum_{a \le \sqrt Y}\lfloor Y/a\rfloor \bmod 2$ below $Y^{1/3}$ (loops 704–709, 19:20 UTC)

Files: `NOTE.md` (this), `parity_seq.py` (segmented $d(n)$ on a window, structure tests; json outputs for $Y_0 = 10^8$ and $10^{12}$), `voronoi_trunc.py` (truncated Voronoi series against the exact integer).

## 0. Correction of the brief (proved, checked)

$D(Y) = \sum_{n \le Y}d(n)$ is **even or odd according to $\lfloor\sqrt Y\rfloor$** ($d(n)$ is odd iff $n$ is a square), so "$D(Y) \bmod 2$" is trivial (`D_mod2_equals_sqrt_parity: 1` on $10^5$ consecutive $Y$ at $10^{12}$). The object of the window parity law is the **half count** $D_{1/2}(Y) = \sum_{a \le \sqrt Y}\lfloor Y/a\rfloor = (D(Y) + \lfloor\sqrt Y\rfloor^2)/2$, i.e. $D(Y) \bmod 4$. Everything below is about $D_{1/2} \bmod 2$. Its increments are $f(n) = d_{1/2}(n) \bmod 2$ with $d_{1/2}(n) = (d(n) + [n\ \square])/2$, and (proved from $d(n) = \prod(e_i + 1)$): for non-square $n$, $f(n) = 1$ iff exactly one exponent is odd and that exponent is $\equiv 1 \pmod 4$, i.e. $n = q^{4k+1}m^2$ with $q \nmid m$ prime; for square $n$, $f(n) = 1$ iff $d(n) \equiv 1 \pmod 4$. So
$$D_{1/2}(Y) \equiv \#\{n \le Y : n = q^{4k+1}m^2,\ q \text{ prime}\} + \#\{m^2 \le Y : d(m^2) \equiv 1\ (4)\} \pmod 2,$$
the running parity of "prime times square", density $\sum_m m^{-2}/\ln(Y/m^2)$ ($0.0625$ predicted at $10^{12}$, measured flip density $0.0623$; $\zeta(2)/\ln Y = 0.0595$ is the leading term). This is Polymath 4's identity $2^{\omega(n)} = \sum_{d^2 \mid n}\mu(d)\tau(n/d^2)$ read modulo 4, and the window law of section 32 is its window form. Nothing new here; it fixes what "the parity" is.

## 1. Polymath 4, what it proved (recalled, medium confidence; the paper was read in full by the main session, log section 33 addendum, and compared in sections 44 and WINDOW_PARITY part 13)

Tao–Croot–Helfgott, *Deterministic methods to find primes*, Math. Comp. 81 (2012), arXiv 1009.3956. (a) The parity of $\pi(x)$ (more generally $\sum_{n \le x}2^{\omega(n)} \bmod 4$) is computable deterministically in $x^{1/2 + o(1)}$ by lattice-point counts of $\sum_{d}\mu(d)\sum_{m \le x/d^2}\tau(m)$; Theorem 1.2: for an interval $[a, b] \subset [N, 2N]$ of length at most $N^{1/2 + c}$ the parity of the prime count in $O(N^{1/2 - c + o(1)})$, flat in the length (Proposition 2.2: $\lfloor x/n\rfloor$ linear on $O(x^{0.49})$ progressions). (b) A parity oracle finds *a* prime by bisection (an odd interval contains one), not the next prime (log section 8). (c) Quoted in the addendum: "we do not know of a method to quickly and deterministically locate an interval with an odd number of primes"; modulo 3 the three-dimensional hyperbola at $N^{2/3}$ is noted as inferior. (d) No conjecture about an exponent below $1/2$ for the full-range parity is stated there as far as the log records; the hull method ($Y^{1/3}$ for $D(Y)$) is not used in the paper.

**Relation to our law (already in the log; nothing to add).** The algebra is theirs; ours is the square coordinate as a window filter (all rows $s > \sqrt h$ vanish), the hull in every row, the cost $x^{1/3}h^{1/6}$ falling with the length, and the one-rough-integer locator. The novelty status "not found by us" stands (gate for section 44 never ran). This note found no further prior art in the repo copies (`grep` for Polymath/Croot/Helfgott in `references/web`: only unrelated pages).

## 2. Rung E as a complexity problem

**Problem E.** Compute $D_{1/2}(Y) \bmod 2$ (equivalently $D(Y) \bmod 4$), or the window difference $D_{1/2}(p + h) - D_{1/2}(p) \bmod 2$, deterministically in time $Y^{1/3 - \delta}$ for some $\delta > 0$.

Known: $Y^{1/3}\log Y$ by the hull (Sladkey; the vertex law makes $Y^{1/3}$ sharp for every hull-organised method, section 41); $Y^{1/2 - c}$ flat (Polymath 4) and $x^{7/15}$ (Lelechenko) for related parities; per-number factoring $x^{1/5}$ (Harvey) wins for the next-gap window $h \sim \ln x$ (section 40). Each of the following routes fails, for the reason given.

**(a) The integer $D(Y)$ exactly below $Y^{1/3}$.** No published algorithm is known to us for $D(Y)$ in $Y^{1/4 + \varepsilon}$; the divisor-problem exponent $1/4$ is about the *size* of $\Delta(Y)$, not about computing it. The analytic route (Perron with $\zeta^2$, or the Voronoi series) gives $D(Y)$ as a real with an error that is a conditionally convergent sum: **computed here** (`voronoi_trunc.py`): at $Y = 10^8 + 7$ the truncated Voronoi sum with $M = 10^2, 10^3, 10^4, 10^5, 10^6$ terms misses the exact $\Delta(Y) = 325.3487$ by $-174, -17.2, -49.0, +0.17, +10.8$; at $Y = 10^9 + 7$ by $-237, -135, -5.1, +31.7, +62.4$ ($M = 10^6 = Y^{2/3}$). The error does not fall monotonically and is never reliably below $1/2$; pinning the integer needs $M \gg Y$ terms (the standard truncation bound $Y^{1/2 + \varepsilon}M^{-1/2}$ reaches $1/2$ only at $M \asymp Y^{1 + \varepsilon}$). Worse than trivial. Refuted as a route.

**(b) An algebraic collapse modulo 2.** For odd $a$, $\lfloor Y/a\rfloor \equiv Y + (Y \bmod a) \pmod 2$, so $D_{1/2}(Y) \equiv \sum_{a\ \rm odd}(Y \bmod a) + \sum_{a = 2^kb}(\lfloor Y/2^k\rfloor + (\lfloor Y/2^k\rfloor \bmod b)) \pmod 2$: the parity of the remainder sum. But $(Y \bmod a) \equiv Y - \lfloor Y/a\rfloor \pmod 2$ for odd $a$: the identity is circular. The remainder sum $\sum_a(Y \bmod a) = Y\lfloor\sqrt Y\rfloor - \sum_a a\lfloor Y/a\rfloor$ is a weighted lattice count with the same hull. No collapse. (derived)

**(c) Fourier: parity as exponential sums.** $1[\lfloor Y/a\rfloor\ \rm odd] = (1 - (-1)^{\lfloor Y/a\rfloor})/2$ and $(-1)^{\lfloor Y/a\rfloor} = e(Y/2a)\,e(-\{Y/a\}/2)$; expanding the sawtooth factor, $D_{1/2}(Y) \bmod 2$ becomes $\sum_m c_m S(m + \tfrac12)$ with $S(\beta) = \sum_{a \le \sqrt Y}e(\beta Y/a)$ and $c_m \asymp 1/m$. Two obstructions, both exact. (i) The B-process (Poisson plus stationary phase) on $a \in [A, 2A]$ turns $S$ into a dual sum of length $\beta Y/A^2$; summed over dyadic $A$ down to the band start $z \asymp Y^{1/3}$ this is $\beta Y^{1/3}$ terms: **the B-process is the hull's duality** (the dual lattice points are the hull vertices), so it reproduces $Y^{1/3}$, not less. (ii) Fast exponential-sum algorithms (Hiary's $t^{4/13 + o(1)}$ for $\zeta(1/2 + it)$ and his cubic-sum methods; recalled, medium) deliver $S(\beta)$ to a prescribed accuracy $\epsilon$, but the parity is a discontinuous functional: truncating the sawtooth series at $M$ harmonics misclassifies the $a$ with $\|Y/a\|$ or $\|Y/a - 1/2\| < 1/M$, about $\sqrt Y/M$ of them by equidistribution, so either $M \gg \sqrt Y$ harmonics (cost $\ge \sqrt Y \cdot Y^{4/13}$) or the near-divisors $a$ must be located exactly, which is the window problem itself (section 40: the near-divisor count *is* the wall). Analytic accuracy never becomes an integer. (derived; the exponent $4/13$ recalled)

**(d) Periodicity / CRT.** $1[Y \bmod 2a \ge a]$ has period $2a$; the sum over $a \le \sqrt Y$ has period $2\,\mathrm{lcm}(1, \dots, \sqrt Y) = e^{(1 + o(1))\sqrt Y}$. No help. Flat (one-modulus) encodings were already refuted in section 51(B). (proved)

**(e) Complexity of the parity sequence.** No lower bound is known (section 41: the only provable floor is class-restricted). The sequence $D_{1/2}(Y) \bmod 2$ is the running parity of the "prime times square" indicator (Section 0), so a $Y^{1/3 - \delta}$ algorithm for it would compute $\sum_m\pi(Y/m^2)$-type parities below every known exponent; conversely nothing forbids it. The experiment below shows the sequence has exactly the structure of its increments: a wheel (small moduli) times noise.

**Best candidate direction (none below $Y^{1/3}$ found).** Every route reduces to one of: the integer hull ($Y^{1/3}$, sharp), exact location of near-divisors (the same object), or analytic approximation (never exact). The one direction not closed by this note is the structural one of section 51(C): an *indirect* endpoint encoding whose regions have small symmetric difference; this note adds that the encoding cannot be analytic (c) and cannot be periodic (d), so it would have to be a lattice count in a region of small affine perimeter that still detects every near-divisor, which section 40 shows is the full arc for direct encodings. Rung E stays open, with the obstruction now stated in three forms (hull sharpness, near-divisor exactness, non-analyticity of parity).

## 3. Experiment: the parity sequence on a window (computed; `parity_seq.py`, exact $D$ checked at 4 points per run)

$Y_0 = 10^{12}$, $L = 10^5$ consecutive $Y$; $d(n)$ by a segmented factorisation sieve with primes to $10^6$; $D(Y_0)$ by the $\sqrt{Y}$ sum.

| statistic | measured | random reference |
|---|---|---|
| mean bit of $D_{1/2} \bmod 2$ | $0.5024$ | $0.5$ |
| flip density $f(n) = 1$ | $0.0623$ | $\sum_m m^{-2}/\ln(Y/m^2) = 0.0625$ |
| autocorrelation of the bit at lags 1–5 | $0.875, 0.761, 0.659, 0.568, 0.491$ | $(1 - 2 \cdot 0.0623)^k = 0.875, 0.766, 0.670, 0.587, 0.513$ |
| runs | $6227$, longest $116$ | $L \cdot 0.0623 = 6230$ |
| Berlekamp–Massey linear complexity, $30000$ bits (bits / flips) | $15000$ / $15000$ | $N/2 = 15000$ |
| flip spectrum: peaks | $1462$ at $1/2$; $468$ at $1/4$; $465$ at $1/3$; $273$ at $2/5$; $223$ at $1/5$; $115$ at $3/7$; $106$ at $1/8$; $105$ at $1/6$; $95$ at $2/9$ | Gumbel max $\approx \ln(L/2) + 0.58 = 11.4$ |
| flip spectrum after removing the mod-30 class means | max $490$ (moduli 7, 8, 9 remain); fraction of bins above $3$: $0.0446$ | $e^{-3} = 0.0498$ |
| flip autocorrelation lags 1–12 | $|{\cdot}| \le 0.03$ | sd $0.003$: the mod-2,3 wheel at this size |

Reading: the parity bit is a slowly flipping bit, exactly the running parity of the prime-times-square indicator; the indicator is a wheel (periodic structure at every small modulus, the structure the locator already exploits with its 31-rough wheel) times a flat-spectrum, maximal-linear-complexity sequence. No structure beyond the wheel at $L = 10^5$. Consistent with no shortcut; says nothing about $Y^{1/3 - \delta}$ (a $Y^{1/3}$ algorithm exists and leaves no trace in these statistics either).

## 4. Labels

| item | label |
|---|---|
| $D(Y) \bmod 2 = \lfloor\sqrt Y\rfloor \bmod 2$; object is $D_{1/2} \bmod 2 = D \bmod 4$; $f(n)$ characterised | proved, checked |
| Polymath 4 statements | recalled (medium), consistent with log sections 8, 33 add., 44 |
| Voronoi truncation cannot pin the integer at $M \le Y^{2/3}$ | computed (three $Y$, five $M$) |
| B-process = hull duality; Fourier route needs exact near-divisors | derived |
| Fast exponential-sum exponent $4/13$ | recalled (medium) |
| mod-2 algebra circular; CRT period $e^{\sqrt Y}$ | proved |
| parity sequence = wheel $\times$ noise, flip density law | computed |
| Problem E | open; no route below $Y^{1/3}$ found; no lower bound |
