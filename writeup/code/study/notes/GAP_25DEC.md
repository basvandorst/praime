# The next prime gap: rungs A–D, first pass, 25 Dec 2026

Plan: [PLAN_GAP_25DEC.md](PLAN_GAP_25DEC.md). Score **5 → 18** of 50 (rung A complete: 12; rung B partly: +4; rungs C(i) and D first pass: +2). Loops 186–193 (forks, hand-off) and the main session. Clock labels from `date`, UTC.

## 1. Rung A1: the gap law given the residues, no fitted constant (registered 48/48)

Files: [`../gap/a1/`](../gap/a1/) (`DERIVATION.md`, `PREDICTION.txt` with sha `dca6a8be…` at 08:49:31, `lib.py`, `predict.py`, `measure.py`, `check.py`, results `c1.txt`, `c2.txt`, `check.txt`).

**Law.** For a prime $p$ and level $z$ let $d_1 < d_2 < \dots$ be the offsets with $\gcd(p + d, z\#) = 1$ *(exact, proved)*. Then

$$P_z(g = d_i \mid p \bmod z\#) = q(d_i)\prod_{j < i}\bigl(1 - q(d_j)\bigr), \qquad q(d) = \frac{m_z\,c_z\,f_z(d)}{\ln p},$$

$$m_z = \prod_{l \le z}\frac{l}{l - 1}, \qquad c_z = \prod_{l > z}\Bigl(1 - \frac{1}{(l-1)^2}\Bigr), \qquad f_z(d) = \prod_{l > z,\ l \mid d}\frac{l - 1}{l - 2}.$$

$q$ is the Hardy–Littlewood pair factor *(derived)*; independence of the sites is the thinning rule *(heuristic)*; the mean of $c_z f_z$ over $d$ is $1$ *(proved)*.

**Prediction without primes.** Log-loss and best-guess hit rate of level $z$ are computed as cross-entropy under the level-97 law on random integers of the cell coprime to $97\#$.

**Fresh cells** $[5.0\cdot10^6, 5.2\cdot10^6)$ ($12894$ primes) and $[10^9, 10^9 + 2\cdot10^6)$ ($96417$ primes), predicted / measured:

| level | loss, cell 1 (bits) | hit, cell 1 | loss, cell 2 (bits) | hit, cell 2 |
|---|---|---|---|---|
| exponential | 4.299 / 4.304 | .086 / .082 | 4.746 / 4.747 | .064 / .063 |
| $z = 2$ | 4.223 / 4.226 | .147 / .147 | 4.665 / 4.666 | .115 / .115 |
| $z = 3$ | 3.651 / 3.655 | .171 / .170 | 4.112 / 4.114 | .131 / .128 |
| $z = 5$ | 3.295 / 3.298 | .228 / .229 | 3.767 / 3.769 | .171 / .169 |
| $z = 7$ | 3.040 / 3.042 | .273 / .274 | 3.522 / 3.523 | .204 / .203 |
| $z = 11$ | 2.877 / 2.880 | .304 / .306 | 3.365 / 3.368 | .228 / .225 |
| $z = 13$ | 2.738 / 2.740 | .331 / .333 | 3.232 / 3.236 | .249 / .246 |
| $z = 31$ | 2.330 / 2.329 | .420 / .422 | 2.849 / 2.851 | .316 / .312 |

Registered clauses: log-loss 16/16 (largest deviation $0.005$ bits), hit rate 16/16, calibration 14/14, monotone ladder 2/2. Open: the hit rate at $10^9$ is $0.002$–$0.004$ below prediction at six levels (inside the band, at the noise of the 20000-sample prediction). `check.py` (plain integers, sympy) reproduces $z = 7$ and $z = 31$ to four decimals.

**Correction of the plan.** The best guess is the first admissible offset, so the hit rate is $\approx m_z c_z/\ln p$: $30.6\,\%$ at $z = 7$ and $47\,\%$ at $z = 31$ near $10^6$, not $25\,\%$ and $44\,\%$ (the plan used $e^{\gamma}\ln 7 = 3.47$ for $m_7 = 4.375$).

Classical: Hardy–Littlewood, Gallagher, Cramér–Granville. Ours: the residue ladder with no constant, its prime-free loss prediction, the registered test.

## 2. Rung A2: the information budget and "nothing else helps" (registered 72/72)

Files: [`../gap/a2/`](../gap/a2/) (`DERIVATION.md`, `PREDICTION.txt` with sha `82616528…` at 08:54:44, `lib.py`, `theory.py`, `run.py`, `verdict.py`, `check.py`, `verdict_f6e6.txt`, `verdict_f2e9.txt`, `check_output.txt`).

**Saturation curve** *(derived; Buchstab + thinning)*. A $z$-rough integer near $x$ is prime with probability $s_z = 1/(u\,\omega(u))$, $u = \ln x/\ln z$, $\omega$ the Buchstab function. The bits of the gap that remain after the residues up to $z$:

$$R(z) = H(g \mid p \bmod z\#) = \frac{h(s_z)}{s_z}, \qquad h(s) = -s\log_2 s - (1 - s)\log_2(1 - s),$$

which is $0$ exactly at $z = \sqrt x$ *(proved endpoint)*. Measured log-loss follows $R(z)$ within $0.006$ bits on $[6.0\cdot10^6, 6.2\cdot10^6)$ (A) and $0.009$ on $[2\cdot10^9, 2\cdot10^9 + 2\cdot10^6)$ (B) at all 12 levels.

| cell | $H(g)$ measured (predicted) | $R(7)$ | $R(31)$ | $R(199)$ | $R(x^{1/2.2})$ |
|---|---|---|---|---|---|
| A | 4.229 (4.224) | 3.06 | 2.34 | 1.58 | 0.72 |
| B | 4.707 (4.710) | 3.58 | 2.91 | 2.21 | 0.73 |

The residues up to 31 supply $1.89$ (A) and $1.81$ (B) bits; the other $2.3$–$2.9$ bits sit in the primes between 31 and $\sqrt x$.

**Other features on top of the residues** (excess log-loss gain over a shuffled control, bits per gap):

| feature | predicted | measured |
|---|---|---|
| previous gap, $z = 2$ | 0.333 (A), 0.310 (B) | 0.323, 0.315 |
| previous gap, $z = 3$ | 0.0142 (fakes), 0.011 (formula) | $0.0151 \pm 0.0006$ (B) |
| previous gap, $z = 31$ | $1.2\cdot10^{-4}$ | $+0.00004 \pm 0.0005$ (B) |
| 20 Legendre symbols, $z = 31$ | 0 | $+0.0001 \pm 0.0006$ (B) |
| 50 zero phases, $z = 31$ | $4\cdot10^{-8}$ (B) | $+0.0003 \pm 0.0002$ (B) |

**Law for the previous gap** *(derived from the Hardy–Littlewood triple factor; confirmed at $z = 3$, below the noise at $z \ge 7$)*:

$$I(g_{\rm prev}\,;\,g \mid p \bmod z\#) \approx \sum_{l > z}\frac{1}{2\ln 2\,(1 - s_z)\,l^3}\ \text{bits}.$$

So the plan's sharp claim holds at the noise of the test, with one correction of wording: the previous gap is not exactly worthless beyond the residues, it carries about $10^{-4}$ bits at $z = 31$. The whole Lemke Oliver–Soundararajan anticorrelation ($0.32$ bits) is in the residues mod 3 and 5.

Limits: the zero test at B is weak (the 50 phases are almost constant over the window); the bands at A are $0.006$–$0.02$ bits. No prior-art search was done for $R(z) = h(s)/s$ or the $1/l^3$ law.

## 3. Rung B, first part: what a count oracle needs to locate the next prime

Files: [`../gap/b/`](../gap/b/) (`loc.py` oracle-model simulation, `real.py` the real locator on [`../parity/parity.c`](../parity/parity.c), `real_output.txt`).

**Correction of the plan** *(proved)*. Bisection on $\pi(y) \bmod 2$ is not monotone: an unchanged parity at the midpoint means $0$ or $2$ primes passed. Parity bisection finds a prime (the Polymath 4 problem), not certifiably the next one.

**Proposition (oracle model)** *(proved)*. Let the oracle return $\pi(y) - \pi(p) \bmod m$, and let $D(k)$ be the least diameter of an admissible $k$-tuple ($D(2), D(3), \dots = 2, 6, 8, 12, 16, 20, 26, 30, 32, 36, 42, 48$).

1. Upper bound: a window $(a, a + D(m)]$ above $m$ holds fewer than $m$ primes (they would form an $m$-tuple of diameter below $D(m)$), so one query certifies that it is empty, and inside a non-empty window bisection on "count $\ne 0$" is monotone. Queries: $\lceil g/D(m)\rceil + \log_2 D(m)$.
2. Lower bound for $m = 2$: if no query point lies between two consecutive candidates not known to be composite, the answers are the same when both are prime. So a certificate needs a query between every two consecutive candidates: the parity oracle is candidate-by-candidate. In general each run of $m$ consecutive candidates needs a query.
3. With the exact count ($m = \infty$): gallop and bisect, $O(\log g)$ queries.

Simulation (`loc.py`, oracle from a sieve; all outputs correct for $18259$ primes above $10^9$ and $13525$ above $10^{12}$), mean queries per prime:

| $m$ | 2 | 3 | 4 | 6 | 12 | exact |
|---|---|---|---|---|---|---|
| $10^9$ | 11.38 | 6.46 | 6.00 | 5.79 | 6.55 | 7.49 |
| $10^{12}$ | 14.80 | 7.60 | 6.85 | 6.20 | 6.70 | 8.23 |

**The real locator, $m = 2$** (`real.py`: $p_{n+1}$ is the first odd $y > p_n$ where the parity from the lattice counts flips; no sieve of the range, no primality test; checked against `sympy.nextprime`):

| $x$ | primes | wrong | queries per prime | operations per query | seconds per prime |
|---|---|---|---|---|---|
| $10^9$ | 300 | 0 | 11.15 | $6.2\cdot10^5$ | 0.07 |
| $10^{12}$ | 150 | 0 | 15.30 | $1.9\cdot10^7$ | 0.85 |
| $10^{14}$ | 15 | 0 | 16.40 | $1.6\cdot10^8$ | 7.0 |

Local exponent of the cost per query: $0.49$ ($10^9 \to 10^{12}$), $0.47$ ($10^{12} \to 10^{14}$).

**Where this leaves rung B.** Costs per query in the repo: $\pi \bmod 2$ in $x^{5/12}$, $\pi \bmod 4$ in about $x^{1/2}$, $\pi \bmod 3$ in $x^{5/9}$; exact $\pi$ in $x^{2/3}$ (combinatorial) or $x^{1/2 + \epsilon}$ (analytic). The gap entropy is under 5 bits, and a mod-6 oracle already needs only about 6 queries; the cost sits entirely in one query. The obstacle is therefore one statement: a count of primes in $(p, p + h]$ modulo $m \ge 3$, or exact, cheaper than at $p^{1/2}$. Assumptions to break next: (i) the queries are differences $\pi(y) - \pi(p)$ of two full counts (rung C: the thin shell); (ii) the counts are lattice counts (rung D: zeros).

To run: compile `parity.c` (`gcc -O2 -o parity parity.c -lm`) next to `real.py`, then `python3 real.py 1e12 150`.

## 4. Rung C(i): the thin shell on the lattice route (loops 194–195, hand-off, 08:59 UTC)

Files: [`../gap/c1/`](../gap/c1/) (`RESULT.md`, `ident.py`, `hulldiff.py`, outputs).

**Window identity** *(proved; brute force 0 failures in 60 random windows; engine 0 of 40 windows near $10^9$–$10^{10}$)*:

$$V(p + h) - V(p) = \sum_{p < n \le p + h} 2^{\omega(n) - 1} \equiv \#\{\text{prime powers in } (p, p + h]\} \pmod 2, \qquad D(p + h) - D(p) = \sum_{p < n \le p + h} d(n).$$

Computing the right side directly is finding the divisors of the $h$ window numbers: the sieve.

**The change is local** *(computed)*. From $p$ to $p + 2$ the hull of the hyperbola loses 21 of 1464 vertices at $10^8$, 49 of 8227 at $10^{10}$, 23 of 43016 at $10^{12}$. At $10^{12}$ the share of the hull that differs is $0.19\,\%$ ($h = 10$), $2.6\,\%$ ($h = 100$), $98\,\%$ ($h = 10^4$). The vertices that disappear are the lattice points of the shell $p < ab \le p + h$; in the zone $a > \max(2h, p^{1/3})$ every shell point is a hull vertex of $p$ (8/8, 41/41, 536/536 at $10^{12}$ for $h = 2, 10, 100$). For $h = 1$ *(proved)*: $d(p + 1)$ equals the number of hull vertices of $p$ on the hyperbola $xy = p + 1$.

**Verdict** *(derived and computed; no lower bound proved)*. The window changes only $O(h\ln p)$ vertices among about $p^{1/3}\ln p$, but nothing marks them before the walk reaches them. On this route the parity of $\pi$ on $(p, p + h]$ costs $p^{5/12}$ whatever $h$ is. Assumptions: (i) the curve is read through its hull vertices in order; (ii) the vertices with $\{p/a\}$ within $h/a$ of 1 cannot be found without visiting or factoring. To break next: (ii), by an analytic expression for the fractional-part sum (Voronoi, exponential sums), whose cost could depend on $h$.

## 5. Rung D: the zeros; the plan's claim refuted (loops 198–199, hand-off, registered 5/6)

Files: [`../gap/d1/`](../gap/d1/) (`DERIVATION.md`, `PREDICTION.txt` with sha `baea69f7…` at 09:02:50, `lib.py`, `meas.py`, `fit.py`, `verdict.py`, `check.py`, `verdict.txt`, `check.txt`, `r_*.json`).

**Refuted**: "the window count from zeros up to $T \gg h\log^2 p$". The truncation error carries no factor $h$.

**Law** *(derived; Weil explicit formula with a Gaussian kernel of width $w$ in $x$)*. The truncated zero sum sees the primes at resolution $w = \kappa x/T$, $\kappa \approx 2.5$.

- Certificate (every odd candidate up to $p_{n+1} + 2$ decided within $1/2$): $w < \sqrt{2/\ln 2} = 1.70$, so $T \approx 1.5\,x$, independent of the gap; about $0.24\,x\ln x$ zeros.
- Location only (first peak rounds to $p_{n+1}$, no certificate): $T \approx 5.9\,x/g_2$ with $g_2$ the gap after $p_{n+1}$.

**Measured** (50 primes each; zeros up to height 74000):

| $x$ | certificate, median $T/x$ | location, median $T/x$ | location, median $T g_2/x$ |
|---|---|---|---|
| $10^3$ | 1.68 | 1.1 | 5.82 |
| $10^4$ | 1.66 | 0.77 | 5.93 |
| $4\cdot10^4$ (registered) | 1.64 | 0.59 | 5.88 |
| $10^5$ | none below $T_{\max}$ | 36/50 located | 5.90 |

Fitted exponents of $T$ (pooled): $x^{0.963}$, $g^{0.035}$, $g_2^{-0.38}$. The one failed clause: at $2\cdot10^5$ a prime with $g_2 = 2$ was located although the clause said all located have $g_2 \ge 12$. `check.py` (sympy, direct prime sums): $T/x$ between $1.49$ and $1.58$.

**Corrected rung D.** Given the zeros to height $1.5\,x$, the next gap after $p \sim x$ is certified, at cost $x^{1 + o(1)}$: worse than the parity engine and than Lagarias–Odlyzko ($x^{1/2 + \epsilon}$). Obstacle: resolution $w$ costs frequency $x/w$ (time-bandwidth). Assumptions: zeros summed one by one; a single-bump kernel; one L-function. To break next: the band-limited zero sum evaluated without the individual zeros, or a wide kernel with count queries at the edges.

## 6. State after rungs A–D, first pass

Score **18** of 50. Every exact candidate-free route we have costs a power of $p$ per query, and both ways to exploit the shortness of the window meet the same wall: the change is local ($O(h\ln p)$ lattice vertices; resolution $x/h$ in frequency) but locating it costs the global walk. The two walls are twins (divisor side, zero side); the next target is the analytic form of the fractional-part sum $\sum_a(\{p/a\} - \{(p + h)/a\})$ and its dual zero sum, with cost as a function of $h$.
