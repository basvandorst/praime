# h211: idea 6 (double Poisson and the spectral large sieve) — the dual scale, measured

Registered 14:00:55 UTC 26 Dec 2026 ([`PREDICTION.txt`](PREDICTION.txt), [`REGISTERED.sha256`](REGISTERED.sha256)); runs 14:03–14:20 UTC.
Scripts: [`dual.py`](dual.py), [`ramanujan.py`](ramanujan.py). Data: [`top1e8.json`](top1e8.json), [`top1e10.json`](top1e10.json),
[`d5000.json`](d5000.json), [`d3600.json`](d3600.json), [`d1e10.json`](d1e10.json), [`ram.json`](ram.json).

## 0. What idea 6 proposed and what was to be checked first

Idea 6 of `IDEAS_50_26DEC.md`: Poisson in $n$ and in the residue $j \bmod k$ should turn Theorem N's narrow sum into a
sum over $k$ of Kloosterman sums $S(a,b;k)$ with Bessel weights, and then Kuznetsov plus the Deshouillers–Iwaniec
spectral large sieve should be applied to the $k$-sum, the Farey cut-off $k \le K_0$ being a sharp cut-off in the
Kloosterman modulus, which spectral methods tolerate. Its own named killer: *the dual variables after Poisson are at
the scale $Y^{1/2}$, where the Bessel weights oscillate and the spectral bound is trivial; check the dual scale before
investing.* That check is the whole of this note.

**Verdict: disproved, by two independent failures** — a hypothesis failure (no Kloosterman sums exist in this object;
the only $\bmod\,k$ structure is an additive character, so the complete $j$-sum is a *Ramanujan* sum) and a scale
failure (granting the structure, the Bessel argument is $\asymp K_0$ at every passage, the forced spectral parameter
is $K \approx 13\,Y^{1/6}$, and the spectral side $K^2 \approx 160$–$200\,Y^{1/3}$ is $430$–$620$ times the arithmetic side
$N \approx 0.35\,Y^{1/3}$: the spectral large sieve returns exactly the diagonal of section 248).

The dual scale is **$1.5\,Y^{1/3}$, not $Y^{1/2}$** — idea 6's own guess was wrong by $Y^{1/6}$, and the correction
does not help it: $Y^{1/6}$ is precisely the factor by which the modulus $K_0$ falls short.

## 1. The object

From `THEOREM_N_26DEC.md`, Proposition 4.2, with $u = \sqrt Y$, $L = n + j/k$, $\gamma = Y/x^3$,
$K_0 = 1.1447\gamma^{-1/3}$, $k_1 = 0.44\gamma^{-1/6}$:

$$C_{\rm nar} = \sum_{m \ne 0}\frac{-1}{2\pi i m}\sum_{k_1 < k \le K_0}\ \sum_{j \bmod k}^{\ast}\ \sum_n
e\bigl(2mu\sqrt L\bigr)\,G_m(I_{k,n,j}, j/k), \qquad G_m(I, j/k) = \sum_{x \in I}e(-mjx/k).$$

Write the residue phase as $f(j) = 2mu\sqrt{L} = 2mu\sqrt{n + j/k}$. Then, as functions of the real variable $j$,

$$f'(j) = \frac{mu}{k\sqrt L},\qquad f''(j) = -\frac{mu}{2k^2L^{3/2}},\qquad f^{(d)}(j)\,k^d \asymp mu \ \ (\text{all } d),$$

the last being section 4.4's statement that every van der Corput order fails at once.

## 2. The dual scale (derived, then measured)

**2.1 Poisson in $j$ with the weight present.** The total phase of the $(j,x)$ pair is $f(j) - mjx/k$, with
$\partial_j = mu/(k\sqrt L) - mx/k$. It vanishes at

$$x_{\ast} = \frac{u}{\sqrt L},$$

the passage midpoint. So the stationary point of the $j$-sum is the $x$-sum's own centre: **Poisson in $j$ undoes the
$x$-sum.** This is the Voronoi self-duality of section 4.4, now exact and in one line. Consequences for the dual
variable $h$ of the $j$-Poisson:

- its *height* is $h \approx f'(j) = mu/(k\sqrt L)$, i.e. $\asymp m\,Y^{1/3}$ at the top of the band ($L \asymp 1$,
  $k \asymp K_0 \asymp Y^{1/6}$, $u = Y^{1/2}$) — **not $Y^{1/2}$**;
- its *count* per passage is only $m|I|/k = O(1)$, the width of the weight's frequency range $mx/k$, $x \in I$.

**2.2 Poisson in $n$ is vacuous at the top.** $L$ runs over a window of length $S = \tfrac34Y/X^2$, which is $O(1)$ at
the top of the band: at most one or two levels $n$ per $(k,j)$ (section 4.1). There is no $n$-sum to dualise where
Theorem N is needed. Measured $L$-ranges: $[0.31, 1.24]$ at both top blocks below.

**2.3 The Bessel argument.** A Kuznetsov/DI treatment of a sum of Kloosterman sums $S(h,h';c)$ with modulus $c = k$
and dual variables $h, h' \approx f'$ carries the Bessel factor $J_{2i\kappa}(4\pi\sqrt{hh'}/c)$. Its argument is

$$A = \frac{4\pi\sqrt{hh'}}{c} \approx \frac{4\pi f'}{k} = \frac{4\pi mu}{k^2\sqrt L} \asymp 4\pi m\,\frac{Y^{1/2}}{K_0^2}
\asymp m\,Y^{1/6}\cdot\text{const},$$

since $K_0^2 \asymp Y^{1/3}$ at the top. $J_{2i\kappa}(A)$ is of transitional size for $\kappa \lesssim A/2$ and
exponentially small for $\kappa \gg A$, so the Kuznetsov transform of any admissible test function puts its mass at
$\kappa \lesssim A/2$: **the spectral parameter is forced to $K \approx A/2 \asymp K_0$, by the geometry, with no
freedom in the test function.**

**2.4 Measured** (`dual.py`; passages are maximal runs of constant $(k,n,j)$ with $k > k_1$; $m = 1$):

| $Y$ | $X$ | $\eta$ | $N$ | $K_0$ range | $L$ range | $f'$ | $f'/Y^{1/3}$ | $(\lvert I\rvert/k)$ | $A_{\rm med}$ | $A_{\rm med}/Y^{1/6}$ | $A_{\min}$ | $K^2/N$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $10^8$ | $9000$ | $0.161$ | $169$ | $22.2$–$44.4$ | $0.31$–$1.24$ | $731$ | $1.58$ | $1.83$ | $541$ | $25.1$ | $237$ | $433$ |
| $10^{10}$ | $90\,000$ | $0.162$ | $713$ | $47.8$–$95.6$ | $0.31$–$1.24$ | $3630$ | $1.68$ | $2.15$ | $1326$ | $28.6$ | $513$ | $616$ |
| $10^8$ | $5000$ | $0.128$ | $184$ | $12.3$–$24.7$ | $1.07$–$3.90$ | $709$ | $1.53$ | $1.52$ | $901$ | $41.8$ | $382$ | $1102$ |
| $10^8$ | $3600$ | $0.111$ | $178$ | $8.9$–$17.8$ | $2.09$–$7.71$ | $690$ | $1.49$ | — | $1172$ | $54.4$ | $508$ | $1931$ |
| $10^{10}$ | $41\,975$ | $0.129$ | $773$ | $22.3$–$44.6$ | $1.42$–$5.67$ | $3438$ | $1.60$ | — | $2556$ | $55.1$ | $1016$ | $2113$ |

($f'$, $A$, $\lvert I\rvert/k$, $k$ are medians over all passages of the run; $K = A_{\rm med}/2$; $N$ = narrow passages per $Y$,
$N/Y^{1/3} = 0.364, 0.331, 0.396, 0.383, 0.359$, consistent with section 250's $0.34$.)

Readings:

1. **The dual height is $1.49$–$1.68$ times $Y^{1/3}$ in all five runs** and $0.073$, $0.036$ times $Y^{1/2}$ at the two
   top blocks: idea 6's $Y^{1/2}$ is wrong by exactly $Y^{1/6}$, and the true scale is the one that makes the modulus
   too small.
2. **The dual count per passage is $1.8$–$2.2$**: the $j$-dual is the $x$-sum, one stationary term per passage. The
   stationary point $x_{\ast} = u/\sqrt L$ lies inside $I$ for $94.1$–$96.1$ % of passages and its median distance from
   the passage centre is $0.027$–$0.035$ of the half-length — an independent reproduction of section 250's $0.0316$,
   $0.0320$ with my own code (the few outside are h179's non-interval passages).
3. **$A \gg 1$ at every single passage**: $A_{\min} = 237$ and $513$ at the top blocks. The Bessel weight is in its
   oscillatory regime everywhere, with no exceptional set of transitional passages to work with. This is idea 6's own
   killer, confirmed with a margin of two orders.
4. **$A/Y^{1/6}$ is constant in $Y$** ($25.1 \to 28.6$ at the top over two orders of magnitude; the residual $1.14$ is
   the block's $\eta = 0.161 \ne 1/6$, see 2.5), so $K = 12.6$ and $14.3$ times $Y^{1/6}$.

**2.5 Why the $\eta = 0.128$ blocks drift (derived; it is why the clean statement lives at the top).** With
$X = Y^{1/3 + \eta}$ one has $\gamma = Y^{-3\eta}$, $K_0 \asymp Y^{\eta}$, so

$$\frac{f'}{k} \asymp \frac{u}{k^2} \asymp Y^{1/2 - 2\eta},$$

which equals $Y^{1/6}$ **only at $\eta = 1/6$**, the top of the band. At $\eta = 0.128$ the ratio grows like
$Y^{1/2 - 2\eta - 1/6} = Y^{0.076}$, and the measured growth of $A/Y^{1/6}$ from $41.8$ to $55.1$ over two orders is
$Y^{0.060}$. Registered clause P1 (median $Q/Y^{1/6} \in [0.3,3]$) therefore fails on the high side at the three
$\eta \approx 0.128$ runs ($3.33, 4.33, 4.38$) and holds at the top ($2.00, 2.27$) — the failure is against idea 6,
and the clean exponent is exactly the top-of-band one.

## 3. No Kloosterman sums exist in this object (P5, verified)

A Kloosterman sum needs a multiplicative inverse $\bar h \bmod c$. In the narrow sum:

- the phase $2mu\sqrt{n + j/k}$ is an *algebraic irrationality* in the residue $j$, not a rational function of $j$
  modulo $1$; it has no reduction $\bmod\,k$ at all;
- the only $\bmod\,k$ object is the weight $G_m(I, j/k) = \sum_{x \in I}e(-mjx/k)$, an additive character in $j$.

Verified (`ramanujan.py`, on the $169$ narrow passages of the top block at $Y = 10^8$): $G_m(I, j/k)$ depends on $j$
only through $mj \bmod k$ — over $388$ pairs $(m \le 5$, $k \le 40$, all $j'$ with $mj' \equiv mj)$ the largest
discrepancy is $2.8\cdot10^{-9}$; and the complete coprime $j$-sum is the Ramanujan sum,
$\sum_{j \bmod k}^{\ast}e(-mjx/k) = c_k(mx) = \sum_{d \mid (k, mx)}d\,\mu(k/d)$, to $1.1\cdot10^{-11}$ over $390$
cases $k \le 40$. Ramanujan sums are divisor-sized, $|c_k(q)| \le (k,q)$: they are *complete* sums whose value is
known exactly, so there is nothing for Weil, Kuznetsov or a spectral large sieve to improve. The $j$-dependence that
remains is in the phase, which carries no modular structure — the two are never coupled through an inverse.

To manufacture a genuine $S(a,b;k)$ one must first make the phase rational modulo $1$, i.e. expand it at a rational
point: that is the Farey/Bourgain–Watt route of section 232, where the program is closed. And (P6, checked before
registering) the two primary sources in `references/` for Huxley's chain — Bourgain–Watt 1709.04340v1 and
Li–Yang 2308.14859 — contain **no occurrence** of "Kloosterman", "spectral", "Kuznetsov" or "Deshouillers": in the
frame section 232 verified against the sources, the first and second spacing problems are lattice-counting problems
with no Kloosterman input. Idea 6's premise that Iwaniec–Mozzochi and Huxley "exploit this structure through the
spacing problems" is not supported by the sources we have read (Iwaniec–Mozzochi itself is recall, not read; nothing
here rests on it).

## 4. The scale failure, even granting the structure (P2, P3)

Suppose the structure existed. The spectral side of any Kuznetsov treatment with parameter cut-off $K$ carries
$\asymp K^2$ forms (Weyl law for a bounded level; this is intrinsic, and does not depend on recalling the constants of
the Deshouillers–Iwaniec large sieve, whose shape $(K^2 + N^{1+\varepsilon})\|a\|^2$ — DI, *Invent. Math.* 70 (1982),
Theorem 2 — is **recall, not read from the source in this session**). A spectral treatment beats a diagonal large
sieve only when the arithmetic side is longer than the spectral side:

$$\text{gain} \ \asymp\ \max\Bigl(1, \frac{N}{K^2}\Bigr),\qquad K \approx \frac{A}{2} \approx \frac{2\pi f'}{k}.$$

Measured at the top of the band: $K = 270.4$ and $662.9$, so $K^2 = 157.5$ and $204.0$ times $Y^{1/3}$ against $N = 0.364$ and $0.331$ times $Y^{1/3}$, i.e.

$$\boxed{\ K^2/N = 433 \ (Y = 10^8), \quad 616 \ (Y = 10^{10}) \ }$$

— **a constant, no power of $Y$** (factor $1.42$ over two orders, the $\eta \ne 1/6$ residual of 2.5; the
$\eta = 0.128$ blocks give $1102, 1931, 2113$, the same statement with a worse constant). So the spectral side has
$430$–$620$ times more forms than the arithmetic side has terms: the $(K^2 + N)$ shape returns $K^2$, the bound is
the diagonal, and section 248's finding that the *ordinary* large sieve is already diagonal here ($\Delta U \gg
Y^{1/6}$) is reproduced by the spectral one at the same exponent. Registered P3's window $[10,1000]$ fails on the high
side at the three $\eta \approx 0.128$ runs — again against idea 6.

**What a spectral gain would require (the usable statement).** $K \ll Y^{1/6}$ demands

$$k \;\gg\; \frac{2\pi f'}{Y^{1/6}} \;\approx\; 2\pi\cdot1.5\,Y^{1/3 - 1/6} \;=\; 9.4\,Y^{1/6} \;=\; 8.2\,K_0,$$

i.e. **Kloosterman moduli about eight times above the Farey cut-off**. But $K_0$ is by construction the largest
denominator that resolves a cell ($k^2\gamma \le 1$); above it there is no cell structure to label, and the passages
do not exist. The Farey cut-off is therefore simultaneously the Kloosterman modulus and the forced spectral
parameter, and the two cannot be separated: *this is the $K_0$ wall of sections 234, 248 and 251 in a fourth
coordinate, the modulus.* The lever that remains is the one those sections name: averaging over moduli with the
weight products kept rather than their absolute values (idea 16), needed gain $Y^{1/3}$.

## 5. Registered scoring

| | clause | verdict |
|---|---|---|
| P1 | median $f' \in [100,4000]$ at $Y = 10^8$ (the $Y^{1/3}$ scale, not $Y^{1/2}$) | **holds** ($709, 690, 731$) |
| P1 | median $Q/Y^{1/6} \in [0.3,3]$ at both blocks and at $10^{10}$ | **fails high**: $3.33, 4.33, 4.38$ at $\eta \approx 0.128$; holds at the top ($2.00, 2.27$); cause derived in 2.5 |
| P2 | $A \ge 20$ at every narrow passage | **holds** ($A_{\min} = 237$–$1016$) |
| P2 | median $A/Y^{1/6} \in [3,60]$ | **holds** ($25.1$–$55.1$) |
| P3 | $K^2/N \in [10,1000]$ | **fails high** at $\eta \approx 0.128$ ($1102, 1931, 2113$); holds at the top ($433, 616$) |
| P3 | $K^2/N$ within a factor $3$ across two orders of $Y$ | **holds** ($1.42$ top, $1.92$ at $\eta = 0.129$) |
| P4 | $x_{\ast} = u/\sqrt L$ inside $I$ for $\ge 95$ % of passages | **marginally fails** ($0.941$–$0.961$; the non-interval passages of h179) |
| P4 | median $\lvert x_{\rm mid} - x_{\ast}\rvert \le 0.25$ half-lengths | **holds** ($0.027$–$0.035$; reproduces 250's $0.032$) |
| P5 | $G_m$ depends on $j$ only through $mj \bmod k$; complete sum $= c_k(mx)$ | **holds** ($2.8\cdot10^{-9}$ over $388$; $1.1\cdot10^{-11}$ over $390$) |
| P6 | the two primary sources contain no Kloosterman/spectral/Kuznetsov | **fact**, checked before registering |

Both failures are on the side unfavourable to idea 6, and the verdict rule's prediction — disproved by the hypothesis
failure (P5) and the scale failure (P1–P3) — is what the data give.

## 6. What to do with this

1. The one new general fact worth keeping: **the dual height of the residue variable is $1.5\,Y^{1/3}$ and the dual
   count is $O(1)$** — Poisson in $j$ is the $x$-sum. Any future "dualise and apply machine $M$" proposal can be
   tested against the table in 2.4 in minutes; the question for $M$ is always whether it tolerates a modulus a factor
   $8$ below the square root of its dual variables.
2. The live lever is unchanged (248, 250, 251): keep the weight products (idea 16), needed gain $Y^{1/3}$.
3. Out of scope, one sentence: the Ramanujan-sum structure of §3 says the *complete* $j$-sums are known exactly; the
   narrow sum is a sum of *incomplete* ones, and the only quantity the cut-off $j \bmod k$ hides is the joint
   distribution of $(mj \bmod k,\ u\sqrt{n + j/k} \bmod 1)$ — the joint-equidistribution form of Theorem N, worth one
   line in the barrier paper (idea 46) next to section 250's $\Psi$.
