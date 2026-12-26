# h222 — the quadratic floor-sum primitive (point 49)

Registered 22:31 UTC 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`); addendum registered
22:35 UTC (`PREDICTION2.txt`) after the first P5 run and before `harm2.py`. All runs below.

Object: $F(\alpha,\beta,\gamma;N) = \sum_{t=0}^{N-1}\lfloor \alpha t^2+\beta t+\gamma\rfloor$ for real
$\alpha,\beta,\gamma$; full-period object $S(a,q) = \sum_{t=0}^{q-1}\lfloor a t^2/q\rfloor$,
$\gcd(a,q)=1$. Section 261 leaves this primitive free inside $\mathcal M_d$; it is known for $d=1$
(Euclid) and open for $d=2$, and it is the only thing between the ladder and $Y^{1/4}$.

## 1. The exact reduction (P1)

For integers $a,b,c,q>0$,
$$\sum_{t<N}\Big\lfloor\frac{at^2+bt+c}{q}\Big\rfloor = \frac{a T_2 + b T_1 + cN - \sum_{t<N}\big((at^2+bt+c)\bmod q\big)}{q},$$
$T_2=\sum t^2$, $T_1=\sum t$. `exact.py`: **300 random $(a,b,c,q,N)$, zero failures**, integer
arithmetic. So the primitive is exactly the residue sum $\sum_t (at^2 \bmod q)$ — nothing is lost
or gained by the reduction, and the arithmetic content sits entirely in that residue sum.

## 2. The class-number identity (P2, P3) — classical, verified here

For prime $p$ and $\gcd(a,p)=1$, each nonzero square is hit twice, so
$$\sum_{t<p}(at^2\bmod p) = \frac{p(p-1)}{2} + \chi(a)\sum_{n=1}^{p-1} n\chi(n),\qquad \chi = \Big(\frac{\cdot}{p}\Big).$$
For $p\equiv 3 \pmod 4$, $p>3$, the odd primitive character has $\tau(\chi)=i\sqrt p$ and Dirichlet's
class number formula gives $\sum_{n<p} n\chi(n) = -p\,h(-p)$. Hence

> **Identity (classical, verified).** For every prime $p\equiv3\pmod4$, $p>3$, and every $a$ coprime to $p$,
> $$S(a,p) = \frac{a(p-1)(2p-1)}{6}-\frac{p-1}{2} + \chi(a)\,h(-p),\qquad\text{i.e.}\qquad h(-p) = \chi(a)\Big[S(a,p)-\frac{a(p-1)(2p-1)}{6}+\frac{p-1}{2}\Big].$$

`classnum.py`: **1538 pairs $(p,a)$** over every prime $p\equiv3\pmod 4$ in $[7,2000)$ with up to ten
$a$ each — **zero failures**. $h(-p)$ computed two independent ways (reduced-form count; Dirichlet's
$h=(2-\chi(2))^{-1}\sum_{0<n<p/2}\chi(n)$) — **zero mismatches**. The underlying
$\sum n\chi(n) = -p h(-p)$ verified for **49** primes. Worked recoveries: $h(-7)=1$, $h(-11)=1$,
$h(-23)=3$, $h(-47)=5$, $h(-1999)=27$, each returned exactly by one floor sum and one Legendre symbol.

**P3 holds too:** for $p\equiv1\pmod4$, $\chi(-1)=+1$ forces $\sum n\chi(n)=0$, so
$S(a,p) = a(p-1)(2p-1)/6-(p-1)/2$ exactly — **1175 pairs, zero failures**. The full-period primitive
is free on one residue class and class-number-hard on the other.

**The registered $p=3$ exception holds:** $\sum_{n<3}n\chi(n) = -1$ against $-p\,h(-3) = -3$ ($w=6$).

Independent verification (`verify.py`): $S$ recomputed through the quadratic-residue form
$\sum_t(at^2\bmod p) = 2\sum_{r\in QR}(ar\bmod p)$ — **156 cases, zero failures**; $h$ recomputed by a
second reduced-form enumeration (ordered $a$ then $b$) **and by PARI's `qfbclassno`** (cypari2
available) — **39 primes, zero failures**; the recovery of $h$ from the floor sum re-checked against
PARI in the same loop.

**Consequence (the honest content of idea 21).** A polylog algorithm for the full-period quadratic
floor sum would compute $h(-p)$ in polylog time. Best known: $O(p^{1/4+\varepsilon})$ by
baby-step/giant-step, $O(p^{1/5+\varepsilon})$ under GRH (Shanks), subexponential $L[1/2]$
(Hafner–McCurley) — all **recall**, nothing fetched. So the primitive is not polylog unless class
numbers are. This is a barrier for **point 50**, not for 49 (see §5).

## 3. The Euclid analogue fails by self-duality, not by growth (P4)

Exact reciprocity, counting lattice points under $y=\alpha t^2$ by rows:
$$\sum_{t<N}\lfloor\alpha t^2\rfloor = NM - \sum_{y\le M}\big\lceil\sqrt{y/\alpha}\,\big\rceil,\qquad M=\lfloor\alpha(N-1)^2\rfloor,$$
and the dual sum re-expands as $\sum_{k\ge1}\big(M-\lfloor\alpha(k-1)^2\rfloor\big)^+$ — a floor sum of
**the same $\alpha$** over $K=N-1$ terms. `exact.py`: **40 rational $(\alpha,N)$, both identities exact,
zero failures**, $K/N\in[0.857,0.992]$; `verify.py` re-derives the reciprocity by brute-force lattice
counting — **25 cases, zero failures**.

So the swap is an **involution**, not a contraction. The reason is structural: inverting $y=\alpha t$
gives a line of slope $1/\alpha$ (Euclid contracts — control measured: 6–19 steps on random
$10^6$-sized pairs), while inverting $y=\alpha t^2$ gives $t=\sqrt{y/\alpha}$, whose level sets return
$\lfloor\alpha k^2\rfloor$ with the same $\alpha$ and the same length. There is no quadratic analogue
of the three-term recursion along this route, and nothing grows — it simply returns.

## 4. The harmonic route costs $M \asymp N$ harmonics (P5 confirmed, my own addendum refuted)

With $\lfloor x\rfloor = x-\tfrac12+s(x)$, $s(x)=\sum_{m\ge1}\sin(2\pi mx)/(\pi m)$,
$$F = \alpha T_2 - \tfrac N2 + \sum_t s(\alpha t^2) + \tfrac12\#\{t:\alpha t^2\in\mathbb Z\},$$
and $M_{\min}$ is the least truncation reproducing $F$ exactly (and stably for every larger $M$).
Each harmonic is a quadratic exponential sum, polylog by Hiary's theta algorithm (**recall**), so the
route's cost is $M_{\min}\times$ polylog.

**First run, discarded as an artefact.** `harm.py` with $q=\mathrm{nextprime}(10^7)$, $N\le1600$ gave
$M_{\min}\sim N^{0.113}$ and $N^{0.168}$, ratios falling $4.18\to0.41$. But $t^2\le 2.56\cdot10^6 < q$
there, so $at^2\bmod q$ never completes a residue sweep — the fractional parts are not equidistributed.
The $\alpha=3/q$ rows are degenerate for a second reason: $\alpha N^2<1$, every floor is $0$ and every
$\alpha t^2$ sits beside the integer $0$ (idea 20's extreme), and they never converged within $14N$.

**Proper run.** `harm2.py`, $q=\mathrm{nextprime}(10^9)$, four random $\alpha$, $N=200\ldots6400$:
pooled log-log fit $|{\rm err}(M,N)|\sim c\,N^{p}M^{-s}$ gives
$$p = 0.779\pm0.149,\qquad s = 0.786\pm0.102,\qquad p/s = 0.992,\qquad R^2 = 0.325\ (120\ \text{points}),$$
and the direct fit of $M_{\min}$ against $N$ gives exponent $\mathbf{0.953\pm0.171}$ (bootstrap).
$R^2$ is low — the error is an oscillating quantity and a single fit is weak — but the two independent
estimates agree on **$M_{\min}\asymp N$**. Median count of $t$ with $\|\alpha t^2\|<1/M_{\min}$ is 7,
so exactness is not decided by one near-integer term.

So **P5 is confirmed and my addendum Q1/Q2 (which predicted $p=0.5$, exponent in $[0.25,0.75]$ from
square-root cancellation of signed errors) is refuted**: the errors do add essentially in absolute
value. The theta route therefore costs $\asymp N$ polylog per piece of length $N$ — no better than
evaluating the piece term by term, which is idea 18's killer, now measured.

## 5. Where the ladder actually lives: no full period fits in a piece (V4)

The full-period identity of §2 needs a complete residue system modulo the denominator $q$ of the
quadratic coefficient *actually used*. The algorithm may use any real polynomial matching
$\lfloor Y/t\rfloor$ pointwise, so the question is the least feasible $q$. Changing $\alpha$ by
$\delta$ moves the polynomial by $\delta\ell^2$ across a piece of length $\ell$, so feasibility forces
$|\alpha-a/q|\lesssim \ell^{-2}$; for generic $\alpha$ the best approximation with denominator $\le q$
has error $\asymp q^{-2}$, so $q\gtrsim\ell$ — full periods are excluded, marginally.

Measured exactly (`v4.py`, 2-variable LP in $(\beta,\gamma)$ by `scipy.linprog`, $\alpha=a/q$ scanned
over every $q$ up to $8\ell$ and every admissible $a$):

| $Y$ | $x_0$ | $\ell$ | least feasible $q$ | $q/\ell$ |
|---|---|---|---|---|
| $10^8$ | $1000$ | $22$ | $31$ | $1.409$ |
| $10^8$ | $3000$ | $93$ | $281$ | $3.022$ |
| $10^8$ | $6000$ | $235$ | none $\le 1880$ | — |
| $10^{10}$ | $12000$ | $128$ | $175$ | $1.367$ |
| $10^{10}$ | $30000$ | $433$ | none $\le 3464$ | — |

**Every least feasible denominator exceeds the piece length.** (The Taylor coefficient's own
denominator is $x_0^3$, i.e. $2.7\cdot10^{10}$ to $7.3\cdot10^{14}$ here.) So the class-number identity
is in the wrong regime for the ladder: the ladder needs *partial* sums of length $N<q$, with at most
$O(1)$ periods available and never a complete one.

**P6 is therefore right in its arithmetic and moot in its application.** Had full periods been
available, the trade would favour the ladder, not bar it: pieces $Y^{1/4}$ each costing a class number
of discriminant $\asymp\ell=Y^{1/4}$ is $Y^{1/4}\cdot Y^{1/20}=Y^{0.300}<Y^{1/3}$ under Shanks, and
$Y^{1/4+o(1)}$ with Hafner–McCurley (both recall) — because the discriminant is a power of $Y$, not
$Y$ itself. Idea 21's "conditional barrier under class-group hardness" is wrong twice over: class
numbers are cheap at piece scale, and no full period fits anyway.

## 6. Verdict for 49

The primitive is **open**, and now open in one sharply stated regime: partial quadratic floor sums of
length $N$ with denominator $q\gg N$. Three routes are closed, each with its reason:

1. **Reciprocity (idea 19).** An involution, not a contraction — proved in two lines, verified two ways.
2. **Harmonics / theta (idea 18).** $M_{\min}\asymp N$ harmonics (exponent $0.953\pm0.171$), so the
   cost is $N\cdot$polylog, at best the cost of direct evaluation.
3. **Full periods / class numbers (idea 21).** Exactly reduces to $h(-p)$ — a real barrier for the
   polylog claim of point 50 — but no full period fits inside a ladder piece, so it is not the
   ladder's obstruction.

**Worth a point? No.** The class-number reduction is Dirichlet's formula in elementary dress
(classical; verified here, not discovered), and the two closures are negative. What changes is the
target: 49's remaining content is the *partial* quadratic floor sum, and the natural next object is
idea 20's near-divisor location, which is what any "approximate then round" method must pay — the
median-7 near-integer count of §4 is its empirical shadow.

## 7. Prior art (recall unless stated)

No network access was used and nothing in `references/` covers this; everything below is **recall**
and must be checked before any claim of novelty: Hiary's theta algorithm for quadratic exponential
sums (poly in $\log N$, $\log1/\varepsilon$) and his cubic-sum work; Landsberg–Schaar reciprocity for
quadratic Gauss sums; Zagier's higher-dimensional Dedekind sums; the AtCoder-library `floor_sum` and
the "universal Euclidean algorithm" for $\sum f(\lfloor(ai+b)/c\rfloor,i)$, which covers polynomial
weights over a *linear* inner floor only; Coppersmith and Howgrave-Graham on divisors in short
intervals; Shanks and Hafner–McCurley on class numbers. The identity of §2 should be assumed known.

## 8. Files

`PREDICTION.txt`, `PREDICTION2.txt`, `REGISTERED.sha256`; `classnum.py` → `cn.json`;
`exact.py` → `exact.json`; `harm.py` → `harm.json` (discarded run, kept for the record);
`harm2.py` → `harm2.json`; `verify.py` → `verify.json`; `v4.py` → `v4.json`.
