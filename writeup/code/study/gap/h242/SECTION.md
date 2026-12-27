## 285. Idea 17 (the degree-$d$ ladder): the one primitive is **equivalent to a class number**, hence open, and factoring-adjacent

Idea 17 states that 49 and 50 reduce to one primitive: the exact sum $\sum_{t \le N}\lfloor P(t)\rfloor$
for $\deg P = d$ in time $\mathrm{poly}(d, \log N)$, known at $d = 1$ by Euclid and open at $d = 2$.
Worked in isolation from the ladder, which is already settled (266–270, 282).

**1. The input representation is not the obstruction.** $\lfloor \alpha t^2 \rfloor$ changes only
when $\alpha t^2$ crosses an integer, so $2\log N + O(1)$ bits of $\alpha$ fix every floor up to
$t = N$. Polynomial, therefore not where the difficulty sits.

**2. The identity (proved, then checked against independent class numbers).** For $q$ prime,
$t^2 \bmod q$ hits $0$ once and each quadratic residue twice, so
$\sum_{t<q}(t^2 \bmod q) = 2R = \tfrac{q(q-1)}{2} + \sum_n \chi(n) n$; for $q \equiv 3 \pmod 4$,
$q > 3$, Dirichlet gives $\sum_n \chi(n) n = -q\,h(-q)$, and $t^2 \bmod q = t^2 - q\lfloor t^2/q\rfloor$
turns this into

$$\sum_{t=0}^{q-1}\Big\lfloor \frac{t^2}{q}\Big\rfloor \;=\; h(-q) \;-\; \frac{q-1}{2} \;+\; \frac{(q-1)(2q-1)}{6}.$$

Derived by hand before any run. Verified with $h(-q)$ computed by **counting reduced binary
quadratic forms** of discriminant $-q$ — no character sum, no floor sum, so the test is independent
of the algebra it tests: **0 failures in 154 primes $q \le 2000$** and **0 failures in 517 primes
with $10^4 < q < 2\cdot 10^4$** (held out). $F(1999) = 1330029 \Rightarrow h = 27$;
$F(19991) = 133193569 \Rightarrow h(-19991) = 199$. The identity is an equality with elementary
terms, so it runs **both ways** in $O(1)$ arithmetic.

**3. What this costs the ladder.** A $\mathrm{poly}(\log q)$ algorithm for the exact degree-2 sum
computes $h(-q)$ in $\mathrm{poly}(\log q)$, which no classical algorithm does (*recall*: Shanks
baby-step giant-step $O(q^{1/4+\varepsilon})$; subexponential $L[1/2]$ under GRH, Hafner–McCurley;
polynomial only quantumly, Hallgren). Conversely the best known cost for the primitive is
$q^{1/4+\varepsilon}$, and the ladder's balance needs a per-piece exponent **strictly** below
$1/(d+2) = 1/4$ at $d = 2$: the best known algorithm for the primitive sits exactly *on* the
break-even exponent, so degree 2 buys nothing even granting Shanks in full. The excluded resource
— factoring-adjacent arithmetic — arrives here from a new direction.

**4. A three-distance analogue exists one order up, and still gives no descent.** For 100 random
$\alpha$: the distinct **first** differences of $\lfloor \alpha t^2\rfloor$ grow linearly (fitted
exponent **1.0028**; medians 80, 238.5, 808, 2422, 8067 at $l = 10^2 \dots 10^4$), but the
**second** differences take at most **4** values at every $l$ and every $\alpha$, since
$\Delta^2\lfloor\alpha t^2\rfloor = 2\alpha - \Delta^2\{\alpha t^2\}$ with $\{\cdot\} \in [0,1)$
(4 values in 429 of 500 cases, 3 in 70, 2 in 1). So "the degree-2 alphabet is $\Theta(\ell)$"
(266–270) is a statement about first differences only. The bounded second alphabet buys no
descent because, by item 2, the state that would have to contract is the class group.

**5. The Fourier route is not the engine.** Exactness needs $|T - \psi_M| < 1/2$ with
$T = \sum_t \psi(\alpha t^2)$ exact. At the **full period** — the case tied to theory, since the
answer *is* $h(-q)$ — the least $M$ grows as a power: fitted exponent **0.6985** in $q$, with
$M/\sqrt q$ drifting up 5.8 → 13.0 over $q = 2003 \dots 7927$ (exploratory, after the verdict).
For partial sums the two measurements **conflict**: the least-$M$ scan fits exponent 1.0105 in
$\ell$ (median $M$ = 18.5, 45.5, 198, 494, 1877, with 3 of 8 runs at $\ell = 10^4$ never reaching
exactness under a cap of 4000), while the held-out tail error at fixed $M = 200$ *saturates* at
$2.4$–$2.7$ for $\ell = 10^4 \dots 10^5$ (exponent 0.1938), which a linear least-$M$ law cannot
produce. One of the two measures something other than what it was named; **owed**. Either way
idea 18's own stated killer stands: a power of the length in harmonics, so polylog per harmonic
does not give a polylog exact sum.

**6. A companion identity, recovered from a failed clause.** P2 registered that the identity
would *fail* for $q \equiv 1 \pmod 4$. It did not — both sides vanish, because $-q$ is then not a
discriminant, and the floor sum is exactly elementary:
$\sum_{t<q}\lfloor t^2/q\rfloor = \frac{(q-1)(2q-1)}{6} - \frac{q-1}{2}$ (147 primes; $q=5$:
$4 = 6-2$), which is $\sum_n\chi(n)n = 0$ for the even real character. **The arithmetic content of
the degree-2 floor sum lives only in $q \equiv 3 \pmod 4$.**

**7. Verdict: option (c), with teeth.** The primitive is not solved and not impossible; it is
*equivalent*, in $O(1)$ arithmetic and in both directions, to computing class numbers of imaginary
quadratic fields — a recognised open problem. Not found in the literature as a floor-sum statement
(*recall*; `references/` holds only Bourgain–Watt and Li–Yang).

**Registered clauses that failed.** **P5** (least-$M$ exponent 0.50 ± 0.10) is refuted, and my two
measurements of it disagree, so no law is established — this failed against my own hope of an
$\ell^{1/2}$ route, which would have been the positive result. **P3's integrality clause**: $H(q)$
is non-integral exactly when $3 \mid q$ (333 of 999 odd $q \le 2000$; $H(15) = 7/3$); its
non-negativity held and $H \neq h$ for all 345 composite $q \equiv 3\ (4)$, as predicted. **P2**
failed and was vacuous (item 6). **P6** held at $\ell = 1000$ (ratio 7.53) and failed at
$\ell = 3000$ (0.74). **P4's sub-clause** failed: the typical second alphabet is 4, not "2 or 3";
the bound $\le 5$ held everywhere. **P1 held at both scales.**
