# h242 — idea 17, the one primitive of the degree-$d$ ladder

Clock: started 11:40 UTC 27 Dec 2026, verdict fixed 12:05 UTC, held-out runs after that.

## What idea 17 claims

That the whole of 49 and 50 reduces to one primitive: the exact sum $\sum_{t\le N}\lfloor P(t)\rfloor$
for $\deg P = d$ in time $\mathrm{poly}(d, \log N)$; known at $d=1$ (Euclid), open at $d=2$.
I worked the primitive in isolation, since the surrounding ladder is already settled (266–270, 282).

## 1. The input representation is not the obstruction

$\lfloor \alpha t^2\rfloor$ changes only when $\alpha t^2$ crosses an integer, so $\alpha$ to
$2\log N + O(1)$ bits determines every floor up to $t = N$ unless a crossing is hit exactly.
That is polynomial in $\log N$, so "how many bits of $\alpha$" is *not* where the difficulty is.
I priced it first because the brief asked; the difficulty is arithmetic, not representational.

## 2. The identity: the full-period degree-2 floor sum **is** a class number

For $q$ prime, as $t$ runs over $0..q-1$ the value $t^2 \bmod q$ hits $0$ once and each quadratic
residue exactly twice, so with $R$, $N$ the sums of residues and non-residues,

$$\sum_{t=0}^{q-1}(t^2 \bmod q) = 2R = (R+N) + (R-N) = \tfrac{q(q-1)}{2} + \sum_{n=1}^{q-1}\chi(n)\,n .$$

For $q \equiv 3 \pmod 4$, $q > 3$, Dirichlet's class-number relation gives
$\sum_{n}\chi(n)n = -q\,h(-q)$. Substituting $t^2 \bmod q = t^2 - q\lfloor t^2/q\rfloor$ and
$\sum_{t<q} t^2 = \tfrac{(q-1)q(2q-1)}{6}$:

$$\boxed{\ \sum_{t=0}^{q-1}\Big\lfloor \frac{t^2}{q}\Big\rfloor \;=\; h(-q) \;-\; \frac{q-1}{2} \;+\; \frac{(q-1)(2q-1)}{6}\ }$$

Derived by hand before any run (checked on paper at $q = 7$: $F = 11 = 1 - 3 + 13$).

**Verification, independent by construction.** $h(-q)$ is computed by *counting reduced binary
quadratic forms* of discriminant $-q$ — no character sum, no floor sum — so the check cannot
reproduce its own algebra. Exact integers throughout.

| test | primes | failures |
|---|---|---|
| $7 \le q \le 2000$, $q \equiv 3 \ (4)$ | 154 | **0** |
| held out, $10^4 < q < 2\cdot10^4$ | 517 | **0** |

Worked values: $F(7) = 11$, $F(1999) = 1330029 \Rightarrow h = 27$; held out,
$F(19991) = 133193569 \Rightarrow h(-19991) = 199$, matching the form count.

Because the identity is an equality with elementary terms, it runs **both ways**: the primitive
gives $h(-q)$ and $h(-q)$ gives the primitive, each in $O(1)$ arithmetic operations.

## 3. What that costs the ladder

1. A $\mathrm{poly}(\log q)$ algorithm for the exact degree-2 sum computes $h(-q)$ in
   $\mathrm{poly}(\log q)$. No such classical algorithm is known. *(Recall, not in `references/`:
   Shanks' baby-step giant-step $O(q^{1/4+\varepsilon})$; subexponential $L[1/2]$ under GRH,
   Hafner–McCurley; polynomial only on a quantum computer, Hallgren.)*
2. Conversely, the best known cost for the primitive is $q^{1/4+\varepsilon}$ — and the ladder's
   balance needs a per-piece exponent **strictly** below $1/(d+2) = 1/4$ at $d = 2$ (266–270).
   So even granting Shanks in full, degree 2 buys exactly nothing: the best known algorithm for
   the primitive sits *on* the break-even exponent.
3. This is the project's own excluded resource arriving from a new direction: class-number
   computation is the factoring-adjacent object, consistent with 49's barrier paper.

## 4. Is there a descent at degree 2?

At $d=1$ the gap alphabet is three (three-distance) and Euclid contracts the modulus.

- **First differences** of $\lfloor \alpha t^2\rfloor$: distinct count grows linearly, fitted
  exponent **1.0028** (medians 80, 238.5, 808, 2422, 8067 at $l = 10^2 \dots 10^4$).
- **Second differences**: at most **4 distinct values**, at every $l$ and every one of 100 random
  $\alpha$ — because $\Delta^2\lfloor\alpha t^2\rfloor = 2\alpha - \Delta^2\{\alpha t^2\}$ and the
  fractional part lives in $[0,1)$. Distribution over 500 (α, l) pairs: 4 values in 429, 3 in 70,
  2 in 1.

So a bounded-alphabet analogue of the three-distance theorem **does** exist one order up, and the
earlier sections' "$\Theta(\ell)$ alphabet at degree 2" is a statement about first differences
only. It still yields no descent, and item 3 says why: the state that would have to contract is
the class group, not a modulus.

## 5. The Fourier route is not the engine

With $\psi(x) = 1/2 - \{x\}$ and $\psi_M$ its $M$-harmonic truncation, exactness needs
$|T - \psi_M| < 1/2$ where $T = \sum_t \psi(\alpha t^2)$ (computed as an exact rational).

- **Full period** (exploratory, added after the verdict, and the case tied to theory because the
  answer *is* $h(-q)$): least $M$ grows as a **power**, fitted exponent **0.6985** in $q$, with
  $M/\sqrt q$ drifting up from 5.8 to 13.0 over $q = 2003 \dots 7927$. Not polylog.
- **Partial sums**: the two measurements I ran **conflict**, and I report that rather than pick
  one. The least-$M$ scan gave a fitted exponent 1.0105 in $l$ (median $M$ = 18.5, 45.5, 198,
  494, 1877; 3 of 8 runs at $l = 10^4$ never reached exactness under a cap of 4000), while the
  held-out tail-error law at fixed $M = 200$ *saturates* at $\approx 2.4$–$2.7$ for
  $l = 10^4 \dots 10^5$ (fitted exponent 0.1938), which is incompatible with a least $M$ growing
  linearly. One of the two is measuring something other than what I named. **Owed.**

Either way the conclusion for idea 18's engine is unchanged and was already its stated killer:
exactness needs a number of harmonics that is a power of the length, so a polylog-per-harmonic
engine does not give a polylog exact sum.

## 6. A true companion identity, recovered from a failed clause

I registered P2 expecting the identity to *fail* for $q \equiv 1 \pmod 4$. It did not fail — and
the reason is that both sides vanish: $-q \equiv 1 \pmod 4$ is not a discriminant, so the form
count is 0, and the floor sum is exactly elementary,

$$\sum_{t=0}^{q-1}\Big\lfloor\frac{t^2}{q}\Big\rfloor = \frac{(q-1)(2q-1)}{6} - \frac{q-1}{2}
\qquad (q \equiv 1 \bmod 4),$$

checked at 147 primes ($q=5$: $4 = 6-2$). This is $\sum_n \chi(n) n = 0$ for the even real
character. So **the arithmetic content of the degree-2 floor sum appears only for
$q \equiv 3 \pmod 4$** — the clause was vacuous as registered, and what it actually shows is
where the hard half lives.

## 7. Answer to the brief's item 4

**(c) reducible to a recognised open problem** — and more than reducible: *equivalent*, in $O(1)$
arithmetic, to computing $h(-q)$ for imaginary quadratic fields. Not solved by me, not impossible,
and not in the literature as a floor-sum statement as far as I can tell (marked recall).

## Registered clauses: what failed

- **P5 failed** (registered 0.50 ± 0.10 for the least-$M$ exponent). Refuted, and worse: my two
  measurements of it disagree, so no law is established. This failed against my own hope of an
  $l^{1/2}$ route, which would have been a positive result.
- **P3's integrality clause failed**: $H(q)$ is non-integral exactly when $3 \mid q$ (333 of the
  999 odd $q \le 2000$; e.g. $H(15) = 7/3$). Non-negativity held; $H \neq h$ for **all** 345
  composite $q \equiv 3 \ (4)$, as predicted.
- **P2 failed and was vacuous** — see §6; the failure produced the companion identity.
- **P6 mixed**: near-divisor ratio 7.53 at $l = 1000$ (clause held) but 0.74 at $l = 3000$
  (failed). With one denominator grid this is not a measurement of what I named.
- **P4's sub-clause failed**: typical second-difference alphabet is 4, not "2 or 3"; the bound
  $\le 5$ held at every $l$ and every $\alpha$.
- **P1 held at both scales**, including held out: 0 failures in 154 + 517 primes.

## Owed

The partial-sum harmonic count (§5) is unresolved. The $q^{0.6985}$ full-period exponent is from
12 moduli under a cap and should not be quoted as a law; what is solid there is only "a power,
not polylog".
