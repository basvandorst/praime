# h253 — idea 30: the unit-cost arithmetic model, and fixing the cost model

Started 27 Dec 2026, 12:24 UTC. Section written as 297.

## Task

Idea 30 of `IDEAS_50_26DEC.md`: "the unit-cost arithmetic model makes 50 trivial; fix bit
complexity". Deliver a short theorem, audit the bit-size blow-up, state the rule.

## What I did and in what order

1. Read the plan's scale line (`PLAN_GAP_25DEC.md`, line 3). It defines 50 as a procedure that
   outputs the gap "exactly and deterministically, without testing any candidate $p+2, p+4,
   \dots$ for divisibility or primality, from an analytic quantity, with cost growing like a
   power of $\log p$". **The word "cost" is attached to no machine model.** That is the loophole,
   and it is a different loophole from the one idea 30 describes.
2. Registered `PREDICTION.txt` (sha256 in `REGISTERED.sha256`) before any run, including a
   held-out $p = 999983$ and an expected verdict.
3. Built the construction (`unit.py`) with explicit operation counting and operand-length
   tracking, and measured (`run1.py`, `run2.py`).
4. Fixed the verdict in `VERDICT_BEFORE_HELDOUT.txt` (hashed) and only then ran the held-out
   case (`run3.py`).
5. Checked two contrast facts (`run4.py`) to see whether the analytic side is cheap too.

## The construction

Not Shamir's. Shamir (1979) is **recall only** — `references/` holds just Bourgain–Watt and
Li–Yang — and nothing here depends on his method or its exponent.

Digit extraction. With $k = N+1$, $B = 2^k$: $(1+B)^N = \sum_i \binom{N}{i} B^i$ and
$\binom{N}{i} < 2^N \le B$, so the digits do not overlap and
$\binom{N}{i} = \lfloor (1+B)^N / B^i \rfloor \bmod B$. Cost: $O(\log N)$ squarings for
$(1+B)^N$, $O(\log N)$ for $B^i$, one division, one remainder.

Factorial doubling. $F(2m) = \binom{2m}{m} F(m)^2$, $F(2m+1) = (2m+1) F(2m)$, $F(0)=F(1)=1$.
Depth $O(\log N)$, so $O(\log^2 N)$ operations in total.

Primality. $n$ prime $\iff \gcd(n, \lfloor\sqrt n\rfloor!) = 1$. Composite $n$ has a prime
factor $\le \sqrt n$ dividing the factorial; prime $n$ exceeds every factor of it. Edge cases
check: $n=2,3$ give $\lfloor\sqrt n\rfloor = 1$, $1! = 1$, $\gcd = 1$ (prime); $n=4$ gives
$\gcd(4,2)=2$ (composite); $n=9$ gives $\gcd(9,6)=3$ (composite).

Gap. $g(p) = \min\{g>0 : p+g \text{ prime}\}$ by the above on successive candidates:
$O(G\log^2 p)$ operations for any valid gap bound $G$.

## Measurements

Factorial law (`law.json`), $N = 8 \dots 600$:

| $N$ | exact | ops | bound $60(\log_2 N)^2+200$ | max bits | bits$/N^2$ |
|---|---|---|---|---|---|
| 8 | yes | 51 | 740 | 73 | 1.141 |
| 64 | yes | 138 | 2360 | 4161 | 1.016 |
| 256 | yes | 216 | 4040 | 65793 | 1.004 |
| 600 | yes | 318 | 5310 | 360601 | 1.002 |

0 failures of 13; 0 bound violations; fitted exponent of max bits against $N$ is **1.9775**
(derived 2); bits$/N^2 \in [1.002, 1.141]$. The law is exact, not asymptotic:
$L(N) = kN+1 = N^2+N+1$.

Primality and gaps (`gap.json`): criterion 0 failures for $2 \le n \le 20000$; gap correct for
200 primes above $10^4$ (10007..11927) and 200 below $10^5$ (97001..99367), 0 failures;
$p=10007$ gap 2 in 354 ops with $L = 10101 = 100\cdot101+1$; $p=99991$ gap 12 in 3204 ops with
$L = 100173 = 316\cdot317+1$.

Held out (`heldout.json`), after the verdict was hashed: $p = 999983$, gap **20** (correct),
7460 ops, $L = 1001001$ against the law's $1000^2+1000+1 = 1001001$ — equal to the digit.

Contrasts: $v_q(N!) = \sum_i \lfloor N/q^i\rfloor$, 0 failures ($q<30$, $N \in
\{100,1000,5000\}$) — cheap because the denominators are geometric. $D(Y) \equiv
\lfloor\sqrt Y\rfloor \bmod 2$, 0 failures of 20000 — cheap and prime-free.

## Verdict

Idea 30's claim is **false as stated**. Both routes test the candidate for divisibility or
primality, which the scale line forbids, so the unit-cost model trivialises only the forbidden
route; within the rule, 50 does not become trivial. The rule statement is still worth making,
but to close a *different* hole: the plan attaches no machine model to the word "cost".

The bit audit answers the idea's real question. Operation count $O(\log^2 p)$; operand length
exactly $p^2$ (Wilson) or $p$ (gcd) bits. **Operand length, not operation count, carries the
whole difficulty** — against $p^{1/3}$ it is a factor $p^{5/3}$ resp. $p^{2/3}$ just to write
one operand down.

On the analytic side I found no polylog-operation route to $D(Y)$ or $\pi(Y)$: the identity
families that make unit cost powerful (Legendre/Kummer valuations; Wilson-type per-term
formulas) give geometric denominators or $Y$-many terms, while $D(Y) = \sum_{x\le Y}\lfloor
Y/x\rfloor$ needs every denominator. **Not a proof** — a failed search, recorded as such.

## Clauses

Held: P1, P3, P4, P5, P6, and held-out P7 (to the digit).

Failed: **P2's exponent clause** — fitted exponent 1.5643 against the registered $[1.6,2.4]$.
Its bound clause held at every $N$. The $O(\log^2 N)$ count is derived and not in question; the
measurement at $N \le 600$ is dominated by the odd/even mix and the $O(\log N)$ per-level terms,
so it does not exhibit the exponent and I do not claim it does. This failed against my own
registration, not in a direction that flatters the verdict (a *smaller* exponent would make the
unit-cost route look better, i.e. the loophole wider).

## Owed

- Item 5's negative is a failed search, not a theorem; the two identity families are not an
  exhaustive classification, so a polylog-operation route to an analytic quantity is not excluded.
- Theorem F is stated for the doubling recursion I wrote; I did not look for a construction with
  shorter operands, which is the question that would actually matter if anyone tried to exploit
  the model.

## Files

`unit.py` (construction, op counter, bit tracker), `run1.py`–`run4.py`, `law.json`, `gap.json`,
`heldout.json`, `PREDICTION.txt`, `REGISTERED.sha256`, `VERDICT_BEFORE_HELDOUT.txt`,
`SECTION.md`.
