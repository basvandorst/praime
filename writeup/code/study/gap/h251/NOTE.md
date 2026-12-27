# h251 — idea 27: do counting oracles factor?

27 Dec 2026, 12:12–12:45 UTC. Verdict: **no**, in the multiplicative query model,
and the factoring barrier for point 50 is therefore withdrawn rather than weakened.
Section written as `## 294.` of `notes/GAP_25DEC.md`.

## What was asked

Idea 27: if a $D$-oracle gave factoring in polylog, point 50 for the divisor count
would be at least as hard as factoring — a recognised barrier. The easy direction
is weak ($d(pY)/d(Y)$ reveals the exponent of a *guessed* prime). Find a smarter
use, or settle it; and ask the same of a $\pi$-oracle.

## The chain, in the order it was worked

1. **Model.** $D(N)-D(N-1)=d(N)$, so a $D$-oracle is a $d$-oracle. Algorithm:
   $(\log Y)^{O(1)}$ time, queries and query lengths likewise. Target: one
   nontrivial factor.
2. **Proposition A** (one line): an unconditional negative answer implies
   factoring $\notin$ P, since the oracle may be ignored. And there is nothing to
   hide — $Y$ is the input and $d$ is a fixed function — so the usual adversary
   argument has no free variable. Restricted-model collapse is what is provable.
3. **Theorem D** (multiplicativity): $d(Ys)$ is determined by $\{e_p(Y):p\in P(s)\}$
   and $d(Y)$. $d$ sees the exponent multiset, never which primes.
4. **Corollary**: on the semiprime promise, every coprime query returns $4d(s)$ —
   zero bits. 40 semiprimes, 25 multipliers, **one** answer vector.
5. **Theorem E**: the smarter use exists — $d(Ys)/(d(Y)d(s)) = (3/4)^j$ is a
   group test returning $|P(s)\cap P(Y)|$ exactly — and it buys nothing, because
   the multiplier costs one bit-block per prime it names. Implemented; 11/14/17
   queries, 1.30–1.54× trial division's bit cost.
6. **C4 refuted** the brief's information-counting plan: per-query content is
   $O(\log n/\log\log n)$ bits, the same order as the target, not $O(\log\log n)$.
7. **Control**: $\varphi$, $\sigma$ factor semiprimes in one step (400/400). The
   line is *sizes vs exponents*.
8. **$\pi$-oracle**: no mechanism to price at all; $\pi(x)$ never mentions $Y$.

## Numbers that carry the verdict

| claim | measurement |
|---|---|
| collapse identity (Thm D) | 0 failures / 2500, non-squarefree included |
| group-test identity (Thm E) | 0 / 2500, $j \in \{0,\dots,4\}$ (966/900/419/164/51) |
| semiprime information | 40 semiprimes → **1** answer vector $= (4d(s))_s$ |
| queries to find a factor | 11, 14, 17 for $\pi(B) = 1229, 9592, 78498$ |
| query bits | 28 256; 285 896; 2 877 952 → 23.0, 29.8, 36.7 per prime |
| vs trial division (bit-ops) | **1.47, 1.30, 1.54** — flat over two decades |
| bits per prime in a multiplier | 11.76, 14.74, 16.90 |
| $\log_2 d/\log_2\log_2 n$ | 1.76 → **2.21** at $n = 7.4\cdot10^{12}$, rising |
| $\varphi$/$\sigma$ control | 0 failures / 400 |
| held out at $10^{15}$ | C1 0/1200; C3 one vector; $Y\in[1.0029,1.0222]\cdot10^{15}$ |

## Consequence

Point 50 keeps **Proposition 7** (class numbers, §§265/285) as its only
established hardness link, with Propositions 1 and 3 carrying the rest. The
factoring barrier is not available and never should be cited. §285's link is to
class numbers, *not* factoring; item 6 of the section shows how far apart two
arithmetic functions can sit on exactly this question.

## Owed

Theorem D is proved for queries at $Y\cdot s$. Queries at $Y\cdot s \pm k$ are
argued (they return values independent of $Y$'s factorisation unless built from
it) but not characterised. Proposition A caps what any such extension could say.

## Files

`PREDICTION.txt`, `REGISTERED.sha256` (two hashes: registration, then verdict),
`VERDICT_BEFORE_HELDOUT.txt`, `mine.py` + `main.json` (C1–C7), `search.py` +
`search.json` (Theorem E), `heldout.py` + `heldout.json` (C8).
