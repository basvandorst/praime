# h252 — idea 29 (the bits of D(Y))

Started 12:24 UTC 27 Dec 2026. Registration `PREDICTION.txt` hashed into
`REGISTERED.sha256` before any run; `VERDICT_BEFORE_HELDOUT.txt` hashed before the
held-out 1e8 run.

## Verdict

Idea 29 is **disproved**, and not by its stated killer ("likely every bit costs the
same Y^(1/3)"). Three findings, the second of which settles it.

1. **The premise is false.** The bit-sets are not sparser as k grows: density rises to
   a peak at j = 3 and only then falls, at both measured scales.
2. **The demand law runs the wrong way.** D mod 2^k = sum_{j<k} 2^j (B_j mod 2^{k-j}),
   so bit k-1 needs the dense low-j counts to *high precision* and the sparse high-j
   ones only mod 2. Idea 29's conclusion ("cost is the maximum, not the sum") is
   therefore unavailable.
3. **The tower stalls one rung past what we have.** Rung 1 is section 136's object at
   Y^(1/3); rung 2 needs B_1 mod 4, which section 102 of the log prices near x^(1/2).

## What was run

- `ident.py` — exact-integer checks to 2e6: d(n) by the symmetric sieve
  (cnt[n] = #{a <= sqrt n : a|n}, d = 2*cnt - [square]), cross-checked against trial
  division on 400 random n (0 failures). P1, P2, P3, P6 and the demand law.
- `p2fix.py` — P2 re-run after my transcription slip (below), and the A_1 split.
- `bits.py K` — segmented to 10^K, segment 1e7, int32, ~120 MB resident, 1.3 s at
  1e7 and 13.7 s at 1e8. Counts |A_j| for j < 12 and |{v_2(d) = v}| for v < 10.

Memory budget as registered: one int32 segment plus two int32 scratch arrays of the
same length; no sieve of the whole range is ever held.

## My own error, and how it surfaced

The first P2 implementation coded the square clause as d(n) = 3 mod 4. It failed on
exactly 1414 points — and 1414 = isqrt(2e6), i.e. every square and nothing else, which
is what identified the fault as mine rather than section 136's. With d(n) = 1 mod 4
(section 136's actual text) there are 0 failures. The residue 3 belongs to the
neighbouring statement about A_1, which is where I had read it from.

## Numbers

Densities |A_j|/Y:

| j | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| 1e7 | 3.162e-4 | 0.12177 | 0.34864 | 0.41921 | 0.28736 | 0.12432 | 0.03292 | 0.00439 |
| 1e8 | 1.000e-4 | 0.10358 | 0.31682 | 0.41051 | 0.30592 | 0.14699 | 0.04595 | 0.00852 |

- Tower exact at every checkpoint; D(1e8) = 1857511568 agrees with the independent
  hyperbola formula 2*sum_{x<=1e4} floor(1e8/x) - 1e8.
- A_1 = {v_2(d)=1} + {squares with d = 3 mod 4}: 1217713 - 1216121 = 1592 vs 3162
  squares; 10357938 - 10352891 = 5047 vs 10000.
- A_j contains all of {v_2(d) = j} for every j at both scales.
- P6 exactly: 2403, 18442, 147058, 276863 at 1e4, 1e5, 1e6, 2e6.
- A_1 density ratio 1e7/1e8 = 1.176 against the log-ratio 8/7 = 1.143.

## Clauses

Held: P1, P2 (after the fix), P3, P5, P6, demand law, P7(b,c,d).
Failed: P4 at j = 1, 2, 5 (the j = 1 interval was derived at 1e8 and registered for
1e7 — my slip); P7(a), 0.10358 against [0.085, 0.100], because I truncated the m-sum
near m = 5 when deriving the bound and the tail to m ~ 1e4 adds about 0.006.

P5 — the clause carrying the verdict — is idea 29's own premise, and it failed as
predicted.

## Owed

No cost exponent is measured: no algorithm is exhibited for any B_j, so every c_k
statement is an inference from structure plus section 102's recorded exponents, as
pre-registered. The x^(1/2) for pi mod 4 is this log's figure, not re-derived here.

## Out of scope

Sections 295, 297, 298 (ideas 28, 30, 31) were already in the log when I appended;
I inserted 296 in place before 297 and touched nothing else.
