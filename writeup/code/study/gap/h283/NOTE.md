# h283 — the error-1 cut and Theorem BR's scope (section 326, objection O10(b))

Registered 27 Dec 2026 before any run (`PREDICTION.txt`, hash in `REGISTERED.sha256`); verdict hashed
before the held-out run (`VERDICT_BEFORE_HELDOUT.txt`). Seed 827341, my own. Exact integers throughout:
every membership test is an integer comparison, no floating point anywhere in `sets.py` or `adv.py`.

## Result

O10(b) is **upheld in its mathematics and refuted in its premise**, and the gap closes by an argument
simpler than the one it proposed. The mismatch correction needs no remainder bound at all, because it is
one-sided: the correction is exactly `(-1)^d |F|`, a single integer, at **every** cut and **every**
degree. The withdrawal of the information-theoretic reading is therefore **wider** than sections 316 and
323 claimed, not narrower — which runs against the project's own floor justification.

## The three set sizes, exact (`sets.py`, `sets.json`)

25 pieces tiled upward from `x0 = isqrt(Y)`, pieces with `l >= 20` pooled.

| Y | cut | pieces | sum l | \|F\|/l | \|S\| | \|F\| | \|F \ S\| | jumps |
|---|---|---|---|---|---|---|---|---|
| 1e8 | error-1 | 25 | 31884 | 0.2497 | 846 | 7961 | 7662 | [0,1] |
| 1e8 | error-1/M | 25 | 9082 | 0.0057 | 485 | 52 | **0** | [0,1] |
| 1e10 | error-1 | 25 | 80154 | 0.2506 | 1459 | 20083 | 19492 | [0,1] |
| 1e10 | error-1/M | 25 | 20508 | 0.0044 | 806 | 91 | **0** | [0,1] |
| random 5249780054 | error-1 | 25 | 68087 | 0.2512 | 1305 | 17105 | 16575 | [0,1] |
| random 5249780054 | error-1/M | 25 | 17800 | 0.0047 | 652 | 83 | **0** | [0,1] |
| held out 954157822147 | error-1 | 20 | 225759 | 0.2504 | 2046 | 56538 | 55694 | [0,1] |
| held out 954157822147 | error-1/M | 20 | 48581 | 0.0025 | 971 | 122 | **0** | [0,1] |

So O10(b) is right that the sets differ at the error-1 cut — `|F \ S|` is 96 % of `|F|` there — and right
that they coincide in order at the `1/M` cut, where in fact `F` is a **subset** of `S_-`: `|F \ S| = 0` in
**95 of 95 pieces**. `|F|/|S|` at the `1/M` cut is 0.107, 0.113, 0.127, held out 0.1256 (P6's predicted
1/8). The error-1 fraction reproduces Proposition 2's `1/(d+2) = 1/4` to three decimals at four scales.

## Proposition BR2 (the mismatch term is an exact signed count, at both cuts)

Let `Q(t) = Y/(x0+t)` and let `P_d` be its degree-`d` Taylor polynomial at `t = 0`. Then

    P_d(t) - Q(t) = (-1)^d * Y t^(d+1) / (x0^(d+1) (x0+t)) ,

exact, from `(x0^2 - x0 t + t^2)(x0 + t) = x0^3 + t^3` and its degree-`d` analogue. Write
`eps(t) = |P_d(t) - Q(t)|`. If `max_t eps(t) <= 1` — true at the error-1 cut by definition and a fortiori
at the error-`1/M` cut — then for every `t`

    floor P_d(t) - floor Q(t) = (-1)^d * 1{t in F},     F = {t : eps(t) > frac part of Q on that side},

so the difference takes only the two values `0` and `(-1)^d`, and the **total** mismatch correction is

    sum_{t<l} ( floor Q(t) - floor P_d(t) )  =  (-1)^(d+1) |F| ,

a single integer with **no remainder term**. *Proof.* `|P - Q| <= 1` forces `|floor P - floor Q| <= 1`, and
the sign of `P - Q` is constant in `t`, so only one of `+1`, `-1` occurs. □

The remainder-class count the brief asked me to price is therefore **1**, not merely `O(1)`: no split by
integer part is needed, because the per-point values are already in `{0, (-1)^d}`.

Verified (`sets.py`, 0 failures in 227k points at d = 2 over four Y, both cuts: every jump in `[0,1]`) and
the predicate `F = {t : r_t (x0+t) < Y t^3}` agrees with the floor test at every point — asserted inside
the loop, so any single disagreement would have aborted the run. At the **error-`1/M`** cut separately,
`eps(t) < 1/M` gives `F` a subset of `S_-` outright, so BR applies verbatim with no extension.

## Adversarial checks, unregistered (`adv.py`, `adv.json`)

A run with no failures deserves suspicion, so two checks that could have broken it:

- **The divisor-aligned cut point**, the piece that defeated the harmonic route (286, 312, 317) and the
  Gauss-sum route (321): at `x0 = 100000` and `125000`, both dividing `Y = 10^10`, the jumps are still
  `[0,1]` with `neg = 0` (548 and 737 mismatches), identical in structure to the non-dividing
  `x0 = 99991`. One-sidedness is **not** disturbed by the adversarial piece.
- **Higher degrees**: the sign alternates as `(-1)^d` exactly as the remainder formula predicts —
  d = 2 `[0,1]`, d = 3 `[-1,0]`, d = 4 `[0,1]`, d = 5 `[-1,0]`, d = 6 `[0,1]`, with tail censuses of 1646,
  1938 and 2099 mismatches at d = 4, 5, 6 so the claim is not vacuous. (A head census at d = 5 found
  none: mismatches concentrate where `eps -> 1`, at the end of the piece. Reported because the first
  run looked like a zero.)

## Which cut the table was computed for (`table.py`, `table.json`)

O10(b) says the error-1 cut "is the cut Proposition 3's own table was computed for". **It is not**, by the
paper's own text and by the arithmetic:

- Proposition 2: the error-1 cut carries `Theta(l)` mismatches, which "forces the per-piece cost exponent
  to 1 on its own", and "**every cost computed in sections 261–270 was computed for pieces that do not
  reproduce the floor**"; its last sentence introduces the error-`1/M` cut, which "makes the two
  correction sets the same order".
- Proposition 3 charges `Theta(l/M)` mismatches — only true at the `1/M` cut.
- Arithmetic: with `l = (x0^(d+2)/(M Y))^(1/(d+1))` and `M = l^C`, so `l = (x0^(d+2)/Y)^(1/(d+1+C))`, a
  top-dominated total of `X * l^(C-1)` at `X = Y^(1/2)` gives exponent `1/2 + d(C-1)/(2(d+1+C))`, which at
  `C = 1/2` is `(d+3)/(2(2d+3))` — **symbolic difference 0**, and all eight entries
  `2/5, 5/14, 1/3, 7/22, 4/13, 3/10, 5/17, 11/38` reproduce identically. The error-1 cut instead gives
  `(X/l) * l = X = Y^(1/2)` for every `d`, which is Proposition 3's own *decisive row* `T(d,1)`, not its
  table.

**Limit, unregistered:** my exponent and Proposition 3's `T(d,C) = (2-C+Cd)/(2(d+2-C))` differ by
`-d(2C-1)(C-1)/(2(d^2+3d+2+C-C^2))`, which vanishes at `C = 1/2` and `C = 1` but not between. The two
values the paper uses are exactly the two where they agree, so the identification of the cut stands, but
this is **not** a full re-derivation of Proposition 3's formula for general `C`.

## What the table's floor is, and whether any entry changes

**(ii) enumeration-only — for both `Theta(l/M)` terms, at the cut the table uses.** The information-
theoretic reading goes for the near-integer term (Theorem BR) and for the mismatch term (Proposition BR2),
and for the latter at the error-1 cut as well. **No entry of the table changes**: the floor `C >= 1/2`
survives as the cost of *enumerating* the exceptional points, and at the error-1 cut Proposition 2 forces
per-piece exponent 1 independently, which is stronger than 1/2. What remains is the exact-primitive
question (H1)/(H2) of section 298 and the two integers `Delta` and `|F|`, neither of which is known to be
computable below `Theta` of its set, and neither of which is bounded from below.

## Clauses

**All eight held; zero failures.** P5 and P6 are the two I registered as the ones I expected to **fail**,
and both held (P5 = 0.2497, 0.2506, 0.2512, held out 0.2504, band [0.234, 0.266]; P6 = 0.107, 0.113,
0.127, held out 0.1256, band [0.08, 0.20]) — **that expectation was wrong**, and it is the only thing in
this run that went against my registration. P8 held out at `Y = 954157822147`, a scale absent from the
main batch, with 0 failures of P2 and P4.

**Owed.** Proposition BR2 says the mismatch *total* is one integer; it says nothing about the cost of
computing `|F|`, which is the same open question as `Delta` (sections 318, 321) one term over. The
`C`-general discrepancy above is unresolved. And the whole analysis is for the degree-`d` Taylor piece of
the project's own architecture, so it inherits section 286 Proposition 3's model.
