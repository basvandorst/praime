# h287 — is |F| computable without enumerating F? (section 331)

Registered 17:30 UTC 27 Dec 2026 before any run (`PREDICTION.txt`, hash in `REGISTERED.sha256`),
verdict hashed before the held-out run (`VERDICT_BEFORE_HELDOUT.txt`). Seed **613229**, my own.
Every membership predicate is an integer comparison; no floating point enters any predicate.
`sum_t delta(t)` is evaluated as an exact rational plus a 50-digit harmonic sum (error ~1e-40
against a quantity of size 1e-1..1e1), and is a measured real, not a predicate.

## What was asked and what came out

Section 327 reduced Proposition 3's mismatch term to the single integer |F| and left open whether
|F| can be computed below Theta(ell). **It can not — and not because it is hard in a new way: it is
the degree-2 piece itself, modulo the quadratic floor-sum primitive (H1).**

## 1. The condition, exactly (the directive's conjecture refuted in form)

With `P_2(t) = Y(x0^2 - x0 t + t^2)/x0^3 = N_t/D`, `D = x0^3`, `r_t = N_t mod D`, and
`Q(t) = Y/(x0+t)`:

    P_2(t) - Q(t) = delta(t) = Y t^3 / (x0^3 (x0+t))  >= 0        (BR2's formula, d = 2)
    t in F  <=>  {P_2(t)} < delta(t)  <=>  r_t (x0+t) < Y t^3     (= 327's predicate; P2, 0/310037)

So the sequence whose fractional part is tested is **quadratic** in t and the **threshold** is cubic.
It is *not* of the form `{Y t^3/x0^3} < g(t)`: inverting 318's identity gives
`r_t = Y t^3 (x0+t)^{-1} mod x0^3`, which carries a modular inverse and is not a cubic
equidistribution condition. At the error-1 cut `delta(t) = (t/ell)^3` up to O(t/x0), so
`sum_t delta(t) ~ ell/4`. **This derives Proposition 2's fraction 1/(d+2) = int_0^1 u^(d+1) du
instead of measuring it** — measured mean |F|/ell = 0.2495, 0.2505, 0.2503, held out 0.2507.

## 2. Proposition F1 — the mismatch count *is* the piece

> At the error-1 cut (a fortiori at the 1/M cut) and any degree d with Taylor error at most 1,
> `|F| = sum_{t<ell} floor(P_d(t)) - sum_{t<ell} floor(Y/(x0+t))`.
> Hence given an (H1) oracle for `sum floor(P_d)`, computing |F| and computing the degree-d piece
> are **interreducible in O(1) arithmetic operations**.

*Proof.* BR2: the Taylor error has constant sign and is at most 1, so `floor(P_d) - floor(Q)` is 0
or `(-1)^d` pointwise, and equals `(-1)^d` exactly on F. Sum. □

Verified with **0 failures of 87 pieces** across four Y (310037 points), exact integers.
The second sum is the object the ladder must compute. So |F| is **not a subproblem** of the piece;
given (H1) it is the piece. Answer to "what would computing |F| alone buy": nothing by itself —
it yields the piece only together with (H1), which section 289 shows is class-number equivalent.

## 3. Proposition F2 — free main term, sawtooth remainder

`sum_t delta(t) = (Y/x0^3)[S2 - x0 S1 + x0^2 ell] - Y sum_t 1/(x0+t)` (P9, symbolic difference
**exactly 0**), so the main term is **polylog**. Writing `|F| = sum delta + E`, the unregistered
structural identity

    E = sum_t {Q(t)} - sum_t {P_2(t)}

holds in exact rationals (0 failures of 4 pieces): **E is a difference of two sawtooth sums**, the
project's central object one level down.

| Y | pieces | points | mean &#124;F&#124;/ell | med &#124;E&#124; | max &#124;E&#124; | med &#124;E&#124;/sqrt(ell) | max &#124;E&#124;/sqrt(ell) | min bound/&#124;E&#124; |
|---|---|---|---|---|---|---|---|---|
| 1e8 | 25 | 31810 | 0.2495 (sd 0.0066) | 2.20 | 22.30 | 0.089 | 0.738 | 28.0 |
| 1e10 | 25 | 80113 | 0.2505 (sd 0.0028) | 3.61 | 42.91 | 0.066 | 0.644 | 46.8 |
| random 5475724308 | 25 | 68763 | 0.2503 (sd 0.0029) | 4.22 | 24.23 | 0.085 | 0.463 | 53.4 |
| **held out** 989339201490 | 12 | 129351 | 0.2507 (sd 0.0018) | 10.73 | 42.79 | 0.104 | 0.400 | 77.9 |

Pooled OLS exponent of |E| against ell: **0.4525 +- 0.2384** nominal, bootstrap 95 %
[-0.045, 0.956] — consistent with 1/2 and pinned by nothing, the ell-range spanning one decade.
`max |E| ~ 0.4..0.74 sqrt(ell)`, so **the candidate window for |F| around the free main term is
Theta(sqrt(ell)) wide — section 288's floor reached from the opposite direction.**

## 4. The routes, priced

- **Three-distance / AP structure.** The cubic `Y t^3 mod x0^3` has longest AP prefix **exactly 2**
  (the trivial length) at every one of the 87 pieces, matching 318's finding for the quadratic
  `Y s^2 mod D`. No structure to exploit.
- **van der Corput.** Re-derived, not quoted: the phase `2 pi h P_2(t)` has second derivative
  `2 pi h lambda`, `lambda = 2Y/x0^3 = 2 gamma`, and `gamma^(-1/2)/Y^(1/4) = 1.0000` at all four
  scales, so the Erdos-Turan + VdC(A) discrepancy **floor** is `gamma^(-1/2) ~ Y^(1/4) = ell^(3/4)`
  at `x0 = sqrt(Y)`. Measured bound/|E| **>= 28.0** everywhere (77.9 held out): the analytic
  machinery *bounds* |E| and never *produces* it, and by Theorem SS an approximation is useless —
  |F| must be exact.
- **Hull machinery one level down.** The region between the curves has area ell/4 and the count
  needs the sawtooth difference of item 3: the same problem one level down, self-similar.
- **Barvinok**: non-polyhedral, excluded by 290.

## 5. Verdict

**|F| is not computable in polylog by any route here, and the reason is an equivalence, not a
hardness: it is the degree-2 piece modulo (H1).** The 49/50 case is neither stronger nor weaker
than before — it is **reduced**: |F| is not a second unknown beside Delta, it collapses onto
(H1)/(H2), which section 298 already names. The project's open edge is **Delta together with
(H1)/(H2)**, not three independent objects. I claim no lower bound: an equivalence is not a
Theta(ell) proof.

## 6. Clauses

P1 pass (0 of 87 pieces), P2 pass (0 of 310037 points), P3 pass at all four scales, **P4 FAIL**,
P5 pass (0.4525 in [0.35, 0.80], bar very wide), P6 pass, P8 pass, P7 (held out) pass for P1/P3
and fails for P4 consistently with the main batch.

**P4 failed, and it is my registration fault.** I registered median |E|/sqrt(ell) in [0.15, 4.0]
with falsifier floor 0.08, from the intuition that a square-root-cancelling discrepancy has
constant ~1. The truth is ~0.07-0.10, a factor 12 smaller, and 0.066 at 1e10 fired even the
falsifier. The failure is in the constant, not the exponent: P5's fit is consistent with 1/2. This
is the eighth clause in today's batch to fail for a band registered without a properly derived
scale — in my case I derived the exponent and guessed the constant.

My registered verdict expectation was **right in its conclusion** (no polylog route; equivalence
with the piece) and right that VdC would bound without producing; it was wrong about P4's size.

## Owed

- The exponent of |E| rests on one decade of ell (471..11607) with a bootstrap bar spanning
  [-0.05, 0.96]; it is consistent with 1/2 and establishes nothing sharper.
- `max |E|/sqrt(ell)` *decreases* across the four scales (0.738, 0.644, 0.463, 0.400), so the
  Theta(sqrt(ell)) window is an upper reading of 87 pieces, not a law.
- Mean E is negative at every scale (-3.08, -1.95, -1.89), an unexplained one-sided bias.
- Proposition F1 is an equivalence modulo (H1); it gives no lower bound for either side.

Scripts: `fcount.py` (main and held-out), `fit.py` (exponent), `sym.py` (P9 and the E identity);
data `f_main.json`, `f_heldout.json`.
