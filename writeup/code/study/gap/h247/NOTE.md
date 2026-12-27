# h247 — idea 22 (two-dimensional theta sums)

Started 12:03 UTC 27 Dec 2026. Verdict: **disproved at its premise**, before its own
stated killer can apply.

## Registration

`PREDICTION.txt` (C1–C7 + verdict) hashed into `REGISTERED.sha256` before any run,
symbolic or numerical. `VERDICT_BEFORE_HELDOUT.txt` hashed before the Y = 1e13 run.

## Files

- `form.py` — the symbolic premise check (step 1). No measurement.
- `mine.py` — piece construction identical to h243, joint (m,t) sums. Modes `main`
  (15 pieces, round x0), `ctrl` (10 pieces, random odd x0), `heldout` (3 at Y = 1e13).
- `an.py` — aggregation, fits, clause evaluation.
- `main.json`, `ctrl.json`, `heldout.json`.

## 1. The premise is false (step 1, symbolic)

φ(m,t) = m(αt² + βt + γ) has **total degree 3**, monomials (m t², m t, m). sympy:

- Hessian in (m,t) = [[0, 2αt+β], [2αt+β, 2αm]], det = **−(2αt+β)²** exactly;
- d(det)/dt = −4α(2αt+β) ≠ 0, so the Hessian is **not constant**;
- best binary-quadratic-form fit: a = 0, b = β, c = 0, residual **αm t² + γm**.

A theta sum requires a constant Hessian, i.e. a quadratic form. There is none, so
Siegel renormalisation has no object and the idea's stated killer (continuous spectrum
of indefinite forms) never gets to apply.

**The sharper form of this.** The quadratic part that *does* exist is exactly β·m·t —
indefinite, det = −β²/4 — and it is the **free** part: Σ_{m≤M}Σ_{t<ℓ} e(βmt) factorises
into geometric series and is O(1) to evaluate. Every bit of the cost sits in the cubic
remainder αm t². So idea 22's anticipated indefinite binary form is present and is
precisely the part that costs nothing.

## 2. Granting it is granting the conclusion (C6; C2 verified)

φ is **linear in m**, so Σ_{m≤M} m^(-1)e(mP(t)) is the truncated sawtooth at P(t), and
T_M is the object Ψ_M itself. Verified numerically by summing in the opposite order
(t-outer vs m-outer): max discrepancy **4.26e-13** over 28 pieces. Hence a "2-d theta
algorithm" for this object *is* an exact quadratic floor-sum algorithm, which by
section 285 yields h(−q) at a prime full period. Idea 22's hypothesis is equivalent to
polylog class numbers.

## 3. Pricing does NOT kill it — my brief was wrong (C5)

Granting a polylog 2-d algorithm, take M = M_stable ≈ ℓ/5 (section 286 item 2); then the
near-divisor correction count is n_exc ≈ 2ℓ/M ≈ 10 = O(1) (section 288), and the piece
costs polylog. The two √ℓ floors of sections 286 and 288 both arise from *paying per
harmonic*; a method that removes M escapes both. So the premise is the only barrier, and
the brief's expectation that pricing would still bind is recorded here as refuted.

## 4. What runs FOR the idea: the m-wise triangle inequality loses a power

| | exponent in ℓ | R² |
|---|---|---|
| bound_M = Σ_m \|inner_m\|/(πm) | 0.619 (main) / 0.542 (ctrl) | 0.88 / 0.87 |
| \|Ψ_M\| | 0.056 / −0.009 | **0.003 / 0.000** |
| R = \|Ψ_M\|/bound_M | −0.563 / −0.551 | 0.30 / 0.19 |

bound_M ≈ 0.21–0.26·√ℓ·ln M (good fit); |Ψ_M| shows no measurable growth over
ℓ = 235…29472, sitting in roughly 5–30. So R falls with scale — medians 0.373, 0.209,
0.126 at Y = 1e8/1e10/1e12 (round x0) and 0.128, 0.032 at 1e10/1e12 (random x0). The
instinct behind idea 22 is therefore right: treating harmonics separately throws away
about a power of ℓ^(1/2). Only its mechanism is wrong.

Inner sums are Gauss-sized: median |inner_m|/√ℓ = 0.882, 0.911, 0.905 (main), 0.869,
0.872 (ctrl), 0.866–0.894 (held out).

## 5. Generic control

Round x0 are commensurate with Y = 10^k and carry median 2–4 exact-integer points
(ψ = −1/2 where the series gives 0, section 286 item 3). Random odd x0: **n_int = 0 in
10 of 10**, and *more* joint cancellation. The round-x0 figures are the conservative ones.

## 6. Held out (C7), run after the verdict was hashed

Y = 1e13, ℓ = 11696/21524/29472: R = 0.3035, 0.0067, 0.0692 (≤ 0.6 ✓); median
|inner_m|/√ℓ = 0.866, 0.887, 0.894 (in [0.5,2.0] ✓).

## Clauses

C1 confirmed symbolically. C2 held (4.26e-13 < 1e-12). C3's interval held (0 of 15
pieces above 0.6; R·lnM medians 1.538, 1.122, 1.004, 0.698, 0.235 all in [0.2,3.0]) —
**but the model behind it is refuted**: I registered R ~ 1/ln M, a logarithmic loss, and
the decomposition above shows the loss is a power. The interval was too wide to
discriminate, which is a defect of my registration, not a success of it. C4, C5, C6, C7
held. No clause failed outright.

## Owed

- |Ψ_M| = O(1) is **not** established: R² = 0.00 with scatter 5–30. Only "far below
  √ℓ·ln M" is supported.
- The R exponent −0.55 is indicative only (R² 0.19–0.30).
- Whether a method could exploit the power lost in m without solving the floor sum
  outright is not answered here; §2 says any *complete* such method is the primitive.

## Recall warning

Siegel, Hiary, Marklof, Cellarosi, Shale–Weil and "theta renormalisation" are cited from
memory; `references/` holds only Bourgain–Watt and Li–Yang. Nothing above depends on a
recalled cost exponent: items 1–3 are symbolic or arithmetic, item 4 is measured.
