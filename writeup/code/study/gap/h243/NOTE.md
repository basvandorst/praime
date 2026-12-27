# h243 — idea 18 (Hiary's theta algorithm as the engine)

Started 11:37 UTC 27 Dec 2026. Verdict: **disproved** as a route to 49/50.

## Registration

`PREDICTION.txt` (sha256 in `REGISTERED.sha256`) written before any run; seven clauses
C1–C7 plus a verdict registered in advance. `VERDICT_BEFORE_HELDOUT.txt` (hash appended)
written before the held-out run, fixing κ = 0.0761 for C6.

## Files

- `mine.py` — piece construction (exact integers), harmonic curve, M_exact search,
  ε-injection test. Modes `main`, `eps`, `heldout`.
- `an.py` — regressions and clause evaluation.
- `main.json` (90 pieces), `eps.json` (6), `heldout.json` (12).

## What the measurement is

Everything rests on one exact identity, checked in rationals:
S = Σ(P(t) − 1/2) − Ψ with Ψ = Σψ(P(t)) = (Σ N_t mod D)/D − ℓ/2.
So exact recovery ⟺ |Ψ_M − Ψ| < 1/2, and the test never touches the large smooth part
(which would otherwise demand 1e-10 relative accuracy at 1e9). P(t) = N_t/D with
N_t = Y(x0² − x0 t + t²), D = x0³ — integers, so floors are integer division.

## Results

1. **Precision is free.** ε_break·H_M/π = 0.545, 0.891, 0.358, 0.626, 0.486, 0.584
   (registered 0.1–1.0). ε ≈ π/(4 ln M); log(1/ε) = O(log log ℓ). The ε side of the
   stated killer fails completely.
2. **Harmonics are linear.** log M_stable = 0.981 log ℓ − 1.35, M ≈ ℓ/5; median M/ℓ =
   0.208/0.195/0.194. M/√ℓ rises 2.87× across ℓ-terciles. Held out at Y = 1e13
   (ℓ = 2414–3406): median M = 550 vs 519 predicted, median M/ℓ = 0.2102.
3. **Exact divisors are fatal for every M.** x0 | Y ⟹ P(0) ∈ Z, where ψ = −1/2 but the
   series gives 0; deficit exactly 1/2 per integer point, measured err → 0.988 at
   (1e8, 4000) with n_int = 2. → idea 20, not idea 18.
4. **Architecture.** min_M[Mw + ℓ/M] = 2√(wℓ): exponent 1/2 for any polylog w, and even
   for w shrinking like 1/log³ℓ. Prop 3 already charges 1 per harmonic. So idea 18 moves
   neither exponent nor constant.

## Failed clauses (4 of 7)

- C1 (r ≥ 0.90): **failed**, r = 0.854.
- C1 (κ ∈ [0.3,1.0]): **failed**, κ = 0.076 — my pointwise-bound reasoning ignored
  cancellation among the tail harmonics across t.
- C2 (median M/ℓ ∈ [0.5,5]): **failed**, 0.19–0.21 — against my verdict's direction.
- C9/C3/C4/C5/C6/C7: held (C3 rise 2.87; C4 max/median 12.0/17.7/66.0; C5 above;
  C6 ratio 0.944; C7 closed form).

Two of the three failures make idea 18 look *better* than I predicted; the verdict rests
on item 4, which is a derivation and was registered as the clause that would have to fail
for the idea to be alive.

## Owed

The constant 1/5 in M ≈ ℓ/5 is measured at four scales, not derived. The joint fit
(0.373 log ℓ + 0.609 log(1/min‖P‖), R² = 0.771) says the governing quantity is the
continued fraction of the linear coefficient Y/x0², which is not worked out here.

## Recall warning

Hiary (2011) is cited from memory; `references/` has only Bourgain–Watt and Li–Yang.
No conclusion depends on its cost exponent — only on per-harmonic cost ≥ 1 unit.
