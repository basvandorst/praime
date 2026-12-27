# h277 — the three non-enumerative routes to Δ (section 321)

Task: price the routes section 318 left unpriced — Gauss-sum completion, CHG lattice
methods, and the ε-accurate theta engine with exact correction. Object from §§316/318,
not rederived. Seed `random.Random(77731)`, deliberately not §§314/316/318's convention.
Registered before any run (`PREDICTION.txt`, hash in `REGISTERED.sha256`); verdict hashed
before the held-out run (`VERDICT_BEFORE_HELDOUT.txt`).

## Verdict

All three fail: **no exact Δ below Θ(|S|), and no lower bound.** Route 1's margin is far
thinner than I registered, and my registered reason for it was wrong.

## Route 1 — Fourier / Gauss-sum completion

Exact identity, validated by full inversion on toy moduli (**0 failures of 4**,
`fourier.py::toy_test`): with f = 1_[D−W,D−1] − 1_[0,W],

    Δ = Σ_{|h|<D/2} c_h T(h),  T(h) = Σ_{t<ℓ} e(h r_t/D),
    D·c_h = 2i·Sw(h) − 1,  Sw(h) = sin(πhW/D)·sin(πh(W+1)/D)/sin(πh/D),  c_0 = −1/D.

The h = 0 term is exactly −ℓ/D, reproducing §318 item 6's window asymmetry.

H\* = the **stable** threshold (least H with |Δ_H′ − Δ| < 1/2 for every H′ ≤ H_cap =
40000) — stable, not first-crossing, because a first-crossing statistic rewards luck
(the error that broke h262's P2 and h267's P3(b) today).

| scale | n | median H\*/ℓ | median H\*/(ℓ ln D) | median H\*/\|S\| |
|---|---|---|---|---|
| 1e8 | 13 | 0.76 | 0.034 | — |
| 1e9 | 14 | 1.26 | 0.050 | — |
| random Y = 200926651 | 14 | 0.65 | 0.029 | — |
| pooled | 41 | **0.886** | **0.0368** | **13.25** |
| held out, Y = 17173481041 | 14 | **1.380** | **0.0507** | **19.00** |

**H\* = Θ(ℓ), not ℓ log D.** Pooled OLS slope of log H\* on log ℓ: **1.2667 ± 0.3013**
(1.0 within one SE; within-scale fits scatter 0.40–2.01, so the exponent is consistent
with linear but not pinned).

**Mechanism (unregistered, found during the run).** H\* is set by the closest approach
d_min of r_t to a window edge, not by ℓ: corr(log H\*, log D/(π d_min)) = **0.9106**
(held out **0.9501**) against **0.5584** for log ℓ, with median H\*/(D/(π d_min)) =
0.3936. Since d_min ≈ 0.149·D/ℓ, this is *why* H\* is linear in ℓ. The ln D factor I
registered is spurious: the per-point Gibbs errors **cancel** across t rather than
adding.

**Exact failure mode (unregistered, and the better finding).** When x₀ | Y, r_0 = 0
exactly, which sits at the wrap where f jumps by 2; the truncated series converges to
the jump's midpoint, so |Δ_H − Δ| → 1 and **no finite frequency count returns Δ
exactly**. Measured 0.9864, 0.9939, 0.9979 at H = 10³, 10⁴, 4·10⁴ (Y = 10⁸, x₀ = 3200,
x₀ | Y). Census: **0 edge hits in 720 pieces** at random Y — the adversarial
divisor-aligned cut point of §§286/312/317, reached a third way. Repairing it requires
the boundary points *located*, which is §288's problem.

**Cost.** Generously (O(1) exact per frequency) Route 1 *ties* enumeration at Θ(ℓ);
honestly, T(h) is an incomplete quadratic Gauss sum costing ℓ exactly or polylog
ε-accurately, so the total is ℓ·polylog or ℓ². Either way ≥ ℓ ≫ |S| = Θ(√ℓ).

## Route 2 — Coppersmith / Howgrave-Graham

- **Range is not the obstruction** (P6): median ℓ/√D = 2.383·10⁻⁴, max 7.275·10⁻⁴.
- **Targets are** (P7): the window holds W+1 residues, (W+1)/ℓ median 4.24·10⁷,
  min 1.89·10⁶; held out min 8.82·10⁷. A root-finder answers one target.
- **Roots per target are not O(1)** (P8 failed, harsher than registered): exact
  enumeration over all t mod D gives max multiplicity **480, 1000, 572** at
  x₀ = 60, 100, 143, with only 3.2 %, 7.8 %, 21.3 % of residues hit at all — t ↦ r_t
  mod x₀³ is massively non-injective, and 1000 = √D at x₀ = 100.
- **The two-variable form is rank 1** (P9): Y(x₀²−x₀t+t²) − v·x₀³ has Hessian
  [[2Y,0],[0,0]], **det identically 0** — no v² term. The same degeneracy that killed
  ideas 9 and 10 (§§278, 279), from a third side.

## Route 3 — ε-accurate engine with exact correction

P10 holds: the boundary-correction set is **empty in 24/24 pieces** at ε = 2⁻²⁰ (max
count 0). With P5 — Σ|c_h| over |h| ≤ H\* has median **1.92**, max 4.25 (held out 2.02),
so **ε < 0.118 suffices** — the unifying statement is **accuracy is free and the count
is everything**. This sharpens §286, whose load-bearing distinction was ε-accurate vs
exact: inexactness per se was never the binding constraint; the harmonic count is, and
§317 fixed the right reading of that law as linear.

## Clauses

**Failed: P1 (one piece), P3, P4, P8.**
- **P1** partially: the x₀ | Y piece never converges (final error 0.998 ≥ 1/2). All
  other pieces converge; the mechanism is above and is a better result than the clause.
- **P3** outright: median H\*/(ℓ ln D) = 0.0368 against the registered band [0.3, 4.0] —
  a factor ≈ 25 ≈ ln D out, because the registered ln D does not exist.
- **P4**, the headline clause, outright: median H\*/ℓ = **0.886** against registered ≥ 10,
  and H\*/ℓ ≥ 1 for **0.488** of pieces against registered ≥ 0.90. Fourier completion
  needs about as many frequencies as the piece has points, not more.
- **P8** outright and in the harsher direction (above).

**Held:** P2 (weakly, see above), P5, P6, P7, P9, P10. Held out: all six registered
clauses hold (H\*/ℓ = 1.3798 in [0.4,2.0]; H\*/(ℓ ln D) = 0.0507 < 0.1, so P3's failure
reproduces; corr = 0.9501 > 0.7; Σ|c_h| = 2.0174 < 5; (W+1)/ℓ = 8.818·10⁷ ≥ 10⁴;
0 edge hits).

**Arithmetic exactness.** Every Δ, count, residue and divisibility test is in exact
integers; the modular reduction h·r_t mod D is exact int64 at every piece measured
(`exact_int` true throughout). The partial sums are float64 with accumulated rounding
error ≤ ≈ 3·10⁻⁸, four orders below the 1/2 threshold they are compared against.

**Process note.** `python3 -I` strips the script's directory from `sys.path`, so local
imports fail; the scripts insert it explicitly. Worth knowing for the next fork.

**Owed.** H\* was measured over ℓ ∈ [12,120] only (cost is H_cap·ℓ per piece); the
largest band pieces (ℓ ≈ Y^(1/3)) are extrapolated, not measured. The d_min law is an
empirical correlation with a Gibbs derivation, not a theorem with an error term. And
the three routes priced here still do not exhaust non-enumerative methods.
