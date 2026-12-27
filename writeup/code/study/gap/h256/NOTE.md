# h256 — idea 32: thin-strip enumeration with Lenstra's test

Registered 12:38:41 UTC 27 Dec (`PREDICTION.txt`, sha256 in `REGISTERED.sha256`); verdict
written and hashed at ~13:05 UTC **before** the held-out `Y = 1e13` run
(`VERDICT_BEFORE_HELDOUT.txt`, second line of `REGISTERED.sha256`).

## Verdict

**Disproved.** The architecture and the output size are fine; the geometric emptiness test is
not, and it is worse than the idea's own killer claims — `Y^(1/2)/sqrt(h)` nodes, not
`Y^(1/3)`.

## 1. The algebra (done first, sympy, before any run)

```
sagitta over range L   = L^2 Y / (4 x^3)        (= L^2 |f''| / 8, f = Y/x)
strip vertical extent  = h / x
crossing                L* = 2 x sqrt(h/Y)
L* / Farey cell        = 2 sqrt(h/x)            (cell = sqrt(x^3/Y))
L*(sqrt Y)             = 2 sqrt h
node count             = int_z^A dx/L* = sqrt(Y) ln Y / (12 sqrt h)
```

So the certifiable range is **below** one Farey cell by `2 sqrt(h/x)` — the idea asserts the
crossing is at the cell. On the band `x >= Y^(1/3) >> h`, so the factor is small: 0.034 at the
top of the band at `1e13`.

## 2. Measurements (exact integers; `strip.py`, `ctrl.py`)

The strip predicate is exact: `x` carries a point iff `x - (Y mod x) <= h`.

Reach (binary search on the exact-rational sagitta) against `L*`: 0.86–1.00 at all 14
`(Y,h,x)` points. `L*/cell` against `2 sqrt(h/x)`: equal to 4–5 decimals everywhere.

Trapezoid tree, `h = ceil(ln^2 Y)`: 940, 9557, 90949, **277344** at 1e8/1e10/1e12/**1e13**
against predicted 833, 8327, 83305, 263379 (ratios 1.129, 1.148, 1.092, **1.053**). Local
exponents 0.5036, 0.4892, 0.4842; pooled 0.4940. At fixed `h = 100`: 1810, 20585, 217387,
pooled exponent 0.5199 — so the power is not an artefact of `h` growing.

Perfect-oracle tree (exact emptiness by range query on the pre-computed shell):
`nodes / (#S log2(A-z))` = 0.511, 0.636, 0.729, 0.788 at `h = ln^2 Y`, and 0.746, 0.905,
1.011 at fixed `h` — bounded, i.e. `O(#S log)`, against the trapezoid tree's factor 120 over
the same four decades.

Shell size `#S` against `h ln(A/z)`: 0.870, 0.928, 0.921, 0.988 (`h_gap`) and 0.968, 0.968,
0.925, 1.037 (`h_nd`). At `h ~ ln^2 Y` this is `O(log^3 Y)` — polylog, far below `Y^(1/3)`.

Degenerate stretch, `L* < 1` (no certificate at all): `x_deg = sqrt(Y)/(2 sqrt h)` =
271, 2170, 18089, 52793 against `z` = 464, 2154, 10000, 21544 — absent at 1e8, entering at
1e10 (the crossover is `ln^2 Y = Y^(1/3)/4`, i.e. `Y ~ 1e10`), 0.8–1.0 % of the band beyond.

Convex difference: `#strip = #{xy >= Y+1} - #{xy >= Y+h+1}` over a box, **0 failures of 60**
boxes at `Y = 1e6, 1e8`.

## 3. Why Lenstra does not apply

`{xy <= N}` is non-convex in the positive quadrant — `(1,N)`, `(N,1)` are in it, the midpoint
`((N+1)/2, (N+1)/2)` has product `(N+1)^2/4 > N` — while `{xy >= N}` is convex. So the strip is
a difference of two convex regions, not a convex region, and "is there a lattice point in
`A \ B`" is not a convex feasibility question: it needs counting (Barvinok) rather than
feasibility (Lenstra). Both need polyhedra, so polygonalising brings back the item-1 sagitta.
Lenstra, Barvinok, Stern–Brocot: **recall only** (`references/` holds Bourgain–Watt and
Li–Yang, and not Li's computational paper — provenance hole of section 291).

## 4. ND3

Section 293's `2 sqrt 2 Y^(1/4)` charges per harmonic and per unresolved point. Idea 32 uses
no harmonics and rounds no approximation to `Y/x`, so **ND3 does not apply to it** — it
escapes that floor and fails on geometry instead.

## 5. Clause audit

Held: P3 (tree law and exponent), P5 (shell size), P6 (convex difference).

Failed, all four by my own registration, two against my own verdict:
- **P2's threshold** `L*/cell < 0.20`: fails at 5 of 8 points (0.369, 0.927, 0.461, 0.220)
  though the formula is exact. The trapezoid reaches *further* than registered — favours
  idea 32, i.e. against the verdict.
- **P4's exponent** "below 0.10": fails (0.218 at `h = ln^2 Y`, 0.135 at fixed `h`). The
  perfect tree grows faster than registered — against the "architecture is sound" half of the
  verdict. The bounded ratio in item 2 is what carries that claim; the fitted power is the
  polylog factor read over four decades.
- **P1** at 1 of 14 points, by 0.001 (0.749 vs `[0.75, 1.35]`; 1e8, `h_nd`, `x = Y^0.40`).
- **P7's second clause**: 2.63 vs a factor 2, because I registered `Y^(1/6)/sqrt h` and
  dropped the `ln Y / 12` of my own derived node count. Corrected form holds to 5 % held out
  (12.22 vs 12.87).

## 6. Owed

The node count counts the leaves the trapezoid can certify, by an exact step-walk, not a
simulated Stern–Brocot traversal (a real traversal could differ by a constant). Item 4's
oracle is exact by construction, so it prices the tree and never the oracle.
