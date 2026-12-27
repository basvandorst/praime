# h274 — computing Delta: the hole section 316 left open

Fork h274, 27 Dec 2026, registered 16:42:32 UTC (`PREDICTION.txt`, hash in
`REGISTERED.sha256`); verdict hashed at 16:46:41 UTC before the held-out run
(`VERDICT_BEFORE_HELDOUT.txt`). Seed 20261227 throughout — deliberately not the seed
convention of sections 314 and 316, which collided with each other.

**Task.** Section 316 showed that a bulk repair of the unresolved set on a degree-2 piece
is, above the balance point, the single signed count Delta = |S_+| - |S_-|, and said that
closing the hatch needs a lower bound for computing Delta. Work both directions.

**Answer.** Delta is not fast by any route tried, and no lower bound is obtained. The
hatch stays open where section 316 left it. What is new: the breaking step is priced
exactly, no exact splitting exists, and section 316's unexplained sign bias is explained
as a measurement artefact.

## Results

1. **Structure.** P(t) is the degree-2 Taylor polynomial of Y/(x0+t); the cut rule is
   exactly "remainder 1", `Y l^3 / x0^4 = 1`, i.e. `gamma l^3 = x0`. Exact congruence
   `(x0+t) r_t = Y t^3 (mod x0^3)`: 0 failures of 44950, and 0 of 71409 held out.
2. **Linear case fast.** Two-sided signed count = 4 Euclidean `floor_sum` calls, O(log D);
   0 mismatches in 2408 cases against enumeration, max 48 descent steps.
3. **Breakage priced.** Linearising the quadratic term to tolerance 1/M costs
   `N_sub/l = 2 M x0 / l^2 = 8 sqrt(Y)/x0 >= 8` sub-pieces at M = 4 sqrt(l), equality
   exactly at the band top. Median measured 17.1-17.3, min 8.0; held out median 24.2,
   closed form verified to 3.2 %.
4. **No exact splitting.** Translation preserves the quadratic coefficient; longest
   arithmetic-progression prefix of `Y s^2 mod D` is exactly 2, in 24 of 24 pieces.
5. **Lower bound: none.** No information bound can exist (one integer, O(log l) bits,
   and section 307's missing-dimension point applies). The class-number reduction in the
   hard direction is unproved, and section 316's claim that Delta "is the section 285/289
   object" holds only at the M = 1 end of the family (Theorem BR(ii)), not at the
   operating point — a refinement against the project's own interest.
6. **Sign bias explained.** The exact window asymmetry is one residue (W+1 against W,
   because r_t = 0 sits in S_- alone), worth ~1e-12 under uniformity, and 0 of 30 random Y
   carry an integer point — so my registered mechanism is refuted. The real cause:
   Delta at different M on one piece is correlated (r = 0.45-0.74, nested windows), so the
   naive SE over (piece, M) pairs is understated by 1.47-1.50 — at 1e9 naive z = -2.78
   becomes cluster-corrected z = -1.89 — while across 30 random Y the per-Y means scatter
   exactly as nominal (ratio 1.0045) with mean of means -0.0902, z = -1.15.

## Scripts

- `core.py` — piece, residues, exact windows, Euclidean `floor_sum` with step counter,
  exact linear two-sided solver.
- `t1.py` → `t1.json` — first pass on the structure identities and the linear solver.
- `t3.py` → `t3.json` — P2/P3 at registered size, the AP-prefix test (P5), and the
  30-random-Y per-Y mean experiment.
- `t4.py` → `t4.json` — P3 past 2000 cases, and the clustering test that explains the bias.
- `heldout.py` → `heldout.json` — held-out Y = 133580688327, 60 pieces.
- `t2.py` → `t2.json` — the first tiling pass (superseded by t3/t4 for the sign question;
  kept because its minimum ratio 8.0 is what falsified P4).

Run as `(ulimit -v 1500000; timeout 590 nice /home/bas/praime/.venv/bin/python -I x.py)`.
The scripts insert their own directory on `sys.path` because `-I` drops it.

## Clauses

Failed: **P4** (registered floor 10, true floor 8 at the band top — substance holds, band
wrong) and **P6's mechanism half** (integer points cannot explain the bias because there
are none; replacement found during the run, labelled unregistered). P1, P2, P3, P5, P7,
P8, P9 held, held-out P1/P2/P4/P6/P7 all held.

Owed: Gauss-sum completion, lattice methods on the short-interval congruence, and the
eps-accurate theta engine with exact correction are unpriced; item 1(b) is not in closed
form when gcd(x0+t, x0) > 1.
