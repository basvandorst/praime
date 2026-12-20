# How to actually beat the 58 (Dress–Landreau 2010) — a campaign plan, not a night job

## What the night established (all files in /tmp/prime)
1. Hits per fully sieved candidate (coprime to all p ≤ 61 at all 59 points) depend only on the value sizes:
   ~1e-13 at RMS 1e6, ~5e-16 at 3e6 (sizemc.c with exact q(v), calibrated within 2x at N=30).
2. The full integer-valued lattice (binomial basis) is the right search space; its arithmetic gain over
   integer coefficients is x16 (d=5), x3000 (d=6), x2e5 (d=7), x1e8 (d=8) (gain.py, exact).
   Dress–Landreau used it only up to degree 6. Degrees 7–9 are untouched and equally efficient per candidate.
3. Sup-norm bodies ("all 59 values ≤ S") are 1e3–1e5 x richer per candidate than RMS bodies (sizemc_sup.txt):
   d=5, S=3e5: 4.8e6 candidates, E ≈ 0.04 (probably inside DL's old box);  d=6, S=1e6: 3.9e10, E ≈ 0.05;
   d=7, S=1e6: 5e9, E ≈ 0.005. E grows roughly linearly with candidate count, so E ≈ 1 needs ~1e12 candidates
   at d=6/7 with S ≈ 1e6–3e6.
4. Engine cost today: ~5 ms per fully sieved candidate on one core (dominated by ~1.5e5 CRT-level rejections
   at ~40 ns). Two cheap optimisations (64-bit forbidden-pattern words per prime per node; CRT depth to 17/19
   with incremental residues already in place) should give ~0.5 ms. Then 1e12 candidates ≈ 5e8 core-s ≈ 16 core-years
   → a 1000-core cluster week, or ~1 GPU-month if the inner loop is ported (it is embarrassingly parallel over tasks).

## Recommended run (resumable, deterministic task split already built in)
   ./psearch2 --N 59 --d 7 --Bsup 1e6 --rms 1e6 --limit 33 --report 50 --run camp_d7_S1e6 --threads <cores>
   then --d 6 with the same body (S up to 3e6), then --d 8. Tasks are (b_d, b_{d-1}) pairs; shard by task index
   range across machines (add a --task-range option; done.txt already records completed tasks).
   Smaller windows first as a yardstick: N=50 at d=7 should produce hits within hours and confirms the model.

## What will not work (so nobody repeats it)
- Class-number-one / cyclic-Galois constructions: families too thin by 1e-10 or worse (PLAN.md).
- "k of N" by-products as soft records: the published 429/1000, 84/100 are +7σ extreme values of a 1e16 search.
- Pure sup-norm bodies on long windows without the exact per-level feasibility intervals: all work is wasted on
  edge-saturated candidates (fixed in psearch2 v3+, keep --rms ≈ Bsup/3 or use the exact intervals).
