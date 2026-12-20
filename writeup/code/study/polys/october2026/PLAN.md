# Plan: beating the 57/58 prime-generating polynomial records

## Facts (Dress & Landreau, arXiv:1402.7312; Wikipedia; MathWorld)
- "n of n" record = n consecutive integers x where |P(x)| is a (distinct) prime.
- Records: d=2: 45 (Ruby), d=3: 46, d=4: 49, d=5: 57 (DL, 2002-2010), d=6: 58 (DL 2010).
- DL method: exhaustive enumeration of coefficient BOXES (binomial basis for
  rational coefficients), CRT prefilter on the constant term for p<=19
  (gain ~6000x), then evaluation + lookup in a huge prime table.
  ~10^22-10^23 raw candidates for d=5,6, on two clusters (CPU-years).
- DL heuristic: E_d(B,n) ~ C_d(n) * (lattice count in size-B body) * (size factor).
  Per-candidate hit probability depends on B (value size) and n, hardly on d.

## Why brute force on their turf fails here
2 cores, 3 GB. Even at 25x their per-core throughput we cover ~10^-4 of their
d=5 domain per day. Need ideas that change the exponent or move to fresh turf.

## Alternative ideas (ranked)
1. HIGHER DEGREE, SMALL SUP-NORM. For fixed value bound B, the number of
   integer-valued polys of degree d with sup|P| <= B on the window grows by
   ~2B*(4/n)^j*j! per extra degree j, while the per-candidate hit probability
   (~prod_x e^gamma*ln(n)/ln|P(x)|) is nearly degree-independent. So for a
   fixed compute budget, degree 7-9 lets us pack the same number of candidates
   into a much smaller B where each candidate is far more likely to hit.
   Nobody has searched d>=7 (DL stopped at 6; integer-coeff tables mislead
   because integer-coeff bodies are empty at small B).
2. BODY ENUMERATION, NOT BOXES. Enumerate the lattice of integer-valued polys
   inside the L2 ball over the window (Fincke-Pohst), with the exact sup-norm
   interval for the constant term. DL themselves note their boxes waste the
   periphery (vol ratio box/ball in dim 7-9 is 30-100x).
3. FULL SMALL-PRIME PREFILTER. CRT on the constant term mod 30030 (p<=13),
   then incremental residues + 64-bit "forbidden residue" masks for
   17<=p<=61 (all primes <= n) BEFORE any random-access prime-table lookup.
   Kills ~99.998% of DL's evaluated candidates at ~2 ns instead of ~100 ns.
4. Order the search by increasing B (highest hit density first); keep a
   ladder n = 45, 50, 55, 58, 59 to validate the heuristic hit-rate model
   with real counts before committing compute.
5. (Lower priority / probably no exponent gain) Galois-structured families
   (cyclic fields with all p<=n inert) - equivalent to what the CRT prefilter
   already buys; composition tricks (Euler quadratic) cannot give distinct
   values over a 59-window. Noted and rejected.

## Steps
A. Heuristic model (python): lattice counts N(d,B,n) via det of the window
   Gram matrix, admissible fraction prod D_d(p), size factor by Monte Carlo
   -> expected hits per candidate and per CPU-hour for d=5..9.
B. Search engine (C, OpenMP, 2 threads): binomial-basis coefficients,
   Fincke-Pohst body enumeration, CRT + mask prefilter, finite-difference
   evaluation, 512 MB odd-only prime bitmap up to 2^33, Miller-Rabin fallback,
   distinctness check, logging of best runs.
C. Validate: known records must pass the checker; small-n runs must
   reproduce model hit counts within DL's observed factor (1.4-8).
D. Long background run on the best (d,B) from the model, target n>=58.
E. Report: throughput, best polynomial found, honest time-to-expected-hit.

## Correction after first model run (2026-10-27)
Idea 1 (higher degree) is NOT an exponent change. Integer-coefficient polys have
period p mod p, so only p residues must avoid 0 (DL's D_d(p)). A general
integer-valued poly (binomial basis) has period p^k and the 59 window values
behave like independent draws: admissible fraction ~prod(1-1/p)^59 ~ 1e-51,
while the lattice has only prod_{j<=d} j! more points. First-order wash.
Model must use N_int = N_full / prod j!  with D_d(p).  Engine therefore
enumerates Q in Z[x] with P = Q/m, m | 2^5*3^2*5*7 (DL used m=4, 72).

## KEY FINDING (night of 2026-10-27): arithmetic gain of the full integer-valued lattice
P(x) = sum_j b_j C(x,j), all b_j in Z.  P mod p depends only on b mod p, so the
"no zero mod p on the window" condition involves only d+1 degrees of freedom,
NOT 59 (my earlier "independent draws" argument was wrong).  Exact computation
(gain.py, verified by brute force) of  expected hits per unit volume  relative
to integer-coefficient polynomials:
   d:        4    5     6      7       8        9
   p=2 part: 4   16   128   1024   65536   4.2e6
   p=3 part: 1    1  23.2    191    1730     ?
   total:    4   16  ~3000  ~2e5   ~1e8     >1e9?
Degree 6 x 3000 explains why Dress-Landreau's rational sextic (m=72) gave 58
while integer sextics stall at 44.  Degrees 7-9 were never searched.
Cost model: hits per ADMISSIBLE candidate = size factor (same for any lattice);
the full lattice simply has vastly more admissible candidates at small B where
the size factor is large.  Engine must enumerate in the binomial basis with the
mod-2 condition built in (b_0 odd, b_j even), mod-3/5/7 outer tables, CRT+masks
on b_0.  See model_full.txt for expected hits per night.

### Correction to the key finding (same night, after cost analysis)
The gain is relative to INTEGER-coefficient polynomials.  Dress-Landreau already
used the binomial basis (= full lattice) for d=4,5,6, so their 57/58 already
exploit it.  Cost analysis: hits per effectively-tested candidate (one that
passed the free mod-2,3,5,7 coset skipping) = prod_{11<=p<=61} D_d(p) * size(B)
~ 2.4e-6 * size(B), independent of degree; the budget fixes the reachable B.
At a 2-core-night budget (~4e13 effective candidates):  E(59 of 59) ~ 1e-4
for every degree 5..8.  At ~1e9 core-seconds (DL scale) E ~ 1-3 at any degree.
=> Beating 58 needs ~1e6-1e7 core-hours by the best method I can devise; it is
not reachable tonight.  Degrees 7-9 are an unexplored region of equal richness
(a worthwhile campaign on a cluster, not a shortcut).
Night plan: build the coset-enumeration engine (psearch2.c), calibrate the
model at n=30..40, run the frontier (d=7 full lattice) overnight, report.

## Calibration results (night, N=30, rms 1e4): see calib_results.txt, sizemc.txt
Model's lattice count + admissibility validated (predicted fully-admissible 8.6e3/1.4e5/1.9e5 vs
observed 9.4e3/1.2e5/...). Size factor needs exact sieved q(v) (qtable.py) and many MC samples
(sizemc.c); after that, predicted hits/admissible agree within ~2x at d=3,4 (model optimistic).
## Sup-norm bodies (sizemc_sup.txt): all 59 values <= S is far richer per candidate than RMS<=S.
 d=5, S=3e5: ~4.8e6 fully admissible candidates, E(59 of 59) ~ 0.038 (if region not already
 covered by Dress-Landreau's degree-5 box - it probably is). d=6 S=1e6: 3.9e10 cands, E~0.05.
 d=7 S=1e6: 5e9 cands, E~0.005. One fully admissible candidate costs ~5 ms on this machine
 (~1.5e5 CRT-level rejections at ~40 ns each); optimizable to ~0.5 ms.
 Engine v3 (psearch2.c) has the exact feasible interval for b_1 under the sup constraint, so
 sup bodies enumerate without waste. Night queue 2 runs d=5 S=3e5 then S=5e5 at N=59 as a lottery.

## Calibration results (night, N=30, rms 1e4): see calib_results.txt, sizemc.txt
Model's lattice count + admissibility validated (predicted fully-admissible 8.6e3/1.4e5/1.9e5 vs
observed 9.4e3/1.2e5/...). Size factor needs exact sieved q(v) (qtable.py) and many MC samples
(sizemc.c); after that, predicted hits/admissible agree within ~2x at d=3,4 (model optimistic).
## Sup-norm bodies (sizemc_sup.txt): all 59 values <= S is far richer per candidate than RMS<=S.
 d=5, S=3e5: ~4.8e6 fully admissible candidates, E(59 of 59) ~ 0.038 (if region not already
 covered by Dress-Landreau's degree-5 box - it probably is). d=6 S=1e6: 3.9e10 cands, E~0.05.
 d=7 S=1e6: 5e9 cands, E~0.005. One fully admissible candidate costs ~5 ms on this machine
 (~1.5e5 CRT-level rejections at ~40 ns each); optimizable to ~0.5 ms.
 Engine v3 (psearch2.c) has the exact feasible interval for b_1 under the sup constraint, so
 sup bodies enumerate without waste. Night queue 2 runs d=5 S=3e5 then S=5e5 at N=59 as a lottery.
