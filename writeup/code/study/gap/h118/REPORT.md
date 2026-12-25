# gapH118: referee of Theorem D (gapH115/PROOF.md), loops 787-790, 23:0x UTC 25 Dec 2026

Files: `REPORT.md`, `ref_hull.py` (independent hull, band lemma, B, Lemma B2 and B4' checks). F1 (Alcantara et al., Corollary 1.2 and Theorem 1.3) taken as given.

## Verdicts

| item | verdict |
|---|---|
| (1) Lemma 1, set {xy > Y} = H_{Y+1}, b^+ convention, lower chain of all points = lower chain of the b^+ points | holds; one slack: the proof applies the whole F1 count to one half of the hull, the symmetric half x <= A carries at most half of the vertices (+1 on the diagonal), so the bound can be halved: V_band <= 4.103 (Y+1)^(1/3)(log2(Y+1)+2) + 3; measured F1/2 over V_band = 54.5 at 1e6 and 1e8 |
| (2) Lemma 2, band restriction, <= 2 extra vertices | holds (the case with no full-chain vertex in the band cannot occur: b^+(A) is the last point, hence a vertex, of both chains; the left end argument is correct though verbose); numerics: 0 extra, 0 missing at 1e6, 1e8 |
| (3) Lemma B4', B <= V + 9.4 sqrt(2 sqrt(Y) V) + 29 Y^(1/4)(ln 2V + 1) | holds; derivation rechecked (distinct slopes with denominator q in an interval of length L: at most qL + 1; smallest denominators maximise sum 1/q; Cauchy-Schwarz over dyadic blocks); the per-edge bound uses Lemma B2 of h84 with x_2 <= 2X for an edge assigned to the block of its left endpoint, true up to a factor 1 + O(Y^(-1/4)) since kq <= 2 x_2^(3/2)/sqrt(Y) <= 2 Y^(1/4); measured bound/B = 25.5 (1e6), 21.5 (1e8) with the displayed constants (the proof's table quotes 36, 28 for its rounded variant); Lemma B2 itself: max k q sqrt(Y)/x_2^(3/2) (1-1/k^2)^(1/2) = 1.903, 1.959 < 2 |
| (4) row bookkeeping against the implemented locator | holds after fix (see below): the proof omits the cost of finding the surviving rows |
| (5) the p^(1/3+o(1)) claim | holds as labelled: winpar.c walks the hull by unit Stern-Brocot steps (one outer iteration per boundary lattice point, B = ESEG; the doubling/binary search only builds the direction stack), so our program is case (b), p^(5/12+o(1)) deterministic; case (a) refers to F1's O(log n) vertex step, which we have not implemented or run; the proof says so, keep the label 'modulo F1, algorithm not run by us' |
| (6) numerics | reproduced independently: V_band = 165, 998; B = 462, 3156; B/V = 2.80, 3.16; F1/V_band = 109.1, 109.0 |

## The fix for (4): how the locator finds the rows (code read: writeup/code/study/gap/h82/winpar.c, window_parity, pair_cnt, locate_big, T)

Rows s <= R = x^(1/4): a loop over all s <= R (squarefree table), O(1) per s, two D_half calls when floor(x/s^2) != floor(p/s^2). Cost of the loop: R = x^(1/4) operations, not in the proof; lower order.

Rows s > R: the code does not test them one by one. It computes C = pair_cnt(R, sqrt x) = T(x, R+1, sqrt x) - T(p, R+1, sqrt p) with T(Y, r1, r2) = sum_{r} floor(Y/r^2), evaluated by two hull walks on the convex curve y = Y/r^2 (KIND 1 over r in [R, (2Y)^(1/3)], KIND 2 on the inverse branch), exactly as h82 REPORT item 1 records ("pair-count walks are hull walks, of order x^(1/4) per window"). If C != 0 it bisects [R, sqrt x] with further pair counts (locate_big), at most 2 nbig log2(sqrt x) calls, nbig the number of surviving rows s > R, nbig <= sum_{n in W} #{s > R : s^2 | n} <= h p^(o(1)). So the proof's sentence "the row is skipped at no hull cost" is wrong for s > R: the skipping is paid by pair-count hull walks. Deterministic size: the KIND 1 region under y = Y/r^2 over [R, (2Y)^(1/3)] has area <= Y/R = Y^(3/4); by Andrews' theorem (a convex lattice polygon of area S has O(S^(1/3)) vertices; recalled) its hull has O(Y^(1/4)) vertices deterministically, the inverse branch likewise; with unit steps the walk costs its boundary points, bounded by the same Lemma B4'-type argument by O(Y^(1/4) polylog) at worst O(Y^(3/8))... in any case below Y^(1/3) only with the vertex bound; the h82 measurements give about x^(1/4) steps per pair count. Corrected statement: add to Theorem D the term

  x^(1/4) + (1 + 2 h p^(o(1)) log2 x) * cost(pair count), cost(pair count) = O(x^(1/4)) vertices (Andrews, deterministic), measured ~x^(1/4) steps,

which is o(p^(1/3)) with the vertex step and does not change the exponent in either case. The dense-row term and the sparse-row term of the proof are correct as they stand (floor(x/s^2) = floor(p/s^2) iff no multiple of s^2 in (p, x]: yes).

Wording fix in Theorem D (a): delete the sentence "still below the trivial sqrt p test? No: 0.859 > 0.5"; state: per window p^(1/3+o(1)) deterministic; per gap g p^(1/3+o(1)) with g the gap, unconditionally; the per-gap exponent 1/3 needs g = p^(o(1)) (Cramer-type), which is not available.

## Labels after the referee

Lemma 1, Lemma 2: proved. Corollary 3: proved modulo F1, improvable by the factor 2 (half hull). Lemma B4': proved (constants to the stated slop), modulo F1 for the exponent. Row bookkeeping: proved after adding the pair-count and loop terms (lower order). Theorem D: holds after fix, modulo F1; case (a) is about an algorithm not run by us, case (b) is our program.

Score view: a deterministic every-prime bound at the exponent level, resting on a literature theorem read from its abstract; the exact constant stays almost-every. Whether that earns a point is the main session's call; the theorem is sound after the fix.
