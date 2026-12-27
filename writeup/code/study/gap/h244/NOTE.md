# h244 — idea 19, quadratic floor sums: is there a bounded-term reciprocity?

Clock: started 11:56 UTC 27 Dec 2026, predictions registered 11:58, verdict fixed 12:34,
held-out run after that. Sibling forks: h242 (idea 17, section 285), h243 (idea 18, section 286).

## Task

Not "is a general polylog primitive possible" — section 285 settles that (it would compute class
numbers). The structural question: **does a bounded-term reciprocity exist for the FLOOR version,
and does it contract?** Linear case: three-term Euclid. Exponential case: Landsberg-Schaar.

## Answer

It exists, with O(1) terms, exact in both directions (0 failures of 2200 and of 600, exact
integers). It is an **involution**: the composite returns the original parameters, with the width
restored up to a rounding term q/(2(N-1)) (measured ratio 0.95). So it is one swap, not a
recursion, and no polylog algorithm follows.

Three independent ways of seeing the same obstruction:

1. **Parameters.** The dual of a line is a line of slope q/a > 1, which reduces mod a — Euclid.
   The dual of a parabola has leading coefficient exactly 1 and modulus q: already reduced.
2. **Residue split.** t = kq+s gives a closed form plus K copies of the SAME period sum
   (0 failures of 200): the period sum is the irreducible kernel, and by 285 it is h(-q).
3. **Geometry.** The dual length is the RANGE of f, and range/l = Y/x0^2 + O(1/l) — the band
   coordinate n of section 278. On the counted side x <= sqrt(Y) that is >= 1, so the swap never
   shortens; it shortens only for x > sqrt(Y), the mirror region symmetry already excludes.
   The transpose IS Dirichlet's hyperbola trick and it is neutral exactly where we stand.

The class-number instance (a=1, N=q) is the fixed point: Y = q-2 and X = q-2 exactly, at all 154
primes q = 3 mod 4 in [7,2000] and at the held-out q = 1000003.

## What I got wrong

My own gloss in VERDICT_BEFORE_HELDOUT.txt said the ladder pieces sit "deep in the contracting
region" because u = alpha*l = Y^(-1/6) (registered clause P8, which held to ratio 1.0000). Wrong:
u ignores the linear term, whose variation beta*l dominates the range, and beta = Y/x0^2 >= 1 on
the band. The pieces are at range-ratio ~ 1 — the same neutral point as the class number, and put
there by the band's defining condition. The verdict file is left as written; the correction is
item 5 of section 287. It also means the one sentence I flagged for the idea-21 fork (that the
band's pieces escape the class-number regime) is NOT supported: they are at the neutral point too,
though not for the full-period reason idea 21 assumes.

## Files

recip.py / recip.json — stage-1 identity (2200), dual length vs u, class instance, involution.
iter.py / iter.json   — stage-2 identity (600), deficit law, residue split, ladder u.
band.py / band.json   — range/l across and beyond the band.
heldout.py / heldout.json — q = 1000003 and the two ladder-piece demonstrations.

## Owed

The cost min(N, range) is what ONE swap gives. I did not search for a two-parameter reduction
(a and q reduced simultaneously against the range); that is where a reciprocity could still hide.
