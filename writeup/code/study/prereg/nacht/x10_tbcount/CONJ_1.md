# CONJ_1 (x10_tbcount): counting totally biased L over F_2, odd d

Setting: L monic over F_2, L(0) = 0, d odd, L = E^2 + x A^2, a = deg A = (d-1)/2 (forced for odd d, so the a-strata are the d-strata).
D_j = j-th Hasse derivative. D_3 L = (A')^2. A simple root c of A is wild iff D_2 L(c) != 0.

## Derivation (local Artin-Schreier class of a simple wild point)
At a simple root c of A with critical value g: s = L(c+u) - g = D2 u^2 + D3 u^3 + ..., D3(c) != 0.
With y = a/u, a = kappa D3/D2^2, y^2 + y = kappa/s + O(1) for kappa = D2^3/D3^2, and the O(1) part is
℘ of a series plus a constant. So the sign character of the 2-point orbit at c is the AS character of
kappa_c/s + const. Tame simple points have D2(c) = 0, so kappa_c = 0. The inertia sign at g is unramified
iff sum over c above g of kappa_c = 0. Separating the values g by powers of L gives:

## Claim S (squarefree A, odd d): exact criterion
If A is squarefree, L is TB iff
    Tr_{F_2[x]/(A) / F_2} ( L^i * (D2 L)^3 * (D3 L)^(-2) ) = 0   for i = 0, ..., a-1.
Training (crit.py, against X3 lists): per-L exact for d = 3,5,7,9,11,13,15 (no mismatch).
Squarefree-stratum TB counts (training): d = 3..15: 2, 2, 4, 16, 44, 104, 184 (of 2, 8, 32, 128, 512, 2048, 8192).
PREDICTION P1 (d = 17): squarefree stratum has exactly 536 TB L (of 32768), and the TB set in this stratum
equals the criterion set L for L (predict.py, pred17.txt).

## Claim R2 (sufficient condition, all odd d)
L is TB if (i) the trace criterion of Claim S holds with A replaced by the product A_s of the simple
irreducible factors of A, and (ii) every multiple root c of A (multiplicity m >= 2) is tame (e = 2m+1)
or has e = 2m. Training: zero false positives for d = 3..15 (check_r2.txt); it misses
4, 8, 50, 148, 346 TB L at d = 7, 9, 11, 13, 15 (all with non-squarefree A).
PREDICTION P2 (d = 17): every L satisfying R2 is TB; R2 count = 1304 (536 squarefree + 768 non-squarefree),
so TB(17) >= 1304.

## Local observations (not a formula)
Multiple root of type (m, e): e = 2m behaves like tame; e = 2 is ramified unless cancelled by another point
over the same value; (3,4), (5,8), (6,10), (6,8) were always harmless in training; (4,4), (4,6), (5,4), (5,6),
(6,4), (6,6) are mixed, so (m, e) alone does not decide. No exact rule for non-squarefree A was found.

## Total TB(17)
No exact formula. Heuristic only: non-squarefree TB / R2 non-squarefree count was 2.19, 2.06, 2.24 at
d = 11, 13, 15; with 2.2: non-squarefree TB(17) ~ 1690, total ~ 2226.
PREDICTION P3 (heuristic, not a formula): TB(17) in [1890, 2560] (2226 +- 15 percent).
An exact match for TB(17) is NOT predicted; the exact-match test applies to P1 only.

Even d and d = 16 are not covered by Claim S (infinity contributes; b_1 and the wild point at infinity
are not modelled here).

## Measurement protocol
tb17.py: all 2^16 = 65536 L (monic, L(0) = 0, d = 17; L' != 0 automatically), TB test as X3's: 40 random
F per L (degrees 2a+1, 2a+2 alternating with uniform 1..2a+2, F(L) squarefree), seed 1701; a TB verdict
can only be a false positive. PASS(P1) iff squarefree TB count = 536 and per-L agreement.
PASS(P2) iff no R2-positive L is non-TB. P3 iff TB(17) in range.
