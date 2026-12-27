# h289 — repairing section 332's crack (section 333)

Registered in `PREDICTION.txt`, hashed before any run. Held out: Y = 44 905 613 779.

## What I registered, and what happened

I proposed Proposition BR3: refine the tolerance interval into J pieces and pay 2J extra
integer counts to pin E below 1/2. P1, P2, P4, P5 hold. **P3 failed, and the failure is the
result**: J_min = 1 at all three scales, where I registered {2,3} and explicitly predicted
J = 1 would fail. My reasoning treated Ehat(J=1) and E as independent. They are not —
Ehat(J=1) = -Delta/(2M) *identically* (0 mismatches of 75), and that is precisely E's
conditional mean. No extra counts are needed; only the right coefficient on Delta.

## Proposition BR4 (exact)

    R(S) = (Delta/2)(1 - 1/M) + E',   E' = (1/M)[ sum_{S_-}(u - 1/2) - sum_{S_+}(u' - 1/2) ],
    |E'| <= |S|/(2M),

where r_t/D = u_t/M on S_- and 1 - u'_t/M on S_+. Pure algebra from Theorem BR(i): centre the
two sums and the shift is exactly -Delta/(2M).

Measured at the table's operating point M = sqrt(l): max |E'| = 0.3585, 0.3308, 0.1759 over
25 pieces each, **0 pieces of 75 with |E'| >= 1/2**, against max |E| = 0.7895, 0.7988, 0.2812
for the uncorrected coefficient.

## Consequence for the threshold

|E'| < 1/2 iff |S| < M. With |S| = ratio * 2l/M and the measured max ratio 1.86 (section 332),
this is M > sqrt(2 * 1.86 * l) = 1.93 sqrt(l). **So M >= 2 sqrt(l) suffices, given |S| <= 1.86 *
2l/M.** Sections 326 and 330 asserted the 2 sqrt(l) threshold with a derivation that substituted
the mean |S| into |E| <= |S|/M; the threshold is right and that derivation is not. BR4 reaches
it correctly, from the centred remainder, with one empirical input in place of the mean.

## Files

- `br3.py` / `br3.json` — the J-refinement, J = 1,2,3,4,5,6,8, exact Fractions. P1: 0 violations
  of |E - Ehat| <= |S|/(2MJ) at any piece or J.
- `coeff.py` — Ehat(J=1) = -Delta/(2M) checked as an exact equality, and
  |R(S) - (Delta/2)(1 - 1/M)| computed directly.
