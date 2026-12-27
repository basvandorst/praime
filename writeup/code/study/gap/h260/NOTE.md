# h260 — idea 37, the decision form (27 Dec 2026, 12:51–13:4x UTC)

Directive: work idea 37, test its killer against the sibling's Theorem S (section 302) rather
than restate it, price the two certificates, check the two claimed freedoms.

## What was asked and what came out

Idea 37: the locator needs only O(log G) bits ("is there a prime in (p, p+h]"), so certify each
bit instead of counting — existence by a positive lower bound on the window's Lambda-sum,
emptiness by an upper bound below log p — with the window chosen and the smoothing asymmetric.

Verdict: **disproved, by Theorem S's mechanism, with the saving law computed.** Section 304.

## Steps

1. **Theorem S does not literally apply.** Its hypothesis is pointwise resolution everywhere off
   the jumps; a decision owes one bit per window. The killer needed an argument.

2. **Alternation identity (exact).** Zero set of Dec_h is the union of runs [p_i, p_{i+1}-h-1],
   non-empty iff gap >= h+1, separated by h >= 1 ones. So A_h = 2 #{gaps >= h+1} up to boundary
   <= 2. Verified by segmented direct scan at X = 1e6, 1e7, 1e8 (held out), h up to 512:
   difference 0, +-1 or 2 at all 26 pairs.

   *My first run reported a deficit of 30.* The gap list ran past the scan window; restricted to
   runs inside the scan the identity is exact. Recorded in the section, not hidden.

3. **Separation LP (the decisive test).** Least degree T of a real trigonometric polynomial with
   F >= +1 on {Dec_h = 1}, F <= -1 on {Dec_h = 0} — pure separation, no resolution — by exact LP
   feasibility, T by bisection. T/runs = 1.000 in 5 of 8 instances, range 0.889–1.000. Section
   302's resolution LP: T/N = 0.50–0.77 per step. So separation costs per prime-free RUN what
   resolution costs per prime.

4. **Saving law.** runs/primes ~ e^{-h/ln X}: constant at h ~ ln X, large only for h >> ln X.
   And the large-h end is vacuous — 0 runs at h = 256 at X = 1e8 against maximal gap 248, so the
   answer there is "yes" with no computation. Informative bits all sit at h <~ 0.73 ln^2 X where
   A_h is still Theta(X/ln X).

5. **Certificates.** T_ex ~ x ln^2 x / h = x at h = ln^2 x (matches section 5's measured 1.5x);
   T_emp ~ x ln x because the main term h exceeds the threshold J = log p and must be cancelled.
   Ratio h/ln x = 18.42, 23.03, 27.63 at 1e8, 1e10, 1e12. Bisection needs both, so emptiness
   binds: the decision form is a factor ln Y WORSE than the bound it was advertised on.

6. **Freedoms.** Window choice: p is the input. The registered subfamily check failed in the
   other direction (0 % at h = 1), so the subfamily is not even representative. Asymmetric
   smoothing: majorant/two-sided sup error = 2.000 exactly at T = 10, 20, 30, 40 — Beurling-
   Selberg's factor (recall), a constant, and against the route rather than for it.

7. **Dichotomy.** The window difference is not an exponential polynomial in ln y (the shift
   depends on y); but (1+h/y)^rho - 1 = rho h/y + O((|rho|h/y)^2), so either T >= X/(10h) or the
   difference is (h/y) times an exponential polynomial and Theorem S's counting applies. At
   h ~ ln^2 X the first branch is X/(10 ln^2 X), within a factor 10 of Theorem S's bound.

## Clauses

Held: C1 (after repair), C2, C3, C4, C5, C6, C8, and all three held-out C9 clauses
(identity diff <= 2; frac(gap > ln X) = 0.3671 vs e^{-1} = 0.3679; max gap 0.731 ln^2 X).
Failed: **C7**, outright and against its own purpose — it measured the wrong object.

## Owed

- The item-7 dichotomy is derived, not a theorem with constants: Theorem S is applied to a
  linearised difference, not to the difference itself.
- The separation LP runs at 5–18 runs. T/runs = 1 is an observation at small N; only
  "least T >= runs/2" is proved (a degree-T trig polynomial has <= 2T zeros per period).
- The window error x ln^2 x / T is recalled, not derived here.

## Files

`PREDICTION.txt`, `REGISTERED.sha256`, `VERDICT_BEFORE_HELDOUT.txt`, `mine.py`, `sep.py`,
`an.py`, `heldout.py`, `mine_1e6.json`, `mine_1e7.json`, `sep.json`, `an.json`,
`heldout_1e8.json`.
