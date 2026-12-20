# PRED_x36_1 (agent X36). Theory first, registered as numbers. Written before any data of cycles 2, 3, 4 exists.

Source: THEORY_x36.md (hashed with this file). eps in percent of D (X34's definition, positive = energy deficit);
phi = -r_K HL4/(N I^2) in X33's units (0.0268 at q = 3, N = n).

## What I could and could not derive in the time box
* Derived (RESULT A): fixed totals of any finite number of species give eps = O(1/N_1): <= 0.004 percent of D at
  x = 2^18, <= 0.05 percent of Poisson in F_3[t] at n = 9. The literal (P) gives eps = 0.00 on every window.
* Derived (RESULT B): eps needs m = eps N_s/2 pinned modes: 917 at x = 2^18, 264 at (q, n) = (3, 9).
* NOT derived: the size of eps under (P) read as a pinned family of modes, and any number for (O) other than zero
  away from the origin. For these I register forms with explicit thresholds, as the brief allows.

## Registered predictions per hypothesis
quantity                              (P), form P' (eps ~ pinned fraction)         (O)
Z, x = 2^18, k = 1                    1.33   (stays: >= 0.9)                        0   (vanishes: |eps| <= 0.35)
Z, k = 2                              1.29   (stays: >= 0.9)                        0   (|eps| <= 0.35)
Z, k = 4                              1.24   (stays: >= 0.9)                        0   (|eps| <= 0.35)
Z, near group k = 1..3                1.29   (stays: >= 0.9)                        0   (|eps| <= 0.35)
Z, far group k = 64..128              1.03   (fades by a quarter: in [0.6, 1.2],    0   (|eps| <= 0.35), and
                                             below the near group)                      far = near within errors
F_3[t], n = 9, N = n + 1 = 10         0.0268 (unchanged: >= 0.65 x 0.0268 = 0.0174)   <= 0.25 x 0.0268 = 0.0067
F_3[t], N = n + 2 = 11                0.0244 (>= 0.0174)                            <= 0.0067
F_3[t], N = 13                        0.0206                                        <= 0.0067
sign at F_9[t]                        phi >= 0 (a pinned subspace cannot raise      0 (|phi| <= 0.0067); the mechanism
                                      the energy)                                   (O) has no boundary terms in F_q[t]
(N) neither: anything else, in particular "eps stays at 1.4 on all windows with no fade" (no dependence on theta at
all: then the pinning strength of the totals is not what controls eps), or a negative eps on shifted windows.
Already known and counted, not fresh: X33 has phi(F_9) = -0.005 +- 0.001 at N = n (four n): against the sign rule
of (P) at a nominal 5 sd, inside the (O) window. X33's 0.0268 at N = n in F_3[t] is outside the mechanism (O).

## Scoring (verdict1.py, frozen): for each measured quantity m +- se, a registered value v is "compatible" if
|m - v| <= 2.58 se + tol, tol = 0.35 (Z, percent of D) or 0.0067 (F_3[t]); reported per hypothesis, after cycles 2
and 4. If a cycle is not run its rows are "not run". The verdicts of cycles 2 and 4 follow their own registered rules.

## My expectation (the hypothesis I would bet on, stated so that it can fail)
* Z: the residual does not care about the window: eps_near and eps_far both in [0.7, 2.1] and equal within errors;
  by the brief's rule that is UNDECIDED (or PINNED TOTAL without the fade). Reason: the residual is absent at F_9
  and large q and present at q = 3 and over Z, which looks like arithmetic of the smallest primes, not geometry.
  I give this 45 percent, (O) 30 percent, a noise-limited non-result 25 percent.
* Noise warning registered now: X35's random sieves scatter by 1.6 to 2.0 percent of D per realisation. If the
  primes in shifted windows scatter like that, three near windows give se = 1.0 and the near group cannot reach
  either threshold; the far group (65 windows, se about 0.2) can still separate 0 from 1.
* F_3[t]: phi(N = 10) within 35 percent of 0.0268 (the count is still exactly pinned there; the three intervals are
  translates of each other, so there is no scatter over f0 at N = 10), i.e. NOT ORIGIN.
