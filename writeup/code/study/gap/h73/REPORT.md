# H73 report: I_B exact (main session, 17:08–17:35 UTC, 25 Dec 2026)

Result: I_B = I + Delta with Delta = 8.6451533553433 computed to 20+ digits from one-dimensional elementary integrals
(two independent cut layouts and two orders of integration agree), so

    I_B = 11.357673 +- 0.000010   (bar inherited from I = 2.712520 +- 0.000010)
    C_B = 2 I_B/pi^2 = 2.301546,  c'_B = 2^(1/3) C_B = 2.899766,  B/V = I_B/I = 4.187130.

Section 104's Monte Carlo values (11.356 +- 0.004, c'_B = 2.899, B/V = 4.19) are confirmed and superseded.

## Key structural facts (DERIVATION.md section 1)
- For lambda > 8 the first non-empty line holds at most 2 points (W^2 < 1 + 8/lambda < 2), so the boundary-count integrand
  equals the vertex integrand: I_B - I is an integral over lambda <= 8 only.
- For lambda <= 8 the first non-empty line is line 0 or line 1, and a Fubini step over the shift s makes the phase of
  line 1 uniform on the complement of the line-0 arc: E(lambda, phi) = (1 - W_0)(W_1 - 1), an elementary function.
- Delta = int_0^8 lambda^(-1/3)[E - P_edge] dlambda, both integrands elementary after the substitution phi = lambda t/8.
- The elementary part integrates to exactly 10.8 = 16 - 6 + 4/5; the rest is 8^(2/3) int_1^inf mu^(-8/3) G(mu) dmu
  = 0.42891837943257834 with G(mu) = int_0^1 (1 - sqrt t)(sqrt(t + mu) - 1) dt. No closed form found (mpmath.identify
  with pi, sqrt 3, log 2, log 3, 2^(1/3), 2^(2/3)); the piece is a 2F1-type integral.

## Independent Monte Carlo (mc_ib.py, direct line simulation, importance sampling lambda ~ lambda^(-5/6) on (0, 512])
    N = 1e8:  I_B(<= 512) + tail = 11.35695 +- 0.00158   (exact 11.35767: 0.46 se)
              I_edge             =  2.71326 +- 0.00069   (exact  2.71252: 1.1 se)
    conditional length law p_k (k = 1..8), MC vs quadrature (kdist.py):
      MC    0.58350 0.15903 0.07555 0.04354 0.02801 0.01938 0.01410 0.01066
      quad  0.58361 0.15903 0.07555 0.04353 0.02800 0.01936 0.01409 0.01066
    derived tail p_k ~ (4.8/I)(k+1)^(-7/3): ratio quad/law = 1.66, 1.17, 1.08, 1.05, 1.035, 1.025, 1.019, 1.015 for k = 1..8.
Two bugs found and fixed on the way (both in my own code, before any number was recorded): the h67-style MC head term
used E(l0) sqrt(l0) instead of 4 sqrt2/3 (-0.009); an int cast of the point count overflowed at lambda < 1e-17 and made
the simulation loop forever, and a cap W <= 1e9 instead lost 0.011 of I_B (7 se) because the lambda^(1/2)-weighted
contribution of the tiny-lambda samples is O(1) per sample. Counts are now kept as floats.
A two-dimensional mpmath quad over (lambda, phi) with the moving breakpoint phi = lambda/8 returned A = 11.22874,
1.8e-4 off, without an error flag; split at every kink.

## Edge-length law (derived + computed)
Direction-weighted distribution of the lattice length k of a hull edge: p_1 = 0.5836 (section 52's 0.583),
p_k ~ 1.7696 (k+1)^(-7/3). Mean 4.187 (finite), second moment infinite; longest of the ~r^(2/3) edges ~ r^(1/2)
(heuristic consistency with the chord length of a flat direction).

## Files
DERIVATION.md; exact3.py (final numbers), exact2.py (second cut layout), closed.py (mu-form, two orders), delta1d.py (the
2-D quad that was 1.8e-4 off; kept as the warning), cmp.py (closed form vs MC at fixed lambda), kdist.py + kdist.json
(length law), tailcheck.py, mc_ib.py + mc_ib_11.json (independent MC), riem.py (h67 head-term diagnosis).
Labels: proved (reduction, lambda > 8 identity, Fubini step, closed forms), computed (Delta to 20 digits, I_B to 1e-5,
p_k), derived (tail law), heuristic (longest edge ~ r^(1/2)).
