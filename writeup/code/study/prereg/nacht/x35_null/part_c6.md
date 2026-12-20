## Cycle 6: the control with logarithmic weights (registered 17:48:56, verdict 18:00:32): UNBIASED
The constant-weight control leaves out what exists only because Lambda carries log n: the three-point term with
log n on the doubled point (the lgamma form in hl29.c), the diagonal with log^2 weights, a density that falls like
1/log n. X34 describes its residual as a fraction of D, so these pieces deserved their own control.
Control: random sieve to z0 = 31, survivors thinned independently with probability w0/log(n+2) and weighted
max(log(n+2), w0): mean 2, density 1/log n, logarithmic weights, truncated HL exact in expectation
(E[sum E^2] = E[diag] + T3_g + T4 with T4 unweighted). hl29zl.c = hl29z.c with the original lgamma weight.
x = 2^18, 1500 realisations, exact regime:
    eps_null,log = +0.13 +- 0.17 percent of D (0.8 sd)   -> UNBIASED by the rule of cycle 1
    engine three-point term (lgamma form) minus the exact T3 of the control: 0.0000 percent of D
Gate at x = 1024 (20000 realisations): +0.06 +- 0.07. The thinning makes this control noisy (6.5 percent of D per
realisation), so the bound is 0.4 percent at 2.58 sd, against 0.1 for the constant-weight control; one x only.
