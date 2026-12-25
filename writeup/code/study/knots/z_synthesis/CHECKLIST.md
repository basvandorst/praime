# CHECKLIST: every number in LEGENDRE_PROFILE_25DEC.md and its source

Source = section of KNOTS_23DEC.md unless noted. "FF" = z_farfield/RESULT.md section 4–5; "TH" = referee_100/THEOREM.md.

## Section 1 (In short)
- r in [0.25, 9], five octaves; peaks r = 1 (class 1), 1/2 and 3 (class 3); dip [1.26, 2]; bumps r = 5, 7: 10m, 10b
- sieve level 31, n not a square, delta = P/J: 10m
- 62/62 at [1.05e6, 1.2e6): 10m
- 61/62 within 2 s.e. at [2.4e6, 2.6e6): 10n

## Section 2 (Proposition)
- h/x_c between 0.08 and 0.33: FF §4
- bins 0.25·2^(j/6), j = 0..30: FF §4
- class-1 peak +0.10 to +0.13 in [1, 1.12), +0.42 to +0.46 inside W: FF §4 (10n: +0.10 / +0.46)
- 3.5e5 <= x_c <= 2.5e6: FF §5, TH
- jackknife s.e. 0.02–0.05 per bin at 2500 moduli: FF §4
- eps_sys <= 0.01 average, <= 0.02 in a band of three bins, <= 0.01|V| at peak: FF §5
- |E| <= 0.065: 10n, FF §4
- mean residual -0.0015 ± 0.0070, +0.0012 ± 0.0066: 10n

## Section 3 (Chain)
- 10a: own_1 0.310 vs 0.309; "about 1 %"; 8/10: 10a
- 10b: +0.201 ± 0.040; +0.290 ± 0.072; +0.116 ± 0.056; 11/13; 7/11: 10b, 10b addendum loop 156
- 10c: 6/6; 25/25 worst 6 %; 64/80: 10c, 10c addendum loop 162
- 10d: rho = prod q/(q+1); 28/28; 6/6 within 3 %; (4/k) sum X^2 = P + chi(-1) C_k - 2P^2/k; 0.0753 vs 0.0758: 10d
- 10e addendum: 0.32–0.34; +0.685 (a = 0.1), -0.334 (a = 2); 64/64; V_int(L) = -1: 10e addendum loop 165
- 10f: Delta_ro -6.36 ± 0.41, -6.72 ± 0.36; 18/19: 10f
- 10g: formula; 7/7; Delta_499 -9.25 / -9.13: 10g
- 10h: v <= 12; +0.330 ± 0.019 vs +0.2825 ± 0.017; 3/3: 10h
- 10j: c_4 rule (v = 4, 12 nonzero; 8, 9 zero); corr 0.9956; +0.287 ± 0.016 vs +0.2659 ± 0.0123; 5/5: 10j
- loop 173: G = 0.1547; 0.159 ± 0.003, 0.1555 ± 0.005, 0.1495 ± 0.006; 3/5: 10j addendum loop 173
- 10i: 45/51; 21/28; ladder 7 -> 31; pair correlation at most 2 %; 18/20 at x_c = 420000: 10i, addenda loops 170, 172
- 10l: x_c = 560000; 66/66; ratios 1.031, 1.045, 1.057, 1.060, 1.039, 1.099 vs 1.030, 1.045, 1.058, 1.064, 1.041, 1.100; 2.5 %, 3 %: 10l (second copy, 01:38 UTC)
- 10m: 31/31 each class; chi2/dof 0.22, 0.15; +0.266 / +0.256; +0.160 / +0.155; +0.207 / +0.207; 8/10 within 0.03: 10l first copy (01:37 UTC) and 10m (01:47 UTC)
- 10k: 0.8 %; 0.2 %; 0.2813 vs 0.2806; -0.0735 vs -0.0746 ± 0.016; 10 %; 5/6: 10k
- 10n: 61/62; chi2/dof 0.58, 0.89; mean |E| 0.022, 0.025; max 0.060, 0.065; error max(2 se_k, 0.025 + 10 %|V|); 45/62: 10n
- loops 177–178: +0.021 ± 0.011 (four cells); < 0.0005; -0.006 ± 0.011; +0.011 ± 0.007; 4/5: addenda loops 177, 178
- 9vv: plateaus -1, -1, 0; 17/17: 9vv
- 9ww: dual-square part zero to 1e-3; 7/8; 18–22 s.e.: 9ww
- 9yy: 0.49 ± 0.08, 0.51 ± 0.08; ± 0.15 scatter; 2/3; 3–6x, 40–230x; 0.78, 0.75, 1.87; 11/13: 9yy, 9yy addendum loop 160, 10c addendum loop 162 (the cell values)
- 9xx: Pi(3,5;4) formula; -q^2/(q^2-1); 8/8 at q = 7, 11, 13: 9xx
- 10e: 11/11; 73 % survives: 10e, 10e addendum loop 165

## Section 4 (table)
- all tallies as in section 3; 9ww far band [7, 9) 2.7 s.e.: 9ww; 10a few-percent Poisson treatment: 10a

## Section 5 (classical / ours)
- all citations and the classification: prior-art gate loop 158 (after 10c addendum loop 157)

## Section 6 (open)
- +1 %, mean +0.89 %, exact -0.011 vs model +0.001 at L: 10l (second copy) and the 10m second copy (01:54 UTC)
- own_ro deficit -0.05, -0.04, -0.09, -0.06: 10i addendum loop 172 (fork report values; the note itself quotes "-0.04 to -0.09")
- c(24) = 0.05, 0.09, 0.13; +0.065, +0.041, +0.108 at V = 64: 10j addendum loop 173
- 113/7 ratios within 1 %; z = 7 fails wide windows by -0.14: 10l; 10i addendum loop 170 and TH
- 9 x_c conductor bound, o(sqrt P): TH
- duplicate headings, P = 5420, J = 11450, times 01:37, 01:38, 01:47, 01:54: KNOTS lines 1306, 1314, 1320, 1327

## Disagreements noted
- Two sections numbered 10l and two numbered 10m (section 6 of the note).
- own_ro deficit per window: the KNOTS addendum (loop 172) gives the range -0.04 to -0.09; the per-window split (-0.05, -0.04, -0.09, -0.06) is from the fork's report in the conversation and is in z_paircorr/RESULT.md; both are quoted in section 6.
