# gapH35 report (fork; loops 383-388; 12:12-12:37 UTC; scratch only, no git)

Task: how far the zeta-function mechanism of section 55 reaches for windows defined over an intermediate field F_{2^d}.

Theorem (field of definition; (a), (b), (d) proved from classical theorems, B computed): for G with non-constant
coefficients in F_{2^d} (d minimal over the affine orbit x -> lambda x + a), the window parity over F_{2^{dj}} is a
linear recurrence in j of order B (a geometric invariant of the window's shape); determining it needs the counts
for j <= 2B, so C_zeta(d, r) = 2^{2Bd} + O(B^3 log r) against enumeration 2^r: the zeta route wins iff r > 2Bd.
Galois descent to F_2 adds nothing (conjugate windows have equal parity). Density of windows with field of
definition F_{2^d} among those over F_{2^r}: 2^{(d - r)(n - k)}.

Data (q = 2, n = 6, k = 1): see DERIVATION.md section 2. Spec C (x^6 + x^5 + zeta x + 1, genuinely over F_4: no
affine image in F_2 among 4032 maps) computed to j = 11 (r = 22, 4.2 M elements, 674 s): Berlekamp-Massey order
6 and still rising, no constrained Weil-factor fit of degree <= 9: B >= 6, the recurrence needs > 11 base terms,
i.e. more than the cost of enumerating the window itself. Spec D similar (B >= 5 at 9 terms). Spec A
(x^6 + zeta x + 1) has order 2: it is affine-equivalent to section 55's x^6 + x + 1 window (lambda^5 = zeta), so
its field of definition is F_2; over F_4 and F_8 it reproduces section 55's closed forms exactly (r = 2..18).

Registered (PREDICTION.txt, sha 65a6e192..., 12:34:35 UTC, before the runs at j = 7, 8, 9): spec A N(j) = 131068,
524284, 2097148 and PP = 0, bad = 0 at j = 7, 8, 9: measured identical, 3/3 (the verify script's own N_pred
column carried the uncorrected off-by-one formula; the registered text has the corrected values).

Crossover: d = 1: r > 10-12 (passed in section 55); d = 2: r > 24 with a 2^24 precomputation (not reached: the
largest window we enumerated, r = 22, cost the same as one base term); d = 3: r > 36; generic d = r: never.

Dictionary: Z has no base change; PP(2^r, 2^r + 100] for r = 2..60 has Berlekamp-Massey profile 1,1,2,2,...,30
(no bounded-order recurrence) and mean 100/(r ln 2) -> 0. No Z-side 'field of definition' of a window.

Observation (outside scope): at r = 12 and 18 the spec C and D windows have identical (N, PP) for zeta of order 3
and of order 7 (all 8 choices), but not at r = 6. Unexplained.

Files: DERIVATION.md, lib35.py, run35.py, chunk35.py, bm35.py, purefit.py, purefit2.py, pick.py, zdep.py, zdep12.py,
specA.py, specA3.py, equiv.py, ztest.py, PREDICTION.txt, PREDICTION.sha, seq_d2_{A,C,D}.json, seq_d3_{A,C,F}.json,
part_d2_C_{10,11}.json, verify_A.txt. Clock 12:37 UTC.
