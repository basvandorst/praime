# W7a LAWS_1 (registered 2026-12-17, before any test-range computation)

Setting: F(X) in F2[t][X], g (= h) monic of degree m in F2[t], all 2^m values enumerated (exhaustive, no sampling).
eps(f) := (-1)^deg f * mu(f) for squarefree f (Swan sign). Training = everything computed so far (N = deg F(g) <= 30,
plus X^4+c at m <= 7, X^8+c at m <= 4, X^12+c at m = 2, X^6+c at m <= 5, X^2+c at m <= 15, separable family N <= 30).
Naive Bateman-Horn: pred = C_F * 2^m * pi_2(N)/2^N, C_F = prod over irreducible P, deg P <= 14, of (1-omega_F(P)/|P|)/(1-1/|P|).
Truncation: |contribution of degree 14| <= 1.1e-3 in log C, tail (d > 14) bounded by 0.004 relative (stated term).
For purely inseparable F (X^(2^j) + c) omega = 1 for every P, so C_F = 1 exactly.

Frozen inputs: x4_tables.json sha256 b2cae02a09abdad25409335bc585c02a4e452e078031e76b2ce547c2e150fddb
               predictions_1.json sha256 6ef313cb4a5f36382f24ea4eaa920122fbac194e540cb858fa31717bc2fd8d29
(the json holds every numeric prediction below, cell by cell).

Count tolerance (per cell): |I - pred| <= 3*sqrt(2*pred) + 0.004*pred + 2 (variance inflation w = 2 > training mean 0.77,
clustering of irreducible values in orbits). Aggregate tolerance per m: |sum I - sum pred| <= 3*sqrt(8*sum pred) + 0.01*sum pred
(equivalent c's give identical counts, factor 8 covers c -> c+u^4 and t -> t+1 copies).

## Law R (residue law for h^4 + c): the correction is a character of h mod b, times (-1)^deg h
For c in F2[t] non-square, write c = a^2 + t b^2 (so c' = b^2). For monic h of degree m:
  R1  h^4 + c is squarefree iff gcd(h^4+c, b) = 1, and then mu(h^4+c) = (-1)^m * s_c(h mod b),
      with s_c the table in x4_tables.json (learned at m = 6, 7; consistent at m = 5 for all 240 c).
      Test: all 240 non-square c with deg c <= 7, m = 8..15, every value. PASS iff zero exceptions.
  R2  exact sums: #squarefree = adm_c * 2^(m - deg b), sum_h mu(h^4+c) = (-1)^m 2^(m - deg b) * sum_r s_c(r). 1920 cells, all exact.
  R3  no irreducible h^4 + c lies in a class with (-1)^m s_c(h mod b) = +1 (zero exceptions).
  R4  corrected Bateman-Horn: I = naive * kappa, kappa_c(m) = 1 - (-1)^m <s_c> (<s_c> = mean over admissible residues),
      kappa in [0, 2]; forced cases kappa = 0 (never irreducible) or 2. Per-cell tolerance above, PASS iff <= 19 of 1920
      cells (1 percent) miss AND each of the 8 per-m aggregates is within the aggregate tolerance.
      (Contrast: naive BH would predict I = naive in every cell.)

## Law B (R applied to compositions H(X)^4 + c, out-of-sample polynomials never computed in the test range)
  B8   X^8 + c  = (X^2)^4 + c, m = 4..7: sum mu and #squarefree exactly as in predictions_1.json (s_c on h^2 mod b, sign +1).
       Counts: I = naive * (1 - sum_mu/S) per m aggregate within the aggregate tolerance. Includes CCG's X^8 + t^3
       (c = 8: s = +1 forced, predicted I = 0 for every m).
  B12  X^12 + c = (X^3)^4 + c, m = 3..5: exact sum mu, #squarefree (s_c on h^3 mod b, sign (-1)^(3m)).
  B16  X^16 + c = (X^4)^4 + c, m = 2..3: exact sum mu, #squarefree.
  PASS iff every cell exact (B8 counts: aggregate clause).

## Law C (X^6 + c, c not a cube; c in {2,3,6,7,9,a,b,c,d,e} hex), m = 6..10
  c in {2,3}: every squarefree value has eps = (-1)^(m(m+1)/2).
  c = 6: sum eps = 0 at even m; eps = (-1)^(m(m+1)/2) for every value at odd m.
  c = 7: sum eps = 0 at even m; eps = (-1)^(m(m-1)/2) for every value at odd m.
  c in {9,a,b,c,d,e}: sum eps = 0 exactly.
  Forced cells with eps = +1 (N = 6m even, so mu = +1): I = 0.  PASS iff all 50 cells exact.

## Law D (X^2 + c, exact Moebius sums), sum over monic h of degree m of mu(h^2 + c)
  D1  c = t^3 and c = t^3+t (8, a): sum = -2^(m/3) if 3 | m, else 0; m = 16..24 (18 cells).
  D2  c = t: sum = 0 for m = 17, 20, 23.
  D3  c = t^5: sum = 0 for m = 16, 19, 22.
  PASS iff every cell exact.

## Law E (separable F: the naive constant is right, no parity correction)
  F01 X^2+t, F03 X^2+t^3, F06 X^2+X+t^3+t^2+1, F07 X^2+tX+1, F09 X^2+tX+t^3+t+1, F25 X^2+(t^2+t)X+1 at m = 16..22;
  F10 X^3+t, F12 X^3+X+t^2+t+1, F13 X^3+tX+1, F15 X^3+t^2, F22 X^3+tX^2+t^2+t+1, F23 X^3+t^3+t+1 at m = 11..20.
  (F01, F03 are inseparable but D-type sums make the correction < 2^-5 relative; F07~F08, F10~F11, F12~F14 duplicates dropped.)
  E1 per cell |I - naive| within the per-cell tolerance: PASS iff <= 3 of 102 cells miss.
  E2 aggregate sum I / sum naive over all 102 cells in [0.98, 1.02].
  E3 (exploratory) F17 X^4+X^3+t^2+t+1, m = 8..13: mean eps > 0 in every cell (training: +0.73, +0.08, +0.56, +0.26).

Truncation/other: all computations exhaustive; no seeds. Degree cap N <= 63 (64-bit engine).
