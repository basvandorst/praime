# W1b registration 6 (2026-12-16, exact time = mtime of LAWS_6.sha256). Zero-bias law transplanted to F3[t].

No F3 data of any kind has been computed in this run (the F3 counting program is not written yet).
This is a pure out-of-sample test of the mechanism behind Z1/Z2 in a field where it predicts something new.

Setting: monic irreducible P of degree n over F3. Classes a = P mod t^k with a(0) != 0: 2*3^(k-1) classes.
z_n(a) = (N_n(a) - mean)/sqrt(mean), corr = Pearson over classes (as in LAWS_4/5).
Even part z^e_n(a) = (z_n(a) + z_n(2a))/2, odd part z^o_n(a) = (z_n(a) - z_n(2a))/2 (2a = class of 2P = -P);
corr_e, corr_o = Pearson correlations of these parts (each over all classes).

Mechanism (derived from the F2 law): over F3 only the even characters (chi(2) = 1) have the trivial zero u = 1;
odd characters have none. For m < k the power sums of all nontrivial zeros (modulus sqrt 3) over the even
characters total N_m = -(3^(k-1) - 3^m), over the odd characters 0. Diagonal approximation:
  corr(n,n+m)   = N_m / (3^(m/2) D),    D   = sum_{j=2..k} 2*3^(j-2) (2j-3)   (all nontrivial zeros)
  corr_e(n,n+m) = N_m / (3^(m/2) D_e),  D_e = sum_{j=2..k} 2*3^(j-2) (j-2)    (even characters only)
  corr_o(n,n+m) = 0.
Predictions:
 k=5: full -0.0923 -0.0492 -0.0213 | even -0.2208 -0.1176 -0.0509 | odd 0 0 0   (lags 1,2,3)
 k=6: full -0.0712 -0.0401 -0.0214 | even -0.1626 -0.0915 -0.0488 | odd 0 0 0
 k=7: full -0.0575 -0.0329 -0.0185 | even -0.1277 -0.0731 -0.0412 | odd 0 0 0
(The naive transplant of the F2 formula without the odd/even split, -3^(-m/2)/dbar, would give about twice the
full-correlation values, e.g. -0.144 at k = 6, lag 1: the halving is the discriminating content.)

## Z3 test
Pairs: lag 1: n = 11..15 (with n+1); lag 2: n = 11..14; lag 3: n = 11..13. Pooled mean over the pairs.
Tolerance per cell: 3/sqrt(C * #pairs) + 0.01, C = number of classes (full) or half of it (even, odd parts).
Cells: 3 k x 3 lags x 3 parts = 27.
Pass = at least 22 of 27 cells within tolerance, AND all 3 full lag-1 cells, all 3 even lag-1 cells and all
3 odd lag-1 cells within tolerance.
Sanity gate before trusting any number (lesson 5): the program's irreducible counts I_3(n) must equal
(1/n) sum_{d|n} mu(d) 3^(n/d) for every n computed.
