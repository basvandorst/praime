# W7b LAWS_4b erratum (2026-12-17, before any degree-10 computation)
The torsion test registered in LAWS_4 (|angle - p/q| < 1e-9, q <= 4000, flat tolerance) was validated on degree 8 BEFORE
degree 10 was run (ratios4_8check.jsonl): it flags 18 of 30 degree-8 primes, against 6 with the LAWS_3 test, i.e. it has a
large chance rate (about 4000^2 x 0.6 x 2e-9 = 0.02 per zero pair). E5 is therefore tested with the LAWS_3 test instead:
eng.torsion_order(ratio, 4000, 1e-8) (|w^m - 1| < 1e-8 for some m <= 4000), still one character per Galois orbit.
The claim E5 itself is unchanged.
