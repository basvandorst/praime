# W7a LAWS_4 (registered 2026-12-17 before any computation of X^4 + c, deg c = 9, at m >= 13)

Replication of Law R / corrected Bateman-Horn on new c and new m. Class tables s_c for all 512 c of degree 9 were learned by
test2.py at m = 10, 11, 12 (test2/tables_deg9.json, sha256 e60320b75242312b88a0e4850aee1f777f2fb0ed8d7ecc5b9427b6e25b21e1a5; LAWS_2 test). Test: m = 13, 14, 15, every h (exhaustive).
R6a every squarefree h^4 + c has mu = (-1)^m s_c(h mod b); squarefree iff residue admissible. PASS iff zero exceptions.
R6b no irreducible value in a class with (-1)^m s_c = +1. PASS iff zero.
R6c per m, sum_c I within 3*sqrt(8 P) + 0.01 P of P = sum_c naive * kappa_c(m), naive = 2^m pi_2(4m)/2^(4m) (C_F = 1),
    kappa_c(m) = 1 - (-1)^m <s_c>. PASS iff all 3 m inside. Also reported: sum_c I against sum_c naive (uncorrected).
R6d per kappa class with predicted total >= 1000 (pooled over m), I/(naive*kappa) within 1 +- (3 sqrt(8/P) + 0.01).
