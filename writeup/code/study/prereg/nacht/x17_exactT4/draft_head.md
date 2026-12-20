# X17 results: audit of hl7's T4 and a 3x faster T4 estimator

Work dir /home/bas/tien-experimenten/nacht/x17_exactT4. Registration: REG_x17_1.md (frozen 2026-12-18 00:02:12 UTC,
sha256 a9295095068ef96cc25febe7d25eac9ae1a89c74a72f63547b2563b5032a2e56 in REG_x17_1.sha256, read-only), written before
any production run (first production run started 00:04:25 UTC). Frozen files (read-only): hl17.c
(6ca9434e3e27415ad6d5ec671c943eb7a419f5b36deaf65edc70aaa217087b87), prod_queue.sh (85bb3b11...), ana17.py (2e3c38dc...).

## 1. Audit of hl7 (goal 1)

| check | method | result |
|---|---|---|
| C4p | quad precision via prime zeta (c4check.c): 0.307494878758893163972 | hl7 relative error -2.2e-8 (2^16) ... -9.6e-12 (2^24) ... -1.9e-12 (2^29); effect on T4 -2.2e-5 (2^16), -4.3e-6 (2^29) kappa units: negligible |
| TWO_C2 | same | correct to 1e-24 |
| normalisation C4p x tables vs TWO_C2^2 S(h)^2 (THEORY_x5 s.1) | rowcheck.c: independent long double row = S^2 (4 sum_k prod_p rho_p(2k)(Y-2k) - Y^2), with prod_{p>=5}(1-4/(p-2)^2) = 0.396880363836864021 in quad (no C4p, no A/B tables, no divisor expansion, no 3-adic passes) | 2^16: agrees to 2.2e-8 S^2Y^2 = exactly the C4p error. 2^26, 10 rows from j = 1 to 3.3e7: hl7 - check = -3.725e-12 S^2Y^2 = the C4p error (-3.724e-12) to within 1e-15 S^2Y^2 (val/rowcompare_67108864.txt). Rows are 1.4e-6..3.6e-5 of S^2Y^2, so the row code is exact to ~1e-9 of the signal |
| precision of tables / accumulation | same comparison | no float-type effect left: residual 1e-15 of S^2Y^2, times leverage sumS2W2/D (1e3 at 2^16, 2.3e6 at 2^29) = at most 2e-9 kappa |
| exact T4 vs sampled | all rows at 2^16..2^19 (hl17x exact mode) | old files z = +1.50, +1.04, -0.80, -0.08 |
| estimator bias | 40 independent seeds per x, K = 1024, vs exact | hl7 estimator: mean offset +0.0004, +0.0010, -0.0005, +0.0007 (each +- 0.0007..0.0009); se calibrated (true sd / mean se 0.92-1.05) |

