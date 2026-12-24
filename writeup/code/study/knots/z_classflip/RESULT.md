# Class flip of the column-variance profile V(r): registered test at D1 = [8000,12000), D2 = [24000,32000)

Registered 16:20:57 UTC (PREDICTION.txt), computed afterwards (classflip.py, verdict.py; logs D1.log, D2.log, verdict.log, identity.log).

## Derivation (exact)
S_k^(c) = sum_{p = c mod 4} (k/p). With psi_k(p) = (p/k) and reciprocity, A_k = sum_p psi_k(p) = S1 + chi_4(k) S3, B_k = sum_p psi_k(p) chi_4(p) = S1 - chi_4(k) S3.
(I1) T1 + T3 = (1/2)[(A^2 - P) + (B^2 - P)]  exact (max deviation 0).
(I2) as registered ("T1 - T3 = A B") omitted the diagonal: correct is T1 - T3 = A B - (P1 - P3), exact (max deviation 0 after the correction). (C) holds with that correction.

## Verdict
| clause | D1 | D2 | verdict |
|---|---|---|---|
| (A) opposite signs V1/V3, dip bin | V1 -0.101+-0.019 (5.2 se), V3 +0.000+-0.023 | V1 -0.071+-0.012 (6.2 se), V3 -0.009+-0.011 | FAIL: V3 is zero, not opposite |
| (A) excess bin | V1 +0.058+-0.011, V3 +0.023+-0.011 | V1 +0.039+-0.007, V3 +0.019+-0.007 (2.8 se) | FAIL: same sign |
| (B) V1 + V3 = 0 on [1.174, 6.977), chi^2/7 | 8.3 | 15.2 | FAIL; refutation clause (> 4) triggered |
| (B) r < 0.153: both negative, equal | V1 -0.259 (5.3 se), V3 -0.294 (5.5 se); max pull 1.9 | -0.157 (5.5), -0.170 (6.2); max pull 2.6 (one bin) | pass |
| (C) identities | exact | exact | pass after correcting (I2) |

The class flip seen at [4000, 8000) (dip +0.089 +- 0.034 for p = 3 mod 4) does not replicate: at both fresh cells the 3 mod 4 column has NO dip (0.0 and -0.8 se) and a smaller excess of the same sign. The earlier value was a 2.6 se fluctuation with the k-spread error, i.e. about 1 se with the prime bootstrap.

## What the decomposition shows (computed, unregistered)
V_A (Kronecker character (./k), conductor k, over ALL cell primes) carries the structure: dip -0.084+-0.019 (D1), -0.081+-0.010 (D2); excess +0.077+-0.011, +0.040+-0.007; low r -0.36, -0.22.
V_B (twist by chi_4, conductor 4k) has none of it: dip -0.014+-0.019, +0.001+-0.010; excess +0.002+-0.010, +0.018+-0.007; low r -0.20, -0.11 (about half of V_A).
By k mod 4 the dip of V_A is the same for k = 1 and k = 3 mod 4 (-0.10/-0.07 at D1, -0.085/-0.077 at D2), so it does not depend on the parity of the character; the excess is larger for k = 1 mod 4 (+0.12/+0.07) than k = 3 mod 4 (+0.03/+0.01).
V_B(r) does not resemble V_A(4r) (no match bin by bin).
Reading: the dip and excess belong to the character of conductor k read over all primes near k/r; the 1 mod 4 class inherits them through V1 = (V_A + V_B)/2 + cross term, the 3 mod 4 class loses the dip because the cross term A B - (P1 - P3) is negative there (V1 - V3 = -0.13, -0.11 in the dip bins at D2 with 2.5-4.5 se): A and B are anticorrelated in the dip band.
