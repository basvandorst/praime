# Rational resonances of the column-variance profile: registered test (fork, 24 Dec 2026, 19:27-19:40 UTC)

Cell: primes p = 1 mod 4 in [300000, 400000), N = 3920, x_c = 346410. Odd squarefree k in [0.2, 5.5] x_c (K = 744102),
split by k mod 4. V(r) = mean over k in 1/24-octave bins of (S_k^2 - P_k)/P_k, S_k = sum_p (p/k).
Errors: 16 prime groups, 200 bootstrap resamples with baselines sum w_g^2 N_g. Files: PREDICTION.txt (registered
19:26:46 UTC before any computation), colsums.py/.log, analyze.py/.log, classsplit.log, profile_mod1.txt, profile_mod3.txt.

Resonance excess E(a/b) = V(bin of a/b) - mean V over bins at offsets +-3, +-4, +-5.

| a/b | k=1 mod 4: E, s.e. (V_bin) | k=3 mod 4: E, s.e. (V_bin) |
|---|---|---|
| 1/1 | +0.109 ± 0.074 (+0.335) | -0.145 ± 0.045 (-0.164) |
| 1/2 | +0.045 ± 0.085 (+0.039) | -0.036 ± 0.082 (+0.112) |
| 2/1 | +0.011 ± 0.030 (-0.032) | +0.074 ± 0.052 (+0.061) |
| 1/3 | +0.150 ± 0.118 (+0.192) | -0.139 ± 0.089 (-0.168) |
| 3/1 | -0.037 ± 0.030 (-0.072) | -0.003 ± 0.033 (+0.084) |
| 2/3 | -0.114 ± 0.068 (-0.256) | +0.022 ± 0.065 (+0.102) |
| 3/2 | -0.040 ± 0.057 (-0.136) | -0.024 ± 0.055 (-0.098) |
| 1/4 | -0.128 ± 0.127 (-0.130) | -0.085 ± 0.079 (-0.058) |
| 4/1 | -0.072 ± 0.029 (-0.018) | -0.093 ± 0.027 (-0.107) |
| 2/5 | -0.028 ± 0.064 (+0.038) | +0.090 ± 0.108 (+0.040) |
| 5/2 | +0.033 ± 0.030 (-0.020) | -0.076 ± 0.043 (-0.012) |
| 3/4 | -0.135 ± 0.057 (-0.222) | -0.091 ± 0.068 (-0.074) |
| 4/3 | -0.069 ± 0.056 (-0.119) | +0.005 ± 0.050 (-0.066) |

## Verdict (registered clauses)
- P1 (all 13 excesses positive for k = 1 mod 4, >= 10 at > 1 s.e.): FAIL. 5/13 positive, 1 at > 1 s.e. (1/1 at 1.5 s.e.).
- P2 (mod-4 suppression): E_1 > 2 s.e. nowhere, so the clause is void; at 1/1, E_3 = -0.145 < 0.5 E_1 holds trivially.
- P3 (1/a ordering): FAIL (E(1/4), E(2/3), E(3/4) negative at 1-2 s.e.; no ordering).
- Refutation clause (E(1/1) for k = 1 mod 4 not > 3 s.e.): TRIGGERED. The local-excess rational-resonance mechanism, as
  registered, is refuted. Alternative A (1/(ab)) also fails; alternative B (nothing but 1/1) is closest, but even 1/1 is
  not a local bump at the 1/24-octave scale: the k ~ p feature is wider than +-15 % in r.

## What the data show instead (unregistered, strong): a k mod 4 class split of the near field
V_1(r) - V_3(r) (k = 1 vs 3 mod 4), 1/6-octave means, bootstrap s.e.:

| r band | V_1 | V_3 | difference |
|---|---|---|---|
| [0.31, 0.36) | +0.152 | -0.170 | +0.322 ± 0.047 (6.8 s.e.) |
| [0.6, 0.72) | -0.182 | +0.053 | -0.235 ± 0.043 (5.5 s.e.) |
| [0.9, 1.1) | +0.351 | -0.093 | +0.444 ± 0.037 (12 s.e.) |
| [1.2, 2.0) dip | -0.100 | -0.051 | -0.049 ± 0.011 (4.6 s.e.) |
| [4, 5.5) excess | +0.108 | -0.053 | +0.161 ± 0.012 (14 s.e.) |

So the peak at k ~ p and the excess at 4-5.5 p belong to k = 1 mod 4 (even character chi_k, conductor k) and are absent
or reversed for k = 3 mod 4 (odd character, conductor 4k); the band 0.6-0.72 has the opposite sign split; the dip at
1.2-2 is present in both classes. This is the Z analogue of the conductor split: the near field is a property of the
conductor's parity (k vs 4k), consistent with loop 124's hint ("the 4.2-5.4 excess only for k = 1 mod 4") and with
Theorem 9's two conductors m, 4m per modulus (9ss). Register before use.

Labels: mechanism heuristic, refuted; class split computed (unregistered).
