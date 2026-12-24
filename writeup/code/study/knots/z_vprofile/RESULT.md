# Registered test of the universal column-variance profile V(r) (fork, scratch only, no git)

Registration: `PREDICTION.txt` (16:16 UTC, before any Legendre symbol of the test cells; two amendments before computation: x_c = sqrt(x1 x2) as in the training, and the correct 24 log-bins 0.02..9 after a first run with the wrong edges; both errors reported). Code `vprof.py` (column sums S_k, P_k for odd squarefree k <= 9 x_c; V per r-bin; k-spread s.e. as in the training and a 200-resample prime bootstrap; k/M control; k mod 4 split). Logs `c1.log`, `c2.log`, `c1_3mod4.log`; verdict `verdict.log`.

Cells: C1 = primes 1 mod 4 in [4000, 8000) (N = 230, x_c = 5657); C2 = [16000, 24000) (N = 407, x_c = 19596). Extra: C1' = primes 3 mod 4 in [4000, 8000) (N = 224).

## Verdict

| clause | C1 | C2 | result |
|---|---|---|---|
| (A) chi^2/24 vs pooled (k-spread s.e.) | 1.50 | 0.54 | pass (both < 2); with bootstrap s.e. 0.39, 0.21 |
| (B) dip 1.174-1.954 negative >= 2 s.e. | -0.085 (2.8 spread / 1.5 boot) | -0.115 (7.5 / 4.1) | pass with the training error definition; C1 fails at 2 s.e. with the bootstrap |
| (C) excess 4.194-6.977 positive >= 2 s.e. | +0.038 (2.1 / 1.3) | +0.049 (4.9 / 3.2) | pass with the training error definition; C1 fails with the bootstrap |
| (D) k/M control disagrees, chi^2/dof > 3 | 1.53 over 13 common bins | | FAIL: with the prime-bootstrap errors (3-5 times larger than the k-spread) the k/M binning is not distinguishable either |

Refutation clauses not triggered. C1 vs C2 directly in r-bins: chi^2/24 = 1.20.

Honest reading: the profile transfers to two fresh cells at a 3-4 times smaller and a similar prime size; the dip and the excess are there with the right sign and size in both (C2 strongly). The control (D) failed because the error definition of the training (spread over k) understates the error by a factor 2-4 when columns share the same primes: the prime bootstrap is the right error, and with it only C2 has power. The k/M bins of C1 and C2 do look different in sign at [1.2, 2.0) (C1 +0.02, C2 -0.14), consistent with H, but not at chi^2/dof > 3.

## Step 4: the class of p flips the sign (new, unregistered, 2.6 s.e.)

C1' (p = 3 mod 4, same range): dip bin 1.174-1.954 = +0.089 +- 0.034 (spread) / 0.058 (boot), opposite sign to the 1 mod 4 cells; excess bin 4.194-6.977 = -0.028 +- 0.017 / 0.029, also opposite. chi^2/24 vs pooled = 6.41 (vs C1: 2.34). Below r = 0.15 (orthogonality side) C1' is as negative as C1. So the near-field profile for r >= 1 looks class-odd in p: the k/p symbol for p = 3 mod 4 is (p/k) times (-1)^((k-1)/2), and the sign-flip suggests the dip/excess structure is carried by the k mod 4 split. The k mod 4 split within C2 (r >= 1): k = 1 mod 4 gives +0.31, -0.12, -0.14, -0.06, -0.07, +0.01, +0.22, +0.03, -0.08; k = 3 mod 4 gives -0.18, -0.14, -0.06, +0.05, +0.16, -0.02, -0.07, +0.01, +0.04 per bin from 0.911 to 9: the dip is common to both classes of k, the excess at 4.2-5.4 is in k = 1 mod 4 only. Needs its own registration (prediction: for p = 3 mod 4 cells the dip is positive and the 4.2-7 excess negative, i.e. V_3(r) = -V_1(r) for r >= 1 within errors).
