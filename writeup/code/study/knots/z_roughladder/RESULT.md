# z_roughladder: the rough ladder (own_ro and X) by exact HL pair sums over ALL cores

Registered: PREDICTION.txt (sha in PREDICTION.sha, written 02:38 UTC 25 Dec 2026, before any Legendre symbol of a prime of the
fresh cell x_c = 760000 was computed). Scripts: decomp.py (decomposition by core structure, integer levels 7/31/113/499 and
primes), hlpairs.py (HL pair sums, all squarefree cores, squares excluded), compare.py, register.py, verdict.py.
Training cell A: x_c = 350000 (every 2nd k); fresh cell B: x_c = 760000 (every 8th k); windows a = 0.3, 1.0, 2.0, L; both classes.
Units: delta E[.]/J = P E[.]/J^2 as in z_paircorr/ladder.py.

## 1. Decomposition (exact identity, measured)
own_ro = D_ro + C_R + R,  X = C_X + XR, with D_ro = sum over rough cores c of E[S_c^2 - J_c] (same-core pairs), C = pairs whose
cores differ by exactly one prime q in 11..199 (2 sum_c0 S_c0 S_{q c0}), R / XR the rest (non-absorbed pairs, coherent).
Sizes (class 1, a = 1, primes): D_ro = +1.40, C_R ~ 0, R = -1.24, own_ro = +0.08; X = -0.87 almost all XR.
So the rough own term is a large positive same-core mass cancelled by a coherent remainder of equal size.

## 2. Derived: the same-core mass D_ro at every level and for the primes (HL pair sum, no constant)
The 10l pair machinery extended to all squarefree cores (same-core pairs ~ 13 N), local factors k-averaged with the rules of 10l
plus: q | c and q | c' -> (1-b) q^2/(q-1)^2 (sieved) or (1-b); q | one core only -> the coupled factor (sieved) or 0 (unsieved:
complete periods in k). Perfect squares excluded from the element list (the references exclude them; their symbol is 1, not an
average) - with squares included the model is 0.8 % high in class 1 and the smooth-core model changes by 1.2 %.
Fresh cell, class 1: 20/20 clauses, |model/meas - 1| <= 0.8 % at levels 7, 31, 113, prime, all windows (1.6 % at level 499, L).
Class 3: level 7 meas - model = -0.0105, -0.0109, -0.0114, -0.0100 (registered band [-0.016, -0.004]: 4/4, the level-7 class-3
offset is stable and unexplained); levels 113, 499, prime within 0.003 (12/12); level 31 +0.004 to +0.005 (4 fails at tolerance 0.004).
D_sm (same-core smooth): fresh cell within 1.3 % (class 1), within 0.001 (class 3); the registered band "model 0.5-2 % low"
(from training) was wrong in direction: 6/20, the model is 0.1-1.3 % high instead.

## 3. The coherent remainders: generic ladder rule
Rule (derived under uniform fractions: P(q | m) = 1/q per side, same-residue share 1/q): factor per prime
F(q) = (1-1/q)^2[(1-1/q) g + sr/q] + 2(1/q)(1-1/q) one + both/q^2, g = (1-2a)/N2, sr = (1-a)/N2, one = (1-a-b)/(N2(1-b)),
both = 1/N2; product 7 -> 31: 1.0464, -> 113: 1.0564, -> primes: 1.0593.
Fresh cell class 1: R_prime/R_7 = 1.082, 1.092, 1.105 (a = 0.3, 1, 2; registered band [1.02, 1.12]: 3/3), XR_prime/XR_7 = 0.96, 1.046,
1.060, 1.099 (3/4). Training: R 1.045-1.10, XR 1.06-1.10. The rule gives about two thirds of the growth; the measured factor is
1.08-1.10 (empirical). Class 3: R_prime/R_7 = 1.23, 1.32 (registered [1.25, 1.75]: 1/2); the generic rule fails in class 3 as
registered (control): the class-3 remainder grows 25-60 % from level 7 to the primes. Not derived.

## 4. Coupled terms
Model: C_X(prime) = -0.020 to -0.023 (class 1, a <= 2), C_R(prime) = +0.003; fresh cell measured C_X(prime) - C_X(7) = -0.036,
-0.036, -0.034 (sign 3/3; se 0.04). The level-7 measured C is not zero: it is the k-sample's character imbalance
(mean of (k/q) over the sample, sd 1/sqrt(n_k)) times the pair mass, -0.05 to -0.10 at the fresh cell (2.4 se), the same for all
windows and levels of one sample.

## 5. Full prediction of own_ro and X on the primes (class 1)
Registered pred = D_model + C_model + R_7 G: X within tolerance 4/4 (diff -0.08 to -0.16, 1-1.3 se, all negative); own_ro 0/4
(meas - pred = -0.09, -0.13, -0.16, -0.19). Post-hoc (not registered): carrying the level-7 measured C (the sample artefact) with
the remainder, pred' = D_model + C_model + (C_7 + R_7) G, gives X within 0.02, 0.000, 0.008, 0.07 (0.0-0.6 se) and own_ro
-0.034, -0.047, -0.059, -0.094 (1.0-1.3 se, all negative, growing with the window): the registered own_ro miss is three quarters
sample artefact and one quarter the remainder growing by 1.09 instead of 1.059. posthoc_B.txt.

## Labels
Derived + registered (fresh cell 20/20 class 1, 16/20 class 3): the same-core rough mass D_ro at every sieve level and for the primes.
Derived rule, registered, two thirds right: the coherent remainders' ladder (1.059 vs measured 1.08-1.10, class 1).
Refuted as registered: D_sm direction band; own_ro full prediction without the sample artefact.
Open: the remainder factor (1.09, class 1), the class-3 remainder growth (1.2-1.6), the class-3 level-7 offset -0.010 in D_ro.
Tally 76/100 registered clauses; refutation triggers: none fired (A1 0 fails, C 1 fail, D3 0 fails; E 1 fail = class-3 growth
band too narrow at a = 0.3: 1.23).
Written 02:41 UTC
