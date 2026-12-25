# z_dip3: the ladder of the coherent remainder R (level 7 -> primes), both classes

Status: analysis from the existing decomposition data of z_roughladder (decomp_A/B_levels.json, decomp_A/B_prime.json,
read via ladder_meas.py); the planned decomp2.py run (split of R by rough part) and the registration on x_c = 880000 were
BLOCKED by the auto-mode safety check (every execute action refused for the rest of this fork). Nothing registered.

## 1. The brief's route (per-pair HL/CRT couplings through q | cc') cannot produce R  [derived]
In the CRT model E_k[(cc'/k) 1_{n sieved} 1_{n' sieved}] factorises over primes: a prime q | cc'/gcd^2 contributes
E[(k/q) 1_{k != -c''m'^2}] = -(-c''/q)/q if q <= z and 0 if q > z; so at level z only pairs whose core ratio is z-smooth
have a nonzero mean. At level 7 these are pairs with the SAME rough part (cores rho s, rho s' with s, s' 7-smooth, incl. s' = -s),
and in class 1 the (c, -c) pairs have symbol (-1/k) = +1: the model gives R_same(7) > 0 of order sum_c N_c N_{-c} ~ D_ro ~ +1.2
and R_diff(7) = 0, against the measured R(7) = -1.05 (class 1, a = 1). Wrong sign: refuted without a run.
Reason: CRT equidistribution of k mod nn' needs nn' << the k-range; the rough cores reach a k/8, comparable to k. R is the
Polya-Vinogradov / Gauss-expansion cancellation (S_total(k) = O(sqrt k log k) for EVERY k), a within-k constraint that per-pair
means do not see. The 'uniform-fraction rule' (1.059) and any q | cc' coupling product are the wrong objects for R's ladder.

## 2. The right derivation: the exact identity  [proved identity; inputs derived]
T := E[S_z^2 - J_z] = osm + D_ro + C_R + R + C_X + XR  (exact, by definition of the pieces). T is the sieved-integer column
variance, exact at every level by the 10d dual-square formula; osm is 10l (66/66); D_ro is the 10l extension (20/20, class 1).
Hence  R + XR = T - osm - D_ro - C  is derived at every level, and the ladder of R + XR follows.
Delta-units P E[.]/J^2, cell A, levels 7 / 31 / 113 / 499 / primes:

class 1, a = 1:  T 0.163 0.168 0.173 0.142 0.149 | osm 1.039 1.104 1.111 1.108 1.109 | D_ro 1.192 1.285 1.297 1.297 1.296
  C_R+C_X -0.043 -0.057 -0.076 -0.100 -0.083 | derived R+XR -2.025 -2.164 -2.159 -2.163 -2.173  (ratio 1.073 to the primes)
  measured R -1.047 -> -1.109 (1.060), XR -0.979 -> -1.063 (1.085): the split R : XR stays 0.935 -> 0.958 (2 % drift).
  So R's own ladder = (derived R+XR ladder) x (a split that drifts 2 %): 1.07 +- 0.02 against measured 1.06-1.09.
class 1, a = 0.3: derived R+XR -1.533 -> -1.615 (1.053); measured R 1.045, XR 1.069.
class 1, a = 2:   derived R+XR -2.629 -> -2.829 (1.076); measured R 1.098, XR 1.064.
cell B, class 1, a = 1: derived R+XR -1.846 -> -1.983 (1.074); measured R 1.092, XR 1.046 (B's level-7 C is the -0.17 sample artefact).

class 3 (XR ~ 0 at a <= 1, C ~ 0): R = T - osm - D_ro - C - XR directly.
  a = 1:   T -0.144 -> -0.169 (dT -0.025), osm 0.054 -> 0.062 (-0.008), D_ro -0.111 -> -0.102 (-0.009):
           derived R -0.087 -> -0.123, ratio 1.41; measured -0.087 -> -0.123 (identity, exact).
  a = 0.3: dT -0.043, d(osm) -0.007, d(D_ro) -0.007: R -0.097 -> -0.153, ratio 1.58.
  Reading: the class-3 'steep ladder' (1.4-1.6 on A, 1.23-1.32 on B) is 60 % the level dependence of the exact sieved total T(z)
  and 40 % the derived 10l pieces. The class-3 dip physics is the z-dependence of V_int(z) of the sieved reference (10d, exact)
  on top of the same-core terms (10l). No per-pair coupling is involved; nothing empirical remains in class 3's R ladder beyond
  the inputs already derived (T exact, osm and D_ro derived).

## 3. What a registered test would be (NOT run: blocked)
Cell x_c = 880000, every 8th k, both classes, windows a = 0.3, 1, 2, L. Integer levels first (no prime symbol): T(z), osm(z),
D_ro(z), C(z) for z = 7, 31, 113, 499 from decomp.py. Register: (a) R + XR at each level equals T - osm - D_ro - C (identity:
a code check, 0 tolerance); (b) for the primes, R_p + XR_p = V_p^pred - osm_p - D_ro,p - C_p with V_p^pred = delta V_31 (10m),
osm_p = osm(31) x 10l prime/31 ratio, D_ro,p = D_ro(31) x 1.008, within max(2 se, 0.03); (c) class-1 split constancy:
R_p/R_7 and XR_p/XR_7 within 3 % of each other; (d) class 3: R_p/R_7 = [T_p - osm_p - D_ro,p]/[T_7 - osm_7 - D_ro,7]
within 5 %, with T_p from the 10m rule. Then run decomp.py in prime mode and verdict.

## 4. Structural test proposed (decomp2.py written, not run)
decomp2.py = decomp.py + bincount by rough part: R_same (same rough part, different |core|) and R_diff = R - R_same.
Prediction from section 1: R_diff carries R (R_same(7) > 0 small in class 1, R_diff(7) ~ -1.5 to -2), confirming that R is the
Gauss-expansion cancellation, not a family-pair effect.

Labels: section 1 derived (sign argument); section 2 proved identity with derived inputs, numbers computed from existing data;
sections 3-4 proposed, not registered. Files: ladder_meas.py (ran), decomp2.py (not run), this note.
