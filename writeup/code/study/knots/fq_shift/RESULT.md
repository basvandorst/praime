# fq_shift: the F_q[t] twin of KNOTS 10a (square-residue family at the self-dual degree)

Files: shift.py (exact enumeration per (q, n, d): column S_g(n), deterministic part B_g, counts; JSON per case),
hl.py (Hardy-Littlewood local-factor prediction of the own term), train.log / res_*.json (training), hl_train.log, hl_pred.log,
PREDICTION.txt + PREDICTION.sha (registered 21:47:03 UTC, before any enumeration of the three fresh cases), test.log, verdict.log.
Times: 21:40-22:11 UTC, 24 Dec 2026. Cross-check: ku(7,5,5) = -0.6828 equals the 9ee table.

## 1. Self-dual degree and the identity (proved)

The 2/q (Theorem 4) sits at d = n (equal at d = n+1 by Theorem 1): deg g = deg P, |g| = |P|, exactly as k ~ p in Z.
For monic P, g of degree n: (P/g) = ((P - g)/g), and when P - g = c h^2 (c in F_q^*, h monic, deg h <= J = (n-1)//2)
the symbol is (c/g) = chi2(c)^n: deterministic (0 mismatches against the Jacobi symbol in all 26 cases, 5.6e7 pairs).
More generally P mod g = c h^2 gives a deterministic symbol at any d <= n; at d = n+1 the residue is P itself, never a c-square,
so the family is EMPTY at d = n+1 although the pair term is identical there (Theorem 1): the self-dual value is not carried by the family.

Decomposition per column: V = (sum_g S_g^2 - D)/D = own + cross + rest, own = sum_g (B_g^2 - N_g)/D, cross = 2 sum_g B_g (S_g - B_g)/D.
Kernel units: ku = V q^n/(I_n - 1), f = 1 + ku (the self-dual excess of 9ee); own_ku = own q^n/(I_n - 1).

## 2. Training (q = 3, 5, 7; d = n-1, n, n+1), exact

| q | n | d | ku | f | own | cross | rest | own_ku | E N | HL own_pred (L=J+1) |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 3 | 3 | +0.429 | 1.429 | +0.382 | +0.088 | -0.353 | 1.47 | 2.22 | 0.461 |
| 3 | 4 | 4 | -0.588 | 0.412 | +0.101 | -0.616 | +0.390 | 0.48 | 1.56 | 0.158 |
| 3 | 5 | 5 | +0.319 | 1.319 | +0.279 | +0.107 | -0.324 | 1.44 | 5.11 | 0.326 |
| 3 | 6 | 6 | -0.524 | 0.476 | +0.145 | -0.551 | +0.324 | 0.92 | 4.05 | 0.162 |
| 5 | 3 | 3 | -0.449 | 0.551 | +0.293 | +0.040 | -0.475 | 0.94 | 7.60 | 0.437 |
| 5 | 4 | 4 | -0.883 | 0.117 | +0.197 | -0.825 | +0.417 | 0.83 | 5.66 | 0.220 |
| 5 | 5 | 5 | -0.403 | 0.597 | +0.236 | +0.069 | -0.385 | 1.18 | 24.75 | 0.257 |
| 7 | 3 | 3 | -0.652 | 0.348 | +0.303 | +0.010 | -0.525 | 0.94 | 15.62 | (0.39) |

d = n-1 (family of residues of degree < n-1 present, counts under-dispersed): own = +0.88, -0.15, +0.55, -0.07 (q=3, n=3..6), -0.16/+0.99 (q=5, n=4/5), -0.10 (q=7,n=4); d = n+1: own = cross = 0 exactly (family empty), V unchanged.
E N_sq = E N_ns exactly for odd n in every case (the substitution t -> e t, e a non-square, flips the class of c when n is odd): E[B] = 0 for odd n, proved.

## 3. Registered fresh cases: 11/11

| case | own | HL pred | dev | E N | pred | dev | cross | own_ku | f |
|---|---|---|---|---|---|---|---|---|---|
| (7,4,4) | 0.2216 | 0.2349 | -5.7 % | 11.67 | 11.75 | -0.7 % | -0.90 | 0.906 | 0.048 |
| (5,6,6) | 0.1635 | 0.1681 | -2.7 % | 20.43 | 20.48 | -0.3 % | -0.60 | 0.991 | 0.075 |
| (7,5,5) | 0.2259 | 0.2368 | -4.6 % | 68.37 | 68.47 | -0.1 % | +0.05 | 1.130 | 0.317 |

A (own within 15 %): 3/3. B (E N within 5 %): 3/3. C (cross < 0, even n): 2/2. D (own_ku > f): 3/3. Refutation not triggered.
HL model: density I_n/q^n times prod over irreducible Q, deg Q <= J+1, Q not dividing g, of (1 - (1 + chi_Q(-g) chi2(c)^{deg Q})/|Q|)/(1 - 1/|Q|);
own_pred = E_g[(sum_cl s_cl n_cl dens_cl)^2 - sum_cl n_cl dens_cl^2]/I_n. Cutoff sensitivity: a few % at q >= 5, up to 25 % at q = 3, n = 3.

## 4. Reading (labels)

- (proved) The twin of the square-shift family exists exactly at the self-dual degree d = n and nowhere above it.
- (derived, registered 6/6 on own and E N) Its own term is the F_q[t] Hardy-Littlewood count of irreducibles g + c h^2, within 3-6 % at q = 5, 7 (1/q corrections).
- (computed) Its size is O(1) in kernel units, own_ku = 0.83-1.47 across all cases, tending to about 1 as q grows (even n: E N^2/I_n ~ (q^{n/2}/n)^2 (n/q^n) = 1/n in V units, i.e. 1 kernel unit; odd n: the two classes of c are anticorrelated through the odd-degree local factors, E[B^2]/E N = 2.4-12.6, and the variance is again O(1) kernel units although E[B] = 0).
- (computed) It is NOT the self-dual excess: f = 2/q + ... is 0.05-0.6 for q >= 5 while own_ku ~ 1, and the cross term with the non-square residues cancels it (cross/own = -3 to -6 at even n; at odd n the cancellation sits in rest). Structural reason: at d = n the map P -> P mod g is a bijection from monic degree-n polynomials onto the residues mod g, so the complete sum over ALL monic degree-n polynomials is exactly 0 (orthogonality) and S_g = -(sum over reducibles): the F_q[t] self-dual point is the complete-sum regime (the Z integer-window value of 10d, +0.19/-0.108, is 0 here), and the primes' deterministic family is exactly balanced by the reducibles'. In Z the window [0.86, 1.14] x_c is a quarter period, which is why own_1 is 90 % of V_1 there and the cancellation only 50 %.
- (proved) Parity: the Z obstruction (k = 3 mod 4 has no square shifts) has no F_q[t] twin; its analogue is E[B] = 0 for odd n by the t -> e t symmetry, with full variance.
- Not done: the fourth-order (9yy) twin; closed forms of own in q; d = n+1 seen from the P side (g mod P = c h^2, the 10b b-ladder twin).
