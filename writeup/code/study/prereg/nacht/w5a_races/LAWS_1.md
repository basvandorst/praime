# W5a LAWS_1: prime races over F2[t] (registered 2026-12-17, before any test data exists)

Test data that does NOT exist at registration time: sieve counts at n = 25..32 (sieve.c, run after this file is
frozen) and group-ring exact counts at n = 33..120 (engine.py, run after this file is frozen).
Training: direct sieve counts n = 2..24, 34 moduli (moduli.txt: the 21 irreducibles of degree 2..6, W*cubic (49, 35),
t^2..t^6, (t+1)^2..(t+1)^4, W^2 = 21, t^2 W = 28, (t^3+t+1)^2 = 69, t^2(t+1) = 12), plus L-polynomial zeros.
Training validation already done: group ring (engine.py) = sieve for all 23,207 (modulus, n, class) cells, n <= 24.

Notation: pi(n;a) = number of monic irreducibles of degree n in class a mod m; E(n;a,b) = n (pi(n;a) - pi(n;b)) / 2^(n/2).
"a leads at n" means pi(n;a) > pi(n;b); a tie is never a correct leader prediction.

## R1 exact counts, two independent predictions
R1a: group-ring exact counts (exact32_pred.json, PRED_1.json R1) equal the sieve counts at n = 25..32 for every
coprime class of every modulus. Zero tolerance.
R1b: the zero formula (all L-zeros, double precision, lower-degree prime powers taken from the TRAINING sieve,
zeroformula.py -> PRED_1b.json) gives the same exact integers. Before rounding it is within 1e-6 of an integer
(training run: max 7.5e-9). Zero tolerance after rounding.

## R2 asymptotic leader law (zeros only, no lower-degree counts)
Lead(n;a,b) = F(n;a) - F(n;b), F(n;a) = -(1/|G|) Re sum_chi conj chi(a) sum_{|alpha| = sqrt2} (alpha/sqrt2)^n
- sum_{k | n, k >= 2} r_k(a)/|G| 2^(n/k - n/2), r_k(a) = #{c : c^k = a}. Predict sign(Lead) when |Lead| > B(n),
B(n) = sum_k (r_k(a)+r_k(b)) (Zmax+2) 2^(n/(2k) - n/2) + 2U/|G| 2^(-n/2) (Weil-type bound on neglected terms,
Zmax = max sqrt2-zeros per character, U = number of unit zeros). Otherwise abstain.
Claim: every non-abstained prediction in PRED_1.json R2 (n = 25..120, all pairs, all 34 moduli; 2,183,065 predictions)
is correct. Zero wrong allowed. Training n = 12..24: 0 wrong, max |E - Lead| / B = 0.28.
Secondary: abstention share at n = 113..120 is below 15 percent of non-tied pairs for every modulus of degree >= 3.

## R3 symmetry ties (exact)
Symmetry group found on training (maps a -> tau(a) y^n, tau a ring automorphism of F2[t]/m, y in G; searched all;
syms_train.json). It coincides with the PGL2(F2)-stabiliser of m acting by f -> (ct+d)^n f((at+b)/(ct+d)), plus the
effective map for t^2(t+1). Claim: every pair in a common orbit (PRED_1.json R3) ties exactly at every n = 25..120 (25,408 pair-cases).
Corollaries (checked on training, n >= 9):
 (a) m = t^2+t+1: for 3 not dividing n all three classes tie exactly; for 3 | n classes t and t+1 tie and class 1
     is strictly smaller (cube-term Chebyshev bias of size 2^(n/3)).
 (b) m = t^2, (t+1)^2, t^2(t+1): the two classes tie at every odd n; at every even n class 1 (the squares) is
     strictly smaller.

## R4 leading-order ties (LI failure)
For pairs with |Lead(n;a,b)| < 1e-9 that are not R3 orbit pairs (PRED_1.json R4; 16,819 cases at n = 25..120,
mostly golden quartic moduli and t^k, (t+1)^k), |E(n;a,b)| <= B(n). Training n = 12..24: 15,993 cases, 0 violations,
max ratio 0.098. Under LI such ties would have density 0.

## R5 all-torsion moduli: exactly periodic race
m = t^3, (t+1)^3 (all sqrt2-zeros = sqrt2 * 8th roots of unity, period 8) and t^4, (t+1)^4 (orders 4, 8, 24, period 24):
limit(n;a,b) = zero part + even-n square term (r5lim.py) is exactly periodic. Claim: for every n = 25..120 and pair with
limit != 0, sign(pi(n;a) - pi(n;b)) = sign(limit), no abstention (min |limit| = 0.707 for t^3, 0.25 for t^4).
Training n = 10..24: 0 failures in 546 cases.
Densities (per residue class of n, pos/tie/neg out of the period) are in r5_out.txt, e.g. t^3 pair 1 vs 1+t:
1/8 ahead, 3/8 behind, 4/8 leading-order tie; Rubinstein-Sarnak with LI would give 0.377 ahead, 0 ties.

## Not data-testable (stated)
R6: no zero of any character mod an irreducible of degree 2..6 is sqrt2 times a root of unity (order <= 2000, 1e-9);
|G| odd so the square term is absent and the long-run density is 1/2 for every non-orbit pair.

## Candidates
11 tried, 7 registered (R1a, R1b, R2, R3 with 2 corollaries, R4, R5). Rejected before registration: accidental-tie
law (5,674 non-leading exact ties at n <= 24), conditional (n mod r) symmetries (all trivial), LLL torus ranks for
degree >= 5 (double precision too low), tightened bound B/3 (not derived).

Frozen files and sha256: HASHES_1.txt.
