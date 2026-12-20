# W3b Chowla in characteristic 2: registered laws, round 1

Registered 2026-12-17 01:12 UTC. Data on disk at registration: train/ (C, L, S autocorrelations n = 2..22,
mu_18, mu_20), zt/ (int16 z files n = 14..22). No file for n >= 23 exists; nothing for n >= 23 has been computed.

## Notation
f runs over monic f in F2[t] of degree n (index = the n low coefficients). h runs over 0 < h, deg h < n.
C(n,h) = sum_f mu(f) mu(f+h).  N2(n,h) = #{f : f and f+h squarefree}.  C_L(n,h) = same with Liouville.
z(n,h) = C(n,h) / sqrt(2 N2(n,h)).  The 2 is exact bookkeeping: the pair {f, f+h} appears twice in C.
v_P(h) = P-adic valuation capped at 2. sigma: h(t) -> h(t+1) (C(n,h) = C(n,sigma h) exactly, so h-samples are
pairwise duplicated; tolerances use effective count K/2).
V(n,k) = sum_{deg h < k} C(n,h) (h = 0 included) = sum over intervals I (top n-k coefficients fixed) of M(I)^2.

Pipeline validation (done): sieve mu vs naive factoring, all monic f of degree <= 14, 0 mismatches; sum mu = 0
(n >= 2), sum lambda = 2^(n/2) (n even), -2^((n+1)/2) (n odd), irreducible counts = A001037, n = 2..22;
float32 FWHT (zmode) reproduces exact int64 FWHT statistics at n = 20..22 to 6 digits; pair sampler reproduces
FWHT C, N2 at n = 20, 21.

Code hashes (sha256):
chow.c 1751d7d8503145073f12bd1d6b5773d1cc7957a8bf581627ea05671aaed259eb
cross.c ae83351f0b70532421b58264b2babfd3b155051d76410f109d55441bda227417
verdict.py 21ab5cfd8c5de6f60eefa74a8f54f53e42c720f2a31ffe5c4302584d4b186b12
verdict_s.py d5a9dd37fd1c46b1cfd81e7602e1606d3ebc675ab89c06a135c0e3e672465244
run_eval.sh 745f6ad3c7e999bcb7bcd03497d169a1266262acdd95e4940aee90b0b455a58c
sclass.py ca91a637399a1458afd6077d592b2d1e82b657bf438776815cff11584f393ef0
pgl.py 09e80ccdecd4d91f0fa8de0e0258be520dc06801559513703a20d04340274514
lib.py c9b2b28ac63eb4c6ee70404ab5d7314b5b3b1c32f6e9217d3a89d97235cb840a
mined_check.py eeb526fa48e1ed2e7a077bbf86518bcb8147037d8e3c2fc570c479c57ab0bcf1
hayes.py 961baf2736fc5a0577a7b08e8a430483a007dc9d6a47a0acabf03bfadd743f27
hayes_pred.json 0ffdaf08820ff3fdefa3c3eaa3a8f873f7291d181aaf1e64a1275df5e04a9391
hlist_27.txt 1844fe909faa53e6426425225f591519b11fc85c01e99b14bbe0676de4746d35 (1200 h, seed 2027, 1 <= h < 2^27)

## Test protocol (fixed now)
Full: n = 23, 24, 25, 26 via `./run_eval.sh "23 24 25"` (all pairs with d = m - n in {1, 2}) then
`./run_eval.sh` style for n = 26 with crosses (24,26) Q = 7, 6 and (25,26) Q = 2, and (23,26) Q = 11 (Chowla and
Liouville where files exist; Liouville z files only for n <= 25 if disk forces it). Verdicts by verdict.py,
mined_check.py, sclass.py exactly as hashed. Sampled: `./chow 27 pair hlist_27.txt` -> verdict_s.py.
Disk rule may force deleting z files between steps; that changes nothing in the statistics.

## Theory-derived laws (random model + multiplicativity + symmetry; derivation before test)

V1 (diagonal variance). R(n) = sum_h C(n,h)^2 / sum_h 2 N2(n,h) satisfies |R(n) - 1| <= 2^(-n/4).
   Training: pass n = 14..22 (n = 13 fails; law stated for n >= 14). Values 0.9852 .. 1.0010.
V2 (Gaussian shape). Kurtosis of z(n,h) over h: |kurt - 3| <= 2^(-(n-8)/4). Training pass n = 14..22.
V3 (local P^2 | h structure fully carried by N2). For P = t and P = t^2+t+1 and each class v_P(h) in {0,1,>=2}:
   sum C^2 / sum 2 N2 over the class is within 2^(-n/4)/sqrt(c) of 1, c = class share (t: 1/2,1/4,1/4;
   t^2+t+1: 3/4, 3/16, 1/16). Training pass n = 14..22.
LV (Liouville variance). sum_h C_L(n,h)^2 / ((2^n - 1) 2^(n+1)) within 2^(-n/4) of 1. Training pass 14..22.
X (cross-degree law from multiplicativity). For P irreducible of degree d, the f = P g part of C(n+d, P h) equals
   sum over g with P not dividing g(g+h) of mu(g)mu(g+h), a sub-sum of C(n,h). Under the random model the
   correlation over h of z(n,h) with z(n+d, P h), within class v_P(h) = v, is, with q = 2^d,
   v = 0: (1 - 2/q) / ((1 - 2/q^2) sqrt q);  v = 1: (1 - 1/q) / sqrt((1 - 2/q^2)(1 - 1/q^2) q);
   v >= 2: 1 / ((1 + 1/q) sqrt q).   (P = t: 0, 1/sqrt 3 = 0.5774, sqrt 2/3 = 0.4714.)
   For Q = t(t+1) (pooled over h): the product of the two local factors, averaged over h.
   Tolerance |rho - pred| <= 2 * 2^(-n/4) * pred + 3 sqrt(2/K) (K = class size).
   Tested: P = t (n->n+1), t^2+t+1 and t(t+1) (n->n+2), t^3+t+1 (23->26). (P = t+1 and t^3+t^2+1 are sigma-images:
   identical numbers, not independent.) Training pass all classes n = 16..22 (one fail at n = 14, K = 8192).
XL (Liouville cross law). lambda is completely multiplicative, so C_L(n+d, P h) contains all of C_L(n,h):
   corr = 2^(-d/2) in every class, same tolerance form. Training pass.
M1 (no outright Chowla failure). max_h |z(n,h)| <= sqrt(2 n ln 2) + 1. Training pass 14..22 (max 5.60 at 19, 20).
   Equivalently max |C(n,h)| / 2^n -> 0 like 2^(-n/2) sqrt n.
E1 (exact). V(n,n-1) = 0 and V(n,n-2) = 2^(n-1) for every n >= 4. Training: exact n = 8..22.
   Reason (post hoc on data, a priori in form): top-2-coefficient classes form the cyclic group Z/4 (in characteristic 2,
   (1 + s)^2 = 1 + s^2 mod s^3), L(u, chi) = 1 + (1 + i^j) u, so |M_chi|^2 = 2^n for j = 1, 3 and 0 otherwise.
E2 (exact, Hayes characters). For m = 1..8 and n = 23..28 (where computed): V(n, n-m) equals the integer in
   hayes_pred.json (group-ring inversion of sum_f [top-m class of f] u^deg f; theorem-level identity, 105/105 exact on
   training). Values (m: n=23, 24, 25, 26): 3: 2097152, 12582912, 25165824, 33554432; 4: 4954112, 9594880, 25292800,
   39251968; 5: 3883008, 9218048, 23502848, 37236736; 6: 4202496, 8338432, 17330176, 38463488; 7: 7898112, 15136768,
   32604160, 72648704; 8: 5788160, 11170560, 22751040, 52175744.
   Second stage (lesson 1): any mismatch is recomputed with `./chow n classsum` (direct class sums, no FWHT).
S0 (symmetric random model, PGL2(F2)). For h fixed by sigma only, mean z^2 >= 1.8 (model: 2, terms f and f(t+1)
   coincide). Training 2.18 .. 2.65.

## Mined laws (fitted on training, honest prior: could fail)

LowDeg. V(n, floor(n/2)+1) > 2^(n-1) for each n = 23..26 (short intervals of length about sqrt of the range carry
   more Moebius variance than the random-sign value). Training 10/10 (n = 13..22).
T1 (4-sigma tail excess). Pooled over n = 23..26: #{|z| > 4} / Gaussian expectation in [1.1, 1.6]. Training pooled
   18..22: 1.323; 14..17: 1.365.
S1 (excess beyond the PGL2(F2) model). For h whose stabilizer in PGL2(F2) (acting on degree-n binary forms) is
   {1, sigma}, and separately {1, rho} (rho: t -> 1/t), pooled over n = 23..26: mean z^2 / mean m(h) in [1.05, 1.45],
   m(h) = 1 + sum over non-identity stabilizer elements of P(f(p) = 1 | pair squarefree) (p = preimage of infinity;
   1 for sigma; 1 if (t-p) || h, 2/3 if (t-p)^2 | h). Training pooled 18..22: 1.249 (sigma), 1.180 (rho).
S2 (squares). h = g^2 not fixed by any PGL2(F2) element, deg h >= n/2 + 1, pooled n = 23..26: mean z^2 in [1.03, 1.35].
   Training 18..22: 1.063 (pass); 16..19: 1.013 (FAIL). Weak candidate; included so the count is honest.

## Sampled replications at n = 27, 28 (1200 h, effective 600 in the tolerance)
V1s, V2s, M1s, Xs (P = t, classes v_t = 0,1,>=2, z(27,h) vs z(28,th)) with the tolerances in verdict_s.py:
V1: 2^(-n/4) + 3 sqrt(2/K); kurt: 2^(-(n-8)/4) + 3 sqrt(24/K); max|z| <= sqrt(2 ln K) + 1; X as above.

## Bookkeeping
Candidates tried before this file: about 24 (see final report); registered 14 laws (V1, V2, V3, LV, X, XL, M1, E1, E2,
S0, LowDeg, T1, S1, S2) + 4 sampled replications. Dead directions: congruences of C mod 8; Walsh and pairwise
quadratic-phase correlations of mu (max |hat mu| about 3.4 sqrt N, random); ANF sparsity (explained by t | f);
4-point sums over 2-flats (random); Moebius sums over fixed-derivative fibres A^2 + tB^2 (random); correlations of
z under h -> h+1, h+t, t h, h(t+1)*... reversal, complement (none beyond sigma).
