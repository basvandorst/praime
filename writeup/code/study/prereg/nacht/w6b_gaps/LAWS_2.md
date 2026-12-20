# W6b LAWS_2: carry depth of straddled boundaries (stage 2, test degree n = 29 only)

Registered 2026-12-17 UTC after stage 1 (n = 25..28) was evaluated. Stage degrees are disjoint:
stage 2 tests only n = 29, which has not been computed (no test_29*/wtest_29* file exists at registration).
Training for the new law: n = 20..24 (wtrain_*.txt). Data will be produced by `./win 29 > wtest_29.txt`
(frozen win.c) and `./irr 29 > test_29.txt` (frozen irr.c, unchanged from stage 1).
Frozen inputs: pred2/frozen.sha256 (hash in LAWS_2.sha256).

## New law G (HL on structured windows; idea from the unaligned-window decomposition)
A window of length H = 2^k at offset s (0 < s < 2^k), W_m = [m 2^k + s, (m+1) 2^k + s), is the top piece
of block m plus the bottom piece of block m+1. All pair XORs inside W_m are fixed by (k, s, r) with r = number
of trailing ones of m (the depth of the carry crossed): inside pieces u XOR u', v XOR v' (deg < k); across
pieces h0 XOR u XOR v with h0 = t^k (1 + t + ... + t^r). Hence the HL variance is an exact finite sum:
  V(k,s,r) = H rho (1 - rho) + rho^2 sum_{i != j in W} (S(y_i XOR y_j) - 1)     (win_tables.txt, stab2.c).
Prediction: shallow crossings (r = 0, both pieces inside one aligned 2^(k+1) block, h0 = t^k) are closest to
aligned windows; deeper carries raise the variance, saturating near sum/H = -k (aligned: -(k+1)), with small
arithmetic wiggles from the factorization of 1 + t + ... + t^r. Example n = 29, k = 8, s = 128:
V/(H rho) = 0.6773 (r=0), 0.6853 (r=1), ... about 0.69 for r >= 3; aligned 0.6555.
Also V(k, K/4, r) = V(k, 3K/4, r) exactly in HL (complement symmetry).

G1: for k in {8,10,12}, s in {K/2, K/4, 3K/4}, r = 0..6 (only cells with >= 64 windows):
  |V_obs/V - 1| <= 3 sqrt((2 + 1/(H rho))/#windows) + 2^(-n/4). Pass: failures <= max(1, ceil(0.05 #cells)).
G2: ratio Q = V(r=0) / V(r=2..6 pooled) vs HL (n=29 values e.g. k=8,s=K/2: 0.973; k=10,s=K/2: 0.970),
  |Q_obs - Q| <= 3 sqrt(se_0^2 + se_deep^2) + 2^(-n/4), all 9 (k, s) combos.
G3: sign V(r=0) < V(r>=2 pooled) for k in {8, 10}, all three s: at most 1 of 6 fails.
Training: G1 1 failing cell of 249 (n = 20..24); G2 pass n = 22, 23, 24; G3 (k in {8,10}) pass n = 22, 23, 24.

## Replication of stage-1 laws at n = 29
A1, A2, A2p, A3, A3s, B1, B2 (var, lag1), B3, C1, D1, D2, E1, F1 with the stage-1 rules unchanged, HL_10 and
HL_11 models for n = 29 in pred2/ (C1 99% interval [362, 520], median 408; corr1 -0.0291; corr2 -0.0155).
B1c and C2 are NOT tested at n = 29 (the D = 1 model does not fit in the 700 MB limit); laws.py is called
with the D10 file in the D1 slot, so its B1c/C2 lines at n = 29 are void and will not be reported.

## Candidates
Tried for stage 2: 2 (carry-depth variance profile G; top-gap depth enrichment, dropped in stage 1).
Registered: G1, G2, G3 + 13 replications.
