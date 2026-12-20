# X7: G_q = L_BT (PROVED)

## Setting and definitions
p prime, r >= 1, q = p^r, d >= 1, N = q^d - 1, m in [1, N-1] with base-p digits m_e (e = 0..rd-1).
Write [x] = x mod r. Column counts: c_w = sum_{e : [e] = w} m_e, w in Z/r.
Units (W9b LAWS_1): digit e contributes m_e units of weight p^[e]; so there are c_w units of weight p^w.
A group is a nonempty set of units whose weight sum is a positive multiple of q-1. G_q(m) = largest number of pairwise
disjoint groups. Everything depends on m only through c, so write G(c) for any c in N^r.
For c in N^r and i in Z/r put S_i(c) = sum_w c_w p^[w+i] and L(c) = min_i floor(S_i(c)/(q-1)).
L_BT(m) = min_{i in Z/r} floor(l(p^i m mod N)/(q-1)), l = base-q digit sum (Boeckle-Thakur).

## Step 0: L_BT(m) = L(c)
p^(rd) = q^d = 1 mod N, so p^i m = sum_e m_e p^((e+i) mod rd) mod N, and the right side lies in [1, N-1] (its digits are
the rotated digits of m, not all 0 and not all p-1). So p^i m mod N has base-p digit m_e at position (e+i) mod rd.
For any x with base-p digits x_e, the base-q digit k is sum_{s<r} x_{kr+s} p^s, hence l(x) = sum_e x_e p^[e].
Since r | rd, [(e+i) mod rd] = [e+i], so l(p^i m mod N) = sum_e m_e p^[e+i] = S_i(c).

## Step 1 (upper bound): G(c) <= L(c)
p^r = 1 mod (q-1), so p^[w+i] = p^i p^w mod (q-1) and S_i(t) = p^i S_0(t) mod (q-1) for any t in N^r.
If t is the column-count vector of a group, S_0(t) = 0 mod (q-1), so S_i(t) = 0 mod (q-1), and S_i(t) > 0 (t != 0).
Hence S_i(t) >= q-1. For disjoint groups t^1..t^G inside c, linearity gives G(q-1) <= sum_k S_i(t^k) <= S_i(c), for
every i. So G <= L(c). (This is W9b's direction.)

## Step 2 (lower bound): G(c) >= L(c), by induction on |c| = sum_w c_w
Write T_i = floor(S_i(c)/(q-1)), L = L(c) = min_i T_i. If L = 0 there is nothing to prove. Let L >= 1.
Three facts:
(a) Removal. If c_w >= p-1 for all w, then t = (p-1, ..., p-1) is a group: S_i(t) = (p-1)(1 + p + ... + p^(r-1)) = q-1
    for every i. So L(c - t) = L - 1, and G(c) >= 1 + G(c - t) >= 1 + (L - 1) by induction (|c - t| < |c|).
(b) Fusion. If c_j >= p, let c' = c - p e_j + e_[j+1] (p units of weight p^j merged into one unit of weight p^[j+1]).
    Any packing of c' lifts to a packing of c (replace the merged unit by its p constituents): the weight changes by
    p * p^j - p^[j+1], which is 0 if j < r-1 and q - 1 if j = r-1, so every group stays a group, disjointness is kept.
    So G(c) >= G(c'). Also S_i(c') - S_i(c) = p^[j+1+i] - p * p^[j+i], which is 0 unless [j+i] = r-1, where it is
    1 - q. So with i(j) = [r-1-j], fusion lowers T_{i(j)} by exactly 1 and fixes every other T_i.
    If T_{i(j)} >= L + 1 then L(c') = L, and G(c) >= G(c') >= L by induction (|c'| = |c| - (p-1) < |c|).
(c) Recurrence. p S_i - S_{i+1} = c_[r-1-i] (q - 1): in p S_i every term keeps its weight times p except w = [r-1-i],
    whose p * p^(r-1) = q becomes p^0 = 1 in S_{i+1}. With U_j = S_{i(j)}(c)/(q-1) (rational) and i(j) + 1 = i(j-1):
        U_{j-1} = p U_j - c_j  for all j in Z/r,   and  floor(U_j) = T_{i(j)},  min_j floor(U_j) = L.
It remains to show: if L >= 1, (a) or (b) applies. Suppose neither does. Then
  (i) some column has c_w <= p-2 (no removal), and
  (ii) every j in A = {j : c_j >= p} has floor(U_j) = L, i.e. U_j < L + 1 (no fusion).
If A is empty, all c_w <= p-1 with one c_w <= p-2, so S_0(c) < (p-1)(1 + ... + p^(r-1)) = q-1 and T_0 = 0 < L: impossible.
So A is nonempty. Put V_j = U_j - L >= 0. For k not in A (c_k <= p-1), by (c):
    V_{k-1} = p U_k - c_k - L >= p V_k + (p-1)(L-1) >= p V_k >= 0,
and if moreover c_k <= p-2, V_{k-1} >= p V_k + 1 + (p-1)(L-1) >= 1.
Take k0 with c_k0 <= p-2 (k0 not in A). Then V_{k0-1} >= 1. Walk backwards k0-1, k0-2, ...: while the index is not in A,
V_{k-1} >= p V_k >= V_k keeps V >= 1. A is nonempty and k0 is not in A, so the walk meets some a in A before returning to
k0, with V_a >= 1, i.e. U_a >= L + 1, contradicting (ii). Hence (a) or (b) always applies, and the induction closes.

## Theorem
For all c in N^r: G(c) = L(c) = min_i floor(S_i(c)/(q-1)). In particular G_q(m) = L_BT(m) for every q = p^r, d >= 1,
m in [1, N-1] (Step 0). No digit cap is used. The proof is constructive: repeat (a) when possible, else (b) at a column
j with c_j >= p and T_{i(j)} >= L + 1, tracking constituents; this returns exactly L disjoint groups.

## Checks (registered before running: CONJ_1.md, CONJ_2.md)
CONJ_1 (exact DP for G vs L on all c in [0,B]^r): (p,r,B) = (2,3,5) q=8 d=5; (2,4,4) q=16 d=4; (2,6,2) q=64 d=2;
(3,4,4) q=81 d=2; (2,5,3) q=32 d=3; (2,2,30), (2,3,12), (3,2,20), (3,3,8), (5,2,16), (7,2,12), (2,4,7): 0 mismatches
(box.py, r1_5.log, r6.log). Step lemma F (some group drops L by exactly 1): 0 failures.
CONJ_2 (the constructive reduction above, same boxes): 0 failures (algo.py, algo.log).
