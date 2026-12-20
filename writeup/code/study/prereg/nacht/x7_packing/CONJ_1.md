# X7 CONJ_1 (registered before any X7 computation)
Claim E: G(c) = L(c) for every c in N^r, where c_w = number of units of weight p^w (w in Z/r), G(c) = max number of
disjoint groups (nonzero t <= c with sum_w t_w p^w = 0 mod q-1), L(c) = min_i floor(S_i(c)/(q-1)),
S_i(c) = sum_w c_w p^((w+i) mod r). For m in [1, N-1] with c_w = sum_{e = w mod r} m_e this is G_q(m) = L_BT(m),
since l(p^i m mod N) = S_i(c) (multiplication by p^i mod N rotates the rd base-p digits cyclically).
Every c in [0, d(p-1)]^r except 0 and the all-max vector arises from some m, so a box check covers all m of that (q, d).
Ranges (all c in [0, B]^r):
 R1 (p,r,B) = (2,3,5)   covers q = 8,  d = 5
 R2 (p,r,B) = (2,4,4)   covers q = 16, d = 4
 R3 (p,r,B) = (2,6,2)   covers q = 64, d = 2
 R4 (p,r,B) = (3,4,4)   covers q = 81, d = 2
 R5 (p,r,B) = (2,5,3)   covers q = 32, d = 3
 R6 (p,r,B) = (2,2,30), (2,3,12), (3,2,20), (3,3,8), (5,2,16), (7,2,12), (2,4,7)  (uncapped beyond any d listed by X6)
PASS rule: 0 mismatches in every range run. FAIL: any mismatch, reported exactly (p, r, c, G, L).
Also tested on the same ranges (lemma for the proof, same PASS rule): Step lemma F: if L(c) >= 1 there is a group t <= c
with L(c - t) = L(c) - 1.
