from common import *
from math import log
def agg(t, Q, q, col):
    out = {}
    for (a, b), v in t.items():
        k = (a % q, b % q)
        out[k] = out.get(k, 0) + (sum(v[i] for i in col))
    return out
print("q via Q | L | E(PAIR_Q) E(SOE_Q) E(SOE_q)")
for q, Q in ((3, 6), (5, 10), (7, 14), (8, 24), (4, 12), (3, 12)):
    S = load_soe(Q, f"{W}/out/soe_Q{Q}.txt")
    Sq = load_soe(q)
    for L in sorted(S):
        H = hlc(q, L)
        lin = norm(agg(S[L], Q, q, [0]), q)
        soe = norm(agg(S[L], Q, q, [0, 1, 2]), q)
        soeq = norm({k: v[0] + v[1] + v[2] for k, v in Sq[L].items()}, q)
        print(f"{q} {Q} | {L:7.3f} | {rms(lin,H):.2e} {rms(soe,H):.2e} {rms(soeq,H):.2e}")
