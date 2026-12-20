import sys
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x24_consec_theory/src')
from common import *
X20 = "/home/bas/tien-experimenten/nacht/x20_consecutive"
M23a = parse_model(f"{X20}/data/model_z23.txt")
ME = parse_model(f"{BASE}/data/modelE_z23_n1e12.txt")
SM = {23: (M23a, ME), 71: (MA, MB), 113: (MF, MD)}
def sieve(q, L, z):
    for M in SM[z]:
        try: return norm(model_at(M, L)["P"][q], q)
        except Exception: pass
    return None
print("q L | drift z23->113: HLc  HLc2 | drift z71->113: HLc HLc2 | check PAIR113 vs stored")
for q in (3, 4, 5, 7, 8):
    Z = {z: load_soe(q, f"{W}/out/soez_q{q}_z{z}.txt") for z in (23, 71, 113)}
    Si = load_soe(q)
    for L in sorted(Z[113]):
        pi_ = norm({k: v[0] for k, v in Si[L].items()}, q)
        si_ = norm({k: v[0] + v[1] + v[2] for k, v in Si[L].items()}, q)
        res = {}
        for z in (23, 71, 113):
            S = sieve(q, L, z)
            if S is None: continue
            pz = norm({k: v[0] for k, v in Z[z][L].items()}, q)
            sz = norm({k: v[0] + v[1] + v[2] for k, v in Z[z][L].items()}, q)
            res[z] = ({k: S[k] + pi_[k] - pz[k] for k in S}, {k: S[k] + si_[k] - sz[k] for k in S})
        st = norm(pair_frac(f"{BASE}/data/pair_z113.json", q, L), q)
        chk = rms(norm({k: v[0] for k, v in Z[113][L].items()}, q), st)
        a = f"{rms(res[23][0],res[113][0]):.1e} {rms(res[23][1],res[113][1]):.1e}" if 23 in res else "   -        -   "
        b = f"{rms(res[71][0],res[113][0]):.1e} {rms(res[71][1],res[113][1]):.1e}" if 71 in res else "   -        -   "
        print(f"{q} {L:7.3f} | {a} | {b} | {chk:.0e}")
