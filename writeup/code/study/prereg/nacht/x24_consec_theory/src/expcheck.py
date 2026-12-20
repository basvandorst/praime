import sys, json
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x24_consec_theory/src')
from common import *
Cn = json.load(open(f"{W}/out/los_constants_fixed.json"))
print("q L | E vs HLc113: LOS1fixed  LOS1fixed+d1  PAIRinf  SOE | 2nd-order size  (LL/L)^3")
for q in (3, 4, 5, 7, 8):
    S = load_soe(q)
    for L in sorted(S):
        H = hlc(q, L)
        if H is None or L < 29: continue
        l1 = los1(Cn, q, L); LL = log(L)
        l2 = {k: v + 0.75 * Cn[str(q)]['c1'][f"{k[0]},{k[1]}"] * (LL / L) ** 2 for k, v in l1.items()}
        lin = norm({k: v[0] for k, v in S[L].items()}, q)
        soe = norm({k: v[0] + v[1] + v[2] for k, v in S[L].items()}, q)
        print(f"{q} {L:7.3f} | {rms(l1,H):.2e} {rms(l2,H):.2e} {rms(lin,H):.2e} {rms(soe,H):.2e} | {rms(soe,l1):.2e} {(LL/L)**3:.1e}")
