from common import *
from math import log
print("q L | E(SOE) E(RES0: pair resummed) E(RES: pair+3pt resummed) | (Lam/H)^3")
for q in (3, 4, 5, 7, 8):
    S = load_soe(q)
    for L in sorted(S):
        H = hlc(q, L)
        if H is None: continue
        t = S[L]
        soe = norm({k: v[0] + v[1] + v[2] for k, v in t.items()}, q)
        r0 = norm({k: v[7] + v[2] for k, v in t.items()}, q)
        r = norm({k: v[8] for k, v in t.items()}, q)
        g = q / phi(q); Hh = L - g / 2
        print(f"{q} {L:7.3f} | {rms(soe,H):.2e} {rms(r0,H):.2e} {rms(r,H):.2e} | {(log(Hh)/Hh)**3:.1e}")
