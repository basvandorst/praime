from common import *
C = load_const()
print("q L | E(LOS1-HLc) E(PAIR-HLc) E(PAIR+W-HLc) E(SOE-HLc) | RMS W, RMS T3 | E(HLc113-HLc71)")
for q in (3, 4, 5, 7, 8):
    S = load_soe(q)
    for L in sorted(S):
        H = hlc(q, L)
        if H is None: continue
        H71 = hlc(q, L, 71)
        t = S[L]
        lin = norm({k: v[0] for k, v in t.items()}, q)
        lw = norm({k: v[0] + v[1] for k, v in t.items()}, q)
        soe = norm({k: v[0] + v[1] + v[2] for k, v in t.items()}, q)
        l1 = los1(C, q, L)
        zz = rms(H71, H) if H71 else float('nan')
        print(f"{q} {L:7.3f} | {rms(l1,H):.2e} {rms(lin,H):.2e} {rms(lw,H):.2e} {rms(soe,H):.2e} | {rms(lw,lin):.2e} {rms(soe,lw):.2e} | {zz:.1e}")
