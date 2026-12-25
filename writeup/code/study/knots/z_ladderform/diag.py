import numpy as np, json
F = np.load("fam_A.npz"); B = F["B"].astype(np.float64); C = F["C"].astype(np.float64); ks = F["ks"]; win = list(F["win"])
LEV = list(F["LEV"]); l = json.load(open('/home/bas/praime/writeup/code/study/knots/z_paircorr/ladder_A.json'))
def leg(a, q):
    a %= q
    if a == 0: return 0
    return 1 if pow(int(a), (q - 1) // 2, q) == 1 else -1
# family index: 2*cidx + (0 for s=+1, 1 for s=-1); cores sorted divisors of 210: 1,2,3,5,6,7,10,14,15,21,30,35,42,70,105,210
for wi, name in enumerate(win):
    J = np.array(l[f"{name}|1"]["J"]); P = l[f"{name}|1"]["P"]
    for q, li in ((11, 1), (13, 2)):
        lprev = li - 1
        for fi, lab in ((0, "c=1 s=+"), (1, "c=1 s=-"), (24, "c=42 s=+")):
            s = 1 if fi % 2 == 0 else -1; c = {0: 1, 1: 1, 24: 42}[fi]
            chi = np.array([leg(-k * s * c, q) for k in ks])
            out = []
            for grp, msk in (("k=0", chi == 0), ("nu=2", chi == 1), ("nu=0", chi == -1)):
                T0 = (B[msk, wi, fi, lprev] ** 2 - C[msk, wi, fi, lprev]).mean() * P / J[lprev] ** 2
                T1 = (B[msk, wi, fi, li] ** 2 - C[msk, wi, fi, li]).mean() * P / J[li] ** 2
                # also the mean count and mean of B
                out.append(f"{grp}: n={msk.sum()} T {T0:.4f}->{T1:.4f} r={T1/T0:.3f} <C>={C[msk,wi,fi,lprev].mean():.1f}->{C[msk,wi,fi,li].mean():.1f}")
            print(f"{name:5s} q={q:2d} {lab:9s} | " + " | ".join(out))
    # the overall J ratio
    print(f"{name}: J ratios 11/7 {J[1]/J[0]:.4f} (1-1/11={1-1/11:.4f}), 13/11 {J[2]/J[1]:.4f} (1-1/13={1-1/13:.4f})")
