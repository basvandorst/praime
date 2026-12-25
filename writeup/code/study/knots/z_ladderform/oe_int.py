import numpy as np, json
F = np.load("fam_A.npz"); B = F["B"].astype(np.float64); C = F["C"].astype(np.float64); ks = F["ks"]; nk = len(ks); win = list(F["win"]); LEV = list(F["LEV"])
lad = json.load(open('/home/bas/praime/writeup/code/study/knots/z_paircorr/ladder_A.json'))
CORES = [c for c in range(1, 211) if 210 % c == 0]
odd = np.array([CORES[i // 2] % 2 == 1 for i in range(32)])
k8 = ks % 8
for wi, name in enumerate(win):
    P = lad[f"{name}|1"]["P"]; J = lad[f"{name}|1"]["J"]
    for li in (0, 6, 10):
        d = P / J[li]
        So = B[:, wi, odd, li].sum(1); Se = B[:, wi, ~odd, li].sum(1)
        Co = C[:, wi, odd, li].sum(1); Ce = C[:, wi, ~odd, li].sum(1)
        x = 2 * So * Se * P / J[li] ** 2
        r1 = k8 == 1; r5 = k8 == 5
        # also the raw odd-even sum without the (2/k) sign: multiply Se by (2/k)
        two = np.where(r1, 1.0, -1.0)
        print(f"{name:5s} z={LEV[li]:3d} delta={d:.3f}: cross odd-even {x.mean():+.4f} | r1 {x[r1].mean():+.4f} r5 {x[r5].mean():+.4f} | E[So] r1 {So[r1].mean():.2f} r5 {So[r5].mean():.2f}  E[(2/k)Se] r1 {(two*Se)[r1].mean():.2f} r5 {(two*Se)[r5].mean():.2f} | E[Co] r1 {Co[r1].mean():.1f} r5 {Co[r5].mean():.1f} E[Ce] r1 {Ce[r1].mean():.1f} r5 {Ce[r5].mean():.1f}")
