import numpy as np, math, sys, json
sys.argv = ["x", "350000", "A", "/home/bas/praime/writeup/code/study/knots/z_zero/P_A.json"]
import pairdbg_lib as L
F = np.load("fam_A.npz"); B = F["B"].astype(np.float64); C = F["C"].astype(np.float64); ks = F["ks"]; nk = len(ks)
lad = json.load(open('/home/bas/praime/writeup/code/study/knots/z_paircorr/ladder_A.json'))
NF = 32; fams = [(c, s) for c in L.CORES for s in (1, -1)]
for wi, name, a in ((0, "a0.1", 0.1), (2, "L", None)):
    P = lad[f"{name}|1"]["P"]; J7 = lad[f"{name}|1"]["J"][0]
    T = (P / J7 ** 2) * (B[:, wi, :, 0].T @ B[:, wi, :, 0] / nk - np.diag(C[:, wi, :, 0].mean(0)))
    L.PMG = np.zeros((NF, NF)); k = 350001
    x1, x2 = (0, 4 * k) if a is None else (math.ceil(k * (1 - a / 2)), math.ceil(k * (1 + a / 2)))
    tot, NE, Lw = L.pair_sum(k, 1, x1, x2, False, 7)
    M = 16 * P / Lw ** 2 * L.PMG
    print(f"== {name}: exact total {T.sum():.4f}  model total {M.sum():.4f}")
    same = np.eye(NF, dtype=bool); opp = np.zeros((NF, NF), dtype=bool)
    for i in range(NF): opp[i, i ^ 1] = True
    diff = ~(same | opp)
    for lab, msk in (("same", same), ("opp", opp), ("diff", diff)):
        print(f"  {lab:5s} exact {T[msk].sum():+.4f} model {M[msk].sum():+.4f}")
    # per family same
    print("  same-family: " + " ".join(f"c{fams[i][0]}{'+' if fams[i][1]>0 else '-'}:{T[i,i]:.4f}/{M[i,i]:.4f}" for i in range(0, 12)))
    # largest diff discrepancies
    D = (T - M) * diff; o = np.argsort(-np.abs(D).ravel())[:16]
    print("  largest diff-core gaps (exact, model): " + " ".join(f"({fams[i//NF][0]}{'+' if fams[i//NF][1]>0 else '-'},{fams[i%NF][0]}{'+' if fams[i%NF][1]>0 else '-'}):{T.ravel()[i]:+.4f}/{M.ravel()[i]:+.4f}" for i in o))
    # group diff pairs by whether cores share an odd prime, gcd structure
    g_share = np.zeros((NF, NF), dtype=bool); g_oddodd = np.zeros((NF, NF), dtype=bool)
    for i in range(NF):
        for j in range(NF):
            c, cp = fams[i][0], fams[j][0]
            g_share[i, j] = math.gcd(c, cp) > 2 if (c % 2 == 0 and cp % 2 == 0) else math.gcd(c, cp) > 1
            g_oddodd[i, j] = (c % 2 == 1) and (cp % 2 == 1)
    for lab, msk in (("diff share odd prime", diff & g_share), ("diff coprime", diff & ~g_share), ("diff odd-odd", diff & g_oddodd), ("diff even-even", diff & ~g_oddodd)):
        print(f"  {lab:22s} exact {T[msk].sum():+.4f} model {M[msk].sum():+.4f}")
