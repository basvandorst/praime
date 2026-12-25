# Per-pair comparison: exact sieved-integer pair terms (fam_{tag}.npz) vs the closed-form model, class 1.  argv: XC tag
import numpy as np, math, sys, json
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]
XC = int(sys.argv[1]); tag = sys.argv[2]
exec(open("ladderform.py").read().split("out = {}")[0])   # reuse definitions (QS, chi, Eq_profile, counts, bounds_arr, ks_all, Pj, LEV)
F = np.load(f"fam_{tag}.npz"); B = F["B"].astype(np.float64); C = F["C"].astype(np.float64); ks = F["ks"]; win = list(F["win"])
nk = len(ks); cls = 1
fams = [(c, s) for c in CORES for s in (1, -1)]; NF = len(fams)
widx = {"a0.1": 0, "a0.3": 1, "L": 5}
for wi, name in enumerate(win):
    w = widx[name]; P = Pj[f"{name}|1"]["P"]
    x1, x2 = bounds_arr(ks, w); Lw = x2 - x1
    Jz = [(Lw.mean() / 4) * float(np.prod([(1 - 1.0 / q) for q in primerange(3, z + 1)])) for z in LEV]
    # exact pair terms per level: T_ij^(z) = (P/J_z^2) E_k[B_i B_j - delta_ij C_i]
    T = np.zeros((len(LEV), NF, NF))
    for li in range(len(LEV)):
        Bz = B[:, wi, :, li]; Cz = C[:, wi, :, li]
        T[li] = (P / Jz[li] ** 2) * (Bz.T @ Bz / nk - np.diag(Cz.mean(0)))
    # model
    Nmat = np.zeros((NF, nk))
    for i, (c, s) in enumerate(fams):
        Nmat[i] = counts(ks, c, s, x1, x2, cls, False) * (4 * P / Lw)
    M = Nmat @ Nmat.T / nk
    Tm = np.zeros((len(LEV) + 1, NF, NF))
    for i in range(NF):
        for j in range(NF):
            c, s = fams[i]; cp, sp = fams[j]
            if (c % 2) != (cp % 2): continue
            E, U = Eq_profile(c, s, cp, sp, cls)
            for li, z in enumerate(LEV): Tm[li, i, j] = M[i, j] * float(np.prod(np.where(QS <= z, E, U))) / P
            Tm[-1, i, j] = M[i, j] * float(np.prod(E)) / P
    tot_ex = T.sum((1, 2)); tot_mod = Tm.sum((1, 2))
    print(f"\n=== window {name}: own_sm exact by level: " + " ".join(f"{v:.4f}" for v in tot_ex))
    print(f"    model by level:           " + " ".join(f"{v:.4f}" for v in tot_mod[:-1]) + f" | inf {tot_mod[-1]:.4f}")
    # group pairs: same family (i=j), same core opposite sign, different cores
    same = np.eye(NF, dtype=bool); opp = np.zeros((NF, NF), dtype=bool)
    for i in range(NF): opp[i, i ^ 1] = True
    diff = ~(same | opp)
    for lab, msk in (("same fam", same), ("same core opp sign", opp), ("diff cores", diff)):
        ex = [T[li][msk].sum() for li in range(len(LEV))]; mo = [Tm[li][msk].sum() for li in range(len(LEV) + 1)]
        print(f"  {lab:20s} exact z=7,31,113,499: {ex[0]:+.4f} {ex[6]:+.4f} {ex[10]:+.4f} {ex[12]:+.4f} | model {mo[0]:+.4f} {mo[6]:+.4f} {mo[10]:+.4f} {mo[12]:+.4f} inf {mo[-1]:+.4f}")
    # largest same-family terms: exact vs model at level 7 and ratio 31/7
    print("  family   T7 exact  model  | ratio31/7 exact model | ratio499/7 exact model")
    order = np.argsort(-np.abs(np.diag(T[0])))[:10]
    for i in order:
        c, s = fams[i]
        print(f"  c={c:3d} s={s:+d}  {T[0,i,i]:+.4f} {Tm[0,i,i]:+.4f} | {T[6,i,i]/T[0,i,i]:.4f} {Tm[6,i,i]/Tm[0,i,i]:.4f} | {T[12,i,i]/T[0,i,i]:.4f} {Tm[12,i,i]/Tm[0,i,i]:.4f}  inf {Tm[-1,i,i]/Tm[0,i,i]:.4f}")
    print("  opposite-sign pairs (c,+)(c,-): 2*T")
    for i in range(0, NF, 2):
        c = fams[i][0]
        if abs(T[0, i, i + 1]) > 0.002: print(f"  c={c:3d}  {2*T[0,i,i+1]:+.4f} {2*Tm[0,i,i+1]:+.4f} | {T[6,i,i+1]/T[0,i,i+1]:.4f} {Tm[6,i,i+1]/Tm[0,i,i+1]:.4f} | {T[12,i,i+1]/T[0,i,i+1]:.4f} {Tm[12,i,i+1]/Tm[0,i,i+1]:.4f}")
    print("  largest different-core pairs (2T): exact model at z=7; z=31")
    iu = np.triu_indices(NF, 2)
    vals = T[0][iu]; order = np.argsort(-np.abs(vals))[:12]
    for o in order:
        i, j = iu[0][o], iu[1][o]
        print(f"  ({fams[i][0]:3d}{fams[i][1]:+d},{fams[j][0]:3d}{fams[j][1]:+d}) {2*T[0,i,j]:+.4f} {2*Tm[0,i,j]:+.4f} | z31 {2*T[6,i,j]:+.4f} {2*Tm[6,i,j]:+.4f} | z499 {2*T[12,i,j]:+.4f} {2*Tm[12,i,j]:+.4f}")
