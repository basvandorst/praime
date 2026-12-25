import numpy as np, math, sys, json
sys.argv = ["x", "350000", "A", "/home/bas/praime/writeup/code/study/knots/z_zero/P_A.json"]
import pairdbg_lib as L
F = np.load("famp_A.npz"); B = F["B"]; C = F["C"]; ks = F["ks"]; nk = len(ks); win = list(F["win"])
lad = json.load(open('/home/bas/praime/writeup/code/study/knots/z_paircorr/ladder_A.json'))
NF = 32; fams = [(c, s) for c in L.CORES for s in (1, -1)]
same = np.eye(NF, dtype=bool); opp = np.zeros((NF, NF), dtype=bool)
for i in range(NF): opp[i, i ^ 1] = True
diff = ~(same | opp)
oe = np.zeros((NF, NF), dtype=bool)
for i in range(NF):
    for j in range(NF): oe[i, j] = (fams[i][0] % 2) != (fams[j][0] % 2)
for wi, name in enumerate(win):
    a = {"a0.1": 0.1, "a0.3": 0.3, "a1.0": 1.0, "L": None}[name]
    P = lad[f"{name}|1"]["P"]
    T = (B[:, wi, :].T @ B[:, wi, :] / nk - np.diag(C[:, wi, :].mean(0))) / P
    L.PMG = np.zeros((NF, NF)); k = 350001
    x1, x2 = (0, 4 * k) if a is None else (math.ceil(k * (1 - a / 2)), math.ceil(k * (1 + a / 2)))
    tot, NE, Lw = L.pair_sum(k, 1, x1, x2, True, None)
    M = L.PMG / P
    print(f"== {name} primes: exact total {T.sum():.4f}  model total {M.sum():.4f}")
    for lab, msk in (("same", same), ("opp", opp), ("diff", diff), ("diff odd-even", diff & oe), ("diff same parity", diff & ~oe)):
        print(f"  {lab:18s} exact {T[msk].sum():+.4f} model {M[msk].sum():+.4f}")
    # k mod 8 split of the smooth column sum and of the odd-even cross term
    k8 = ks % 8
    Ssm = B[:, wi, :].sum(1); Psm = C[:, wi, :].sum(1)
    for r in (1, 5):
        m = k8 == r
        print(f"  k = {r} mod 8: n={m.sum()} E[S_sm]={Ssm[m].mean():.2f} E[P_sm]={Psm[m].mean():.1f} own_sm={((Ssm[m]**2 - Psm[m])/P).mean():.4f}")
    # odd-even cross term computed directly: 2 E[S_odd S_even]/P and E[(2/k) S_odd' S_even'] where S' are sums without the (2/k) factor
    odd = np.array([fams[i][0] % 2 == 1 for i in range(NF)])
    So = B[:, wi, odd].sum(1); Se = B[:, wi, ~odd].sum(1)
    two = np.where(k8 == 1, 1.0, -1.0)
    print(f"  cross odd-even: 2E[So Se]/P = {2*np.mean(So*Se)/P:+.4f};  per k mod 8: r=1 {2*np.mean((So*Se)[k8==1])/P:+.4f}, r=5 {2*np.mean((So*Se)[k8==5])/P:+.4f}")
