# Analysis of the smooth-rough cross term vs the dual small-m part. argv: data npz
import numpy as np, sys, itertools, math
d = np.load(sys.argv[1]); ks = d["ks"]; S = d["S"].astype(float); X = d["X"]; sym = d["sym"]; qs = list(d["qs"])
P = len(d["primes"]); K = len(ks); kf = ks.astype(float)
print(f"P={P} K={K}  V = E[S^2-P]/P = {((S**2).mean()-P)/P:.4f}")
def jac_small(m):
    # (m/k) for small m from the stored symbols
    v = np.ones(K, dtype=np.int8); mm = m
    for a, q in enumerate(qs):
        while mm % q == 0: v = v * sym[a]; mm //= q
    assert mm == 1, m
    return v
def D(M):
    out = np.zeros(K)
    for m in range(1, M + 1):
        if all(m % q == 0 or True for q in qs) and max([q for q in [2,3,5,7,11,13,17,19,23,29] if m % q == 0], default=1) <= 13:
            out += jac_small(m) * X[m - 1]
    return 2 * out / np.sqrt(kf)
def D_all(M):   # includes m with prime factors 17..29 using Jacobi via ks directly
    out = np.zeros(K)
    for m in range(1, M + 1):
        v = np.ones(K, dtype=np.int8); mm = m
        for q in [2,3,5,7,11,13,17,19,23,29]:
            while mm % q == 0:
                if q == 2: t = sym[0]
                else:
                    tab = np.full(q, -1, dtype=np.int8); tab[(np.arange(1, q) ** 2) % q] = 1; tab[0] = 0; t = tab[ks % q]
                v = v * t; mm //= q
        out += v * X[m - 1]
    return 2 * out / np.sqrt(kf)
def corr(a, b): return float(np.corrcoef(a, b)[0, 1])
def beta(y, x): return float((x * y).mean() / (x * x).mean())
for z, key in ((7, "S_sm7"), (13, "S_sm13")):
    Ssm = d[key].astype(float); Sro = S - Ssm
    Xc = 2 * (Ssm * Sro).mean() / P
    print(f"\n== z={z}: own_sm={( (Ssm**2).mean())/P:.4f} own_ro={((Sro**2).mean()-P)/P:.4f} cross X={Xc:.4f}  corr(sm,ro)={corr(Ssm,Sro):.3f}  E[Ssm]={Ssm.mean():.2f} E[Sro]={Sro.mean():.2f}")
    for Mv in (3, 7, 13, 30):
        DM = D_all(Mv)
        b_ro = beta(Sro, DM); b_sm = beta(Ssm, DM)
        expl = 2 * (Ssm * (b_ro * DM)).mean() / P
        print(f"  M={Mv:2d}: std(D_M)/sqrt(P)={DM.std()/math.sqrt(P):.3f} corr(S,D)={corr(S,DM):.3f} corr(sm,D)={corr(Ssm,DM):.3f} corr(ro,D)={corr(Sro,DM):.3f} "
              f"beta(ro|D)={b_ro:.3f} beta(sm|D)={b_sm:.3f}  cross explained by proj(ro on D)={expl:.4f} of {Xc:.4f}")
    # conditional means over the sign cells of (2/k),(3/k),(5/k),(7/k) (k coprime to 210)
    D7 = D_all(7)
    cop = np.all(sym[:4] != 0, axis=0)
    print(f"  cells (s2,s3,s5,s7), k coprime to 210: {cop.sum()} of {K}")
    tot = 0.0; totD = 0.0; rows = []
    for e in itertools.product([1, -1], repeat=4):
        m = cop.copy()
        for a in range(4): m &= sym[a] == e[a]
        n = m.sum(); pr = n / cop.sum()
        Esm, Ero, ED = Ssm[m].mean(), Sro[m].mean(), D7[m].mean()
        tot += pr * Esm * Ero; totD += pr * Esm * ED
        rows.append((e, n, Esm, Ero, ED))
    # cross term among coprime k
    Xcop = 2 * (Ssm[cop] * Sro[cop]).mean() / P
    print(f"  cross among coprime k: {Xcop:.4f}; from conditional means sum_e Pr E[sm|e]E[ro|e]*2/P = {2*tot/P:.4f}; with E[D7|e] in place of E[ro|e]: {2*totD/P:.4f}")
    if z == 7:
        print("  e(s2,s3,s5,s7)      n    E[S_sm|e]  E[S_ro|e]  E[D_7|e]")
        for e, n, a, b, c in rows: print(f"  {str(e):22s}{n:5d}  {a:9.2f}  {b:9.2f}  {c:9.2f}")
# E[X(m)] over the band and the dual coefficient scale
print("\nE[X(m)] over k (window geometry), m=1..13:", np.round(X[:13].mean(axis=1), 1))
print("std X(m):", np.round(X[:13].std(axis=1), 1))
print("2/sqrt(k) E[X(m)] (dual coefficient of (m/k)):", np.round(2 * X[:13].mean(axis=1) / math.sqrt(kf.mean()), 2), " natural scale sqrt(P) =", round(math.sqrt(P), 1))
