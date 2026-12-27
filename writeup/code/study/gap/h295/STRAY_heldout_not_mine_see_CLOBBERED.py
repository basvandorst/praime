import sys, math, numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h294")
from runlib import block, trimmed_B, spearman_lag
def B2f(u):
    f = u - np.floor(u); return 6*f*f - 6*f + 1
def acf(v, h):
    a, b = v[:-h] - v.mean(), v[h:] - v.mean(); return float((a*b).mean()/v.var())
def sp(u, v):
    n = len(u)
    ru = np.empty(n); ru[np.argsort(u, kind='stable')] = np.arange(n)
    rv = np.empty(n); rv[np.argsort(v, kind='stable')] = np.arange(n)
    ru -= ru.mean(); rv -= rv.mean()
    d = math.sqrt((ru*ru).sum()*(rv*rv).sum()); return float((ru*rv).sum()/d) if d > 0 else float('nan')
rng = np.random.default_rng(294)
base = 10**12
Ys = [int(base + rng.integers(1, base//8)) for _ in range(4)]
M = np.zeros(10); P = np.zeros(10); T = {g: [] for g in (0,1,2,3,5)}
sk = []; arc = []; rr = []; vr = []
for Y in Ys:
    d = block(Y); psi = d['psi']; be = d['beta']; nar = d['narrow']
    for h in range(1, 11):
        M[h-1] += acf(psi, h)/len(Ys); P[h-1] += float(B2f(h*be).mean())/len(Ys)
    for g in (0,1,2,3,5):
        Bt, Lt = trimmed_B(d, g); keep = nar & (Lt > 0)
        T[g].append(spearman_lag(Bt[keep], 1)[0])
    idx = np.where(nar)[0]; adj = idx[1:][(idx[1:]-idx[:-1]) == 1]; i0 = adj - 1
    sk.append(float((d['k'][i0] == d['k'][adj]).mean()))
    prod = d['B'][i0]*d['B'][adj]
    rp = d['L'][i0] % np.maximum(d['k'][i0], 1)
    arc.append((sp(prod, np.minimum(rp, d['k'][i0]-rp)/d['k'][i0]), len(prod)))
    L = d['L'][nar]; B = d['B'][nar]
    sel = L <= 60
    s2 = 1.0/12.0
    rbar = np.array([0.0] + [float(B2f(hh*be).mean()) for hh in range(1, 61)])  # once per Y
    vp = []
    for l in L[sel]:
        l = int(l); h = np.arange(1, l)
        vp.append(s2*(l + 2.0*float(((l-h)*rbar[h]).sum())))
    vr.append((float(np.mean(B[sel]**2)), float(np.mean(vp))))
    rr.append(spearman_lag(B, 1)[0])
print("HELD OUT 10^12, 4 Y:", Ys)
print("H1 r(1) measured %.4f  (law %.4f)" % (M[0], P[0]))
print("H2 lag: " + " ".join("h%d %+.4f/%+.4f" % (h+1, M[h], P[h]) for h in range(10)))
print("H2 max |measured-law| over h=1..10: %.5f" % np.abs(M-P).max())
print("H3 trim g=0,1,2,3,5: " + " ".join("%+.4f" % float(np.mean(T[g])) for g in (0,1,2,3,5))
      + "  ratio g3/g0 %.3f" % abs(float(np.mean(T[3]))/float(np.mean(T[0]))))
print("H4 same-k frac %.4f" % float(np.mean(sk)))
print("H5 arc rho %+.4f vs 3/sqrt(n) %.4f" % (float(np.mean([a for a,_ in arc])), 3/math.sqrt(np.mean([n for _,n in arc]))))
print("H6 passage rho_s(1) on runs %+.4f" % float(np.mean(rr)))
print("H7 Var(B) measured %.4f predicted %.4f ratio %.3f"
      % (np.mean([a for a,_ in vr]), np.mean([b for _,b in vr]), np.mean([b for _,b in vr])/np.mean([a for a,_ in vr])))
