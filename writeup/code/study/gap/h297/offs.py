"""Offset-resolved covariance around a seam, against an interior control at the same Y."""
import sys, math, numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h294")
from runlib import block

rng = np.random.default_rng(294)
G = 4
for exp in (9, 10):
    base = 10**exp
    Ys = [int(base + rng.integers(1, base//8)) for _ in range(6)]
    accS = np.zeros((G, G)); accC = np.zeros((G, G)); s2a = []; nb = 0
    absE = []; absI = []; prod00 = []
    for Y in Ys:
        d = block(Y); psi = d['psi']; nar = d['narrow']
        v = psi - psi.mean(); s2 = float((v*v).mean()); s2a.append(s2)
        idx = np.where(nar)[0]
        adj = idx[1:][(idx[1:]-idx[:-1]) == 1]; i0 = adj - 1
        b = d['en'][i0]                       # last x of run p
        ok = (b - G >= 0) & (b + 1 + G < len(psi)) & (d['L'][i0] > G) & (d['L'][adj] > G)
        b = b[ok]; nb += len(b)
        # interior control: points at least G+1 from any boundary
        isb = np.zeros(len(psi), bool)
        isb[d['en'][:-1]] = True; isb[d['st'][1:]] = True
        far = np.ones(len(psi), bool)
        for o in range(-G-1, G+2):
            far &= ~np.roll(isb, o)
        c = np.where(far)[0]
        c = c[(c - G >= 0) & (c + 1 + G < len(psi))]
        c = rng.choice(c, size=min(len(b), len(c)), replace=False)
        for i in range(G):
            for j in range(G):
                accS[i, j] += float((v[b-i]*v[b+1+j]).mean())
                accC[i, j] += float((v[c-i]*v[c+1+j]).mean())
        absE.append(float(np.abs(psi[b]).mean())); absI.append(float(np.abs(psi[c]).mean()))
        prod00.append(float(np.mean(np.sign(psi[b])*np.sign(psi[b+1]))))
    n = len(Ys); accS /= n; accC /= n; s2 = float(np.mean(s2a))
    print("exp=%d  seams %d  sigma^2 %.5f" % (exp, nb//n, s2))
    print("  Cov(psi_{b-i}, psi_{b+1+j})/sigma^2 at SEAM        rows i=0..3, cols j=0..3")
    for i in range(G): print("     " + " ".join("%+.4f" % (accS[i, j]/s2) for j in range(G)))
    print("  same at an INTERIOR control point")
    for i in range(G): print("     " + " ".join("%+.4f" % (accC[i, j]/s2) for j in range(G)))
    print("  seam total/sigma^2 %+.3f   control total/sigma^2 %+.3f"
          % (accS.sum()/s2, accC.sum()/s2))
    print("  mean|psi| at seam %.4f vs interior %.4f ; mean sign(psi_b)sign(psi_b+1) %+.4f"
          % (float(np.mean(absE)), float(np.mean(absI)), float(np.mean(prod00))))
