import sys, glob, numpy as np
tag = sys.argv[1]
fs = sorted(glob.glob(f"seg_{tag}_*.npz"))
acc = 0; pw = 0
for f in fs:
    d = np.load(f); acc = acc + d['acc']; pw = pw + d['pw']; W = d['W']; N = int(d['N']); M = float(d['M']); x = int(d['x'])
Bt = W.shape[0]-1
def stats(a, wrow):
    wr = wrow.astype(np.float64); s2 = (wr**2).sum(); s4 = (wr**4).sum()
    Wt = a[0]; m = a[1:]/Wt; mu = m[0]; m2 = m[1]-mu**2
    m4 = m[3] - 4*mu*m[2] + 6*mu**2*m[1] - 3*mu**4
    return np.array([m2/s2, (m4-3*m2**2+2*s4)/N, mu])
full = stats(acc[0], W[0]); boots = np.array([stats(acc[b], W[b]) for b in range(1, Bt+1)]); se = boots.std(0)
Wsum = acc[0,0]
fd = (pw[0] - 6*pw[1] + 3*pw[2] + 8*pw[3] - 6*pw[4])/Wsum
print(f"{tag} x={x} M={M:.3g} N={N} segments={len(fs)} Bt={Bt}")
print(f"  m2/N={full[0]:.4f}+-{se[0]:.4f}  X={full[1]:.4f}+-{se[1]:.4f}  four-distinct/N={fd/N:.4f}  mean/sqrtN={full[2]/N**0.5:.3f}")
