# gapH157 (loops 995-1000): where the trivial pointwise bound of R sits, by q-range; exponent-pair nontriviality of the type-I inner sums; the shift (arithmetic) share.
import sys, math, json, numpy as np
from common import *
Y0 = int(float(sys.argv[1])); CP = 0.692543094
tab = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
Q, Pp, Nn, S, F, M, kap = (tab[k] for k in ("Q","Pp","Nn","S","F","M","kap"))
Rt = F - kap[:, None] * M; G = Rt - Rt.mean(1, keepdims=True)
sup = np.abs(G).max(1); l1 = np.abs(G).mean(1); l2 = (G**2).mean(1)
T = Y0 ** (1/6); ell = (0.5 - BETA) * math.log(Y0); lam = 2 * Nn ** 1.5 / math.sqrt(Y0 + 1)
D = len(Q); print(f"Y0={Y0:.0e} D={D} T={T:.2f} ell={ell:.3f} trivial sup-bound sum={sup.sum():.1f} = {sup.sum()/(T*T*ell):.3f} T^2 ell; sum E|g|={l1.sum():.1f}; mu~c' Y^(1/3) ell={CP*Y0**(1/3)*ell:.1f}")
out = dict(Y0=Y0, D=D, T=T, ell=ell, trivial_sup=float(sup.sum()), trivial_l1=float(l1.sum()), var=float(l2.sum()))
# q-ranges (dyadic) : inner sum over p' at fixed q: range of p', length P, F = 2 sqrt(q P Y) (j=1), nontrivial iff F < P^3 (pair (1/6,2/3)); gain factor (F/P)^(1/6) P^(2/3) / P
rows = []
qmax = Q.max()
for lo in [1,2,4,8,16,32,64,128,256,512,1024,2048,4096,8192]:
    hi = 2*lo
    sel = (Q >= lo) & (Q < hi)
    if not sel.any(): continue
    # per q the p'-range
    Pl = []; gain = []
    for q in range(lo, min(hi, qmax+1)):
        s2 = sel & (Q == q)
        if not s2.any(): continue
        P = int(Pp[s2].max() - Pp[s2].min() + 1); Pm = float(Pp[s2].mean())
        Fq = 2*math.sqrt(q*Pm*Y0)
        b = (Fq/P)**(1/6) * P**(2/3) if P > 1 else 1.0
        Pl.append(P); gain.append(min(1.0, b/P))
    rows.append(dict(qlo=lo, ndir=int(sel.sum()), share_sup=float(sup[sel].sum()/sup.sum()), share_l1=float(l1[sel].sum()/l1.sum()), share_var=float(l2[sel].sum()/l2.sum()),
                     mean_P=float(np.mean(Pl)), mean_gain=float(np.mean(gain)), lam_min=float(lam[sel].min()), lam_med=float(np.median(lam[sel]))))
    r = rows[-1]; print(f"q in [{lo},{hi}): dirs {r['ndir']:5d} share sup {r['share_sup']:.3f} l1 {r['share_l1']:.3f} var {r['share_var']:.3f} | mean p'-range {r['mean_P']:.0f} pair-bound/trivial {r['mean_gain']:.3f} | lambda min {r['lam_min']:.3f} med {r['lam_med']:.2f}")
out['rows'] = rows
# threshold q* = where the inner sum becomes trivial under (1/6,2/3); and the share of the trivial bound above it
thr = None
for r in rows:
    if r['mean_gain'] >= 0.999 and thr is None: thr = r['qlo']
print("first dyadic q-range with no exponent-pair gain:", thr)
# second-derivative parameter of the inner sum: lambda2 = |f''| = sqrt(q Y) p'^(-3/2)/2 ; fraction of weight with lambda2 < 1/4
lam2 = 0.5*np.sqrt(Q*(Y0+1.0))*Pp.astype(float)**(-1.5)
for c in (0.25, 1, 4):
    print(f"share of trivial sup-bound with lambda2 < {c}: {sup[lam2 < c].sum()/sup.sum():.3f} (dirs {int((lam2<c).sum())})")
out['lam2_share'] = {str(c): float(sup[lam2 < c].sum()/sup.sum()) for c in (0.25,1,4)}
# by lambda (depth): share of trivial bound
for lo_, hi_ in ((0,0.1),(0.1,0.5),(0.5,1),(1,2),(2,4),(4,8),(8,40)):
    s_ = (lam>=lo_)&(lam<hi_)
    print(f"lambda [{lo_},{hi_}): dirs {int(s_.sum()):5d} share sup {sup[s_].sum()/sup.sum():.3f} var {l2[s_].sum()/l2.sum():.3f}")
json.dump(out, open(f"ranges_{Y0}.json","w"), indent=1)
