"""Held-out P3: Fourier structurelessness of S at the held-out Y (full k-range, exact S)."""
import sys, os, math, random, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from bulk import piece, split, fourier, chi2p
rnd = random.Random(31337); Y = rnd.randrange(10**13, 2*10**13)
print("held-out Y =", Y)
r2 = random.Random(14); A = math.isqrt(Y); rows=[]
done = 0
while done < 5:
    x0 = r2.randrange(A, 2*A); l, D, r = piece(Y, x0)
    if l > 32000: continue
    for m in (1, 2, 4):
        M = max(2, round(m*math.sqrt(l)))
        sm, sp = split(r, D, M); S = sorted(set(sm)|set(sp))
        if len(S) < 10: continue
        F, Fr = fourier(S, l, r2)
        rows.append(dict(x0=x0, l=l, M=M, nS=len(S), F=F, Frand=Fr,
                         ratio=F/Fr, chi2p=chi2p(S, l)))
    done += 1
rat=[d['ratio'] for d in rows]; ps=[d['chi2p'] for d in rows]
print(f"P3 held out: F(S)/F(rand) median {np.median(rat):.4f}  [{min(rat):.3f},{max(rat):.3f}]  n={len(rat)}")
print(f"P3b held out: chi2 p>0.05 in {sum(1 for p in ps if p>0.05)/len(ps):.4f}  median p {np.median(ps):.4f}")
json.dump(rows, open('hofour.json','w'))
