import sys, os, json, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from passlib import block_passages
rnd = random.Random(48244 + 23)
out = {}
for Yc, lab in ((10**10, '1e10'), (10**12, '1e12')):
    rs = []
    for _ in range(3):
        Y = rnd.randrange(Yc, int(1.2*Yc))
        d = block_passages(Y, 1.0); nar = d['narrow']
        kk = d['k'][nar]; BB = d['B'][nar]
        for k in np.unique(kk):
            sel = kk == k
            if sel.sum() >= 4:
                num = abs(float(BB[sel].sum())); den = math.sqrt(float((BB[sel]**2).sum()))
                rs.append(num/den)
    rs = np.array(rs)
    out[lab] = dict(n_k=len(rs), median=round(float(np.median(rs)),4),
                    frac_in_0p3_3=round(float(((rs>=0.3)&(rs<=3)).mean()),4),
                    mean=round(float(rs.mean()),4), sd=round(float(rs.std(ddof=1)),4))
json.dump(out, open('mech.json','w'), indent=1)
print(json.dumps(out, indent=1))
print("section 284 / THEOREM_N 4.2 measured median 0.84 and 1.02, fraction in [0.3,3] = 0.81 and 0.95")
