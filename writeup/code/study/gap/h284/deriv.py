"""P7: derivatives in k of the actual phase f(k) = 2 sqrt(Y (n k + j)/k) at the measured (n,j,k)."""
import sys, os, json, math, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'h280'))
from passlib import block_passages
from mpmath import mp, mpf, sqrt, diff
mp.dps = 40
out = {}
for Y in (10**8, 10**10, 10**12):
    d = block_passages(Y, 1.0); nar = d['narrow']
    k = d['k'][nar]; n = d['n'][nar]; j = d['j'][nar]
    sel = np.argsort(k)[::max(1, len(k)//12)][:12]
    Y13 = Y**(1/3); rows = []
    for i in sel:
        kk, nn, jj = int(k[i]), int(n[i]), int(j[i])
        if kk == 0 or nn*kk + jj <= 0: continue
        f = lambda t: 2*sqrt(mpf(Y)*(mpf(nn)*t + mpf(jj))/t)
        ds = [float(abs(diff(f, mpf(kk), r))) for r in (1,2,3,4)]
        rows.append(dict(k=kk, n=nn, j=jj, d1=ds[0], d2=ds[1], d3=ds[2], d4=ds[3],
                         d2_over_Y13=ds[1]/Y13,
                         # smooth-model comparison: r! / k^r * sqrt(Y) (no cancellation)
                         d2_model=float(math.factorial(2)/kk**2*math.sqrt(Y)),
                         d3_over_d2_times_k=ds[2]/ds[1]*kk, d4_over_d3_times_k=ds[3]/ds[2]*kk))
    med = lambda key: float(np.median([r[key] for r in rows]))
    out[str(Y)] = dict(n=len(rows), d2_over_Y13_med=med('d2_over_Y13'),
                       d1_med=med('d1'), d2_med=med('d2'),
                       d3k_over_d2_med=med('d3_over_d2_times_k'),
                       d4k_over_d3_med=med('d4_over_d3_times_k'),
                       d2_model_med=med('d2_model'), rows=rows[:4])
    print(Y, json.dumps({kk: out[str(Y)][kk] for kk in out[str(Y)] if kk != 'rows'}))
json.dump(out, open('deriv.json','w'), indent=1)
