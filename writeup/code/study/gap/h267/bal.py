"""P6: does the near-divisor balance min_M[M + n_exc(1/M)] keep exponent 1/2 over RANDOM cut
points (section 288 measured 0.5234 / pooled 0.5121)?  P3(c) tally as well.
n_exc tested in exact integers: ||N_t/D|| < 1/M  <=>  M*min(rem, D-rem) < D."""
import sys; sys.path.insert(0,"/home/bas/praime/writeup/code/study/gap/h267")
import json, math, random
import numpy as np
from piece import piece
rows=[]
for Y,n,seed in [(10**8,40,31),(10**10,24,32),(10**12,10,33)]:
    A=math.isqrt(Y); rnd=random.Random(seed); got=0
    while got<n:
        x0=rnd.randrange(A//2+1,A+1)
        if Y%x0==0: continue
        ell,D,rem,Psi=piece(Y,x0)
        mn=np.minimum(rem,D-rem)
        Ms=np.arange(1,max(8,4*ell)+1,dtype=np.int64)
        # n_exc(M) = #{t : M*mn < D}; mn sorted once, tail count
        s=np.sort(mn.astype(np.float64))
        cnt=np.searchsorted(s,(D/Ms).astype(np.float64),side="left")
        tot=Ms+cnt; i=int(np.argmin(tot))
        rows.append(dict(Y=Y,x0=x0,ell=ell,bal=int(tot[i]),Mstar=int(Ms[i])))
        got+=1
L=np.array([r["ell"] for r in rows],float); B=np.array([r["bal"] for r in rows],float)
slope,inter=np.polyfit(np.log(L),np.log(B),1)
pred=2*np.sqrt(2*L)
print("P6: fitted exponent of min_M[M+n_exc] vs ell = %.4f  (const e^%.3f = %.3f)"%(slope,inter,math.exp(inter)))
print("    ratio to 2*sqrt(2 ell): med %.3f  range %.3f-%.3f"%(np.median(B/pred),min(B/pred),max(B/pred)))
for Y in (10**8,10**10,10**12):
    sub=[r for r in rows if r["Y"]==Y]
    b=np.array([r["bal"] for r in sub],float); l=np.array([r["ell"] for r in sub],float)
    print("    Y=%-14d n=%d  med ratio %.3f  M*/sqrt(ell) med %.2f"%(
        Y,len(sub),float(np.median(b/(2*np.sqrt(2*l)))),
        float(np.median([r["Mstar"]/math.sqrt(r["ell"]) for r in sub]))))
# P3(c) tally from piece.json
pj=json.load(open("piece.json"))
json.dump(dict(fit_exponent=float(slope),fit_const=float(math.exp(inter)),
    ratio_med=float(np.median(B/pred)),rows=rows),open("bal.json","w"),indent=1)
