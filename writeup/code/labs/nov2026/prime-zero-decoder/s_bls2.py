import sys,time
from s_bls import *
Js=(9,10,11,12,13,14,15,16,18,20,21,22,23,24,25,26,28,30,33,36)
for f in (0.2,0.167):
    for lo,hi in ((1000,1400),(3000,3400),(5000,5400)):
        out=[]
        for J in Js:
            r=run(lo,hi,f,J,"bls"); out.append(f"{J}:{r[0]}")
        print(f"zeros to {f:.3f}πn, {lo}-{hi}, errors of 200 by window size | "+" ".join(out),flush=True)
