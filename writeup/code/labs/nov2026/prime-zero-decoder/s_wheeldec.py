import sys,time
from s_decode4 import *
for cn,f,kw in (("6k+-1",0.15,{}),("6k+-1",0.133,{}),("coprime30",0.12,{}),("coprime30",0.1,{}),("coprime210",0.1,{}),("coprime210",0.08,{}),("odd",0.167,dict(J=14)),("odd",0.167,dict(J=15,wdecay=0.2))):
    tot=err=0; t=time.time(); bad=[]
    for lo,hi in ((11,800),(3000,3600),(9000,9600),(20000,20600)):
        r=decode4(lo,hi,f*math.pi,CANDS[cn],P=500,step=1.0,**kw)
        if r is None: bad.append(f"[{lo}: beyond our zeros]"); continue
        err+=r[0]; tot+=r[1]; bad+=r[2][:3]
    print(f"{cn:10s} {f:.3f} pi n {kw}: errors {err} of {tot} {bad} [{time.time()-t:.0f}s]",flush=True)
