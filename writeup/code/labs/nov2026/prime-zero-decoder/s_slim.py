import sys,time
from s_decode4 import *
for kw in (dict(P=500,step=1.0),dict(P=500,step=1.0,J=10),dict(P=300,step=1.0,J=10),dict(P=500,step=1.0,J=8)):
    tot=err=0; t=time.time(); bad=[]
    for lo,hi in ((5,1500),(6000,6800),(14000,14800)):
        r=decode4(lo,hi,0.2*math.pi,CANDS["odd"],wdecay=0.25,**kw); err+=r[0]; tot+=r[1]; bad+=r[2][:4]
    print(f"{kw}: errors {err} of {tot} {bad} [{time.time()-t:.0f}s]",flush=True)
