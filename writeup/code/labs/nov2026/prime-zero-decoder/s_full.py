import sys,time
from s_decode4 import *
t=time.time(); lo,hi,f=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])
r=decode4(lo,hi,f*math.pi,CANDS[sys.argv[4]],beta=0.0,wdecay=0.25)
print(f"continuous run {sys.argv[4]} {lo}-{hi} at {f} pi n: errors {r[0]} of {r[1]} {r[2][:10]}  zeros used at the top: {(G<=f*math.pi*hi).sum()}  [{time.time()-t:.0f}s]")
