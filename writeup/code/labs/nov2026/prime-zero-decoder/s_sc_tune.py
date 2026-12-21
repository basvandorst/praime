import sys
from s_selfcorrect import *
for f in (0.143,0.125):
    for amb,H in ((0.2,10),(0.3,10),(0.3,16),(0.3,24),(0.4,16)):
        out=[]
        for lo,hi in ((700,3000),(3000,5000),(5000,7000),(9000,11000)):
            b=run(lo,hi,f,amb=amb,H=H); out.append(f"{lo}-{hi}: {b[0]}/{b[1]} ({b[2]})")
        print(f"zeros to {f:.3f}πn, ambiguous within {amb} of the threshold, look-ahead {H}: errors (look-aheads) "+" | ".join(out),flush=True)
