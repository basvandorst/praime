import sys,time
from s_left import *
tests=[("left 1..40, 12 unknowns, ridge 0.03",list(range(1,41)),12,3e-2),("left 0..40, 16 unknowns, ridge 0.01",list(range(0,41)),16,1e-2),("left 0..60, 24 unknowns, ridge 0.01",list(range(0,61)),24,1e-2),
       ("left 0..60, 24 unknowns, ridge 0.03",list(range(0,61)),24,3e-2),("left 0..80, 32 unknowns, ridge 0.03",list(range(0,81)),32,3e-2),("left 0..80, 32 unknowns, ridge 0.1",list(range(0,81)),32,1e-1),("left 0..120, 40 unknowns, ridge 0.1",list(range(0,121)),40,1e-1)]
for f in (0.167,0.143,0.125,0.1,0.083):
    for lo,hi in ((1000,1500),(5000,5500)):
        out=[]
        for name,offs,U,lam in tests:
            r=run(lo,hi,f,offs,U,lam,P=800); out.append(f"{r[0]:3d} ({r[2]:.2f})")
        print(f"zeros to {f:.3f}πn, {lo}-{hi}: errors of 248 (spread) | "+" | ".join(out),flush=True)
print("columns:",[t[0] for t in tests])
