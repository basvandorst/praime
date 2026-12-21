import sys,time
from s_mod840 import *
for f,ranges in ((0.0008,((20000,20400),(25000,25400),(31000,31400))),(0.0012,((12000,12400),(16000,16400),(20000,20400))),(0.002,((5000,5400),(8000,8400),(12000,12400))),(0.004,((4000,4400),(5000,5400)))):
    out=[]
    for lo,hi in ranges:
        r_=run(lo,hi,f,16,210,6,0.03)
        out.append(f"{lo}-{hi}: "+("needs higher zeros" if r_ is None else f"{r_[0]}/{r_[1]} (spread {r_[2]:.2f})"))
    print(f"mod 840, zeros to {f:.4f}πn | "+" | ".join(out),flush=True)
