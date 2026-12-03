"""
Round 12 (matched null): theta_eff of the resonance preparation, measured across an ensemble of N.

s_k = dist(4Nk, nearest square) [exact int].  s_min(X)=min_{k<=X} s_k.  theta_eff: s_min = C X^(-theta_eff).
The object dist(4Nk,.) does not care whether N is prime/semiprime/random -- so the MATCHED null is simply
OTHER values of N (same magnitude, same AP construction). Question: is theta_eff ever > 1/2, or universally 1/2?
 - theta_eff clusters at 1/2 for ALL N  => resonance is NOT an exponent effect (square-root cancellation holds);
   any benefit is a bounded CONSTANT (the study's ~3-4x count clustering) -> improves N^(1/5) constant only.
 - semiprime N systematically > random N'  => structure specific to semiprimes (would be a real signal).
"""
import math
from math import isqrt
import random, statistics
import sympy

def smin_curve(N, Xmax, cps):
    best=None; out=[]; it=iter(cps); nxt=next(it)
    for k in range(1,Xmax+1):
        v=4*k*N; m=isqrt(v); s=min(v-m*m,(m+1)*(m+1)-v)
        if best is None or s<best: best=s
        if k==nxt:
            out.append((k,best))
            try: nxt=next(it)
            except StopIteration: break
    return out

def theta_of(N, Xmax, cps):
    pts=smin_curve(N,Xmax,cps)
    xs=[math.log(x) for x,_ in pts]; ys=[math.log(max(s,1)) for _,s in pts]
    n=len(xs);mx=sum(xs)/n;my=sum(ys)/n
    num=sum((xs[i]-mx)*(ys[i]-my) for i in range(n)); den=sum((xs[i]-mx)**2 for i in range(n))
    return -num/den, pts[-1][1]

def rp(bits,rr):
    while True:
        x=rr.getrandbits(bits)|(1<<(bits-1))|1
        if sympy.isprime(x): return x

if __name__=="__main__":
    Xmax=10**7
    cps=sorted(set(int(10**(3+0.2*j)) for j in range(0,int((math.log10(Xmax)-3)/0.2)+1)) | {Xmax})
    cps=[c for c in cps if c<=Xmax]
    rr=random.Random(2026)
    print("theta_eff of s_min = min_k<=1e7 dist(4Nk, square).  [random-cancellation predicts 0.500]\n")

    print("== SEMIPRIME N (60-bit) ==")
    semi=[]
    for i in range(6):
        N=rp(30,rr)*rp(30,rr); th,sm=theta_of(N,Xmax,cps); semi.append(th)
        print(f"  N={N}  theta_eff={th:.3f}  s_min={sm:,}")
    print(f"  --> semiprime theta_eff = {statistics.mean(semi):.3f} +- {statistics.pstdev(semi):.3f}")

    print("\n== RANDOM N' (60-bit, not necessarily prime) -- matched null ==")
    nul=[]
    for i in range(6):
        Np=rr.getrandbits(60)|1; th,sm=theta_of(Np,Xmax,cps); nul.append(th)
        print(f"  N'={Np}  theta_eff={th:.3f}  s_min={sm:,}")
    print(f"  --> random-N' theta_eff = {statistics.mean(nul):.3f} +- {statistics.pstdev(nul):.3f}")

    print("\n== the CHALLENGE N (50-bit) ==")
    th,sm=theta_of(860510113795463,Xmax,cps); print(f"  theta_eff={th:.3f}  s_min={sm:,}")

    import numpy as np
    z=(statistics.mean(semi)-statistics.mean(nul))/math.sqrt(statistics.pvariance(semi)/len(semi)+statistics.pvariance(nul)/len(nul)+1e-12)
    print(f"\nsemiprime vs random-N' theta_eff:  z = {z:+.2f}")
    print("VERDICT:", "semiprimes special (signal)" if z>2 else
          "no difference; theta_eff ~ 1/2 universal => resonance is a CONSTANT, not an exponent (NO N^(<1/5))")
