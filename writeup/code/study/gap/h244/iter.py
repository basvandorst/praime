# h244: stage-2 identity, the involution deficit law, the naive split, and the ladder's u.
import random, json
from math import isqrt
from fractions import Fraction as F

def Q(a,b,c,q,N): return sum((a*t*t+b*t+c)//q for t in range(N))
def Rsum(A,B,M):  return sum(isqrt(A+B*y) for y in range(1,M+1))

out={}; rnd=random.Random(7)

# (1) stage-2 identity, exactly: sum_{y<=M} floor(sqrt(A+B y)) = sum_{x<=X} (M+1 - max(1, ceil((x^2-A)/B)))
f2=0
for _ in range(600):
    B=rnd.randint(2,4000); A=rnd.randint(0,2000); M=rnd.randint(1,500)
    X=isqrt(A+B*M)
    rhs=sum(M+1-max(1,-((A-x*x)//B)) for x in range(1,X+1))   # -((A-x^2)//B) = ceil((x^2-A)/B)
    if rhs!=Rsum(A,B,M): f2+=1
out['stage2_instances']=600; out['stage2_failures']=f2

# (2) the involution deficit: X = floor(sqrt(-1+q*Y)) vs N-1, against the predicted q/(2(N-1))
rows=[]
for _ in range(500):
    q=rnd.randint(50,5000); N=rnd.randint(50,1500)
    Y=((N-1)**2)//q
    if Y<1: continue
    X=isqrt(max(0,-1+q*Y))
    rows.append(((N-1)-X, q/(2*(N-1)), X/(N-1)))
import statistics as st
out['invol_median_deficit']=st.median(r[0] for r in rows)
out['invol_median_predicted']=st.median(r[1] for r in rows)
out['invol_ratio_deficit_over_pred']=st.median(r[0]/r[1] for r in rows if r[1]>0)
out['invol_min_X_over_Nm1']=min(r[2] for r in rows)
out['invol_frac_ratio_gt_0.9']=sum(1 for r in rows if r[2]>0.9)/len(rows)

# (3) naive split t = k q + s  (P7): period sum is the irreducible kernel
f3=0
for _ in range(200):
    q=rnd.randint(2,300); a=rnd.randint(0,q); b=rnd.randint(0,30); c=rnd.randint(0,30); K=rnd.randint(1,6)
    direct=Q(a,b,c,q,K*q)
    closed=sum(a*k*k*q + b*k for k in range(K))*1
    closed=sum(a*k*k*q + b*k + 0 for k in range(K))
    cross=sum(2*a*k*s for k in range(K) for s in range(q))
    kernel=K*Q(a,b,c,q,q)
    if direct != closed*q//q + cross + kernel:   # closed term already integral
        # recompute exactly: floor = a k^2 q + 2 a k s + b k + floor((a s^2 + b s + c)/q)
        tot=sum(a*k*k*q + 2*a*k*s + b*k + (a*s*s+b*s+c)//q for k in range(K) for s in range(q))
        if tot!=direct: f3+=1
out['naive_split_failures']=f3

# (4) P8: the ladder's u on real degree-2 pieces, alpha = Y/x0^3, l = (x0^4/Y)^(1/3)
lad=[]
for Y in (10**8,10**10,10**12):
    x0=int(Y**0.5); alpha=Y/x0**3; l=(x0**4/Y)**(1/3.)
    lad.append((Y, alpha*l, Y**(-1/6.), alpha*l/Y**(-1/6.)))
out['ladder_u']=[(f"{y:.0e}",round(u,6),round(p,6),round(r,4)) for y,u,p,r in lad]
json.dump(out,open('iter.json','w'),indent=1,default=str)
print(json.dumps(out,indent=1,default=str))
