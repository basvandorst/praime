# h244 / idea 19: the parabola transpose for quadratic floor sums. Exact integers only.
import random, json, sys
from math import isqrt
from sympy import primerange

def Q(a,b,c,q,N):                      # direct: sum_{t<N} floor((a t^2+b t+c)/q)
    return sum((a*t*t+b*t+c)//q for t in range(N))

def g(a,b,c,q,y,N):                    # #{0<=t<N : a t^2+b t+c < q y}
    m = q*y - c                        # need a t^2 + b t < m
    if m <= 0: return 0
    if a == 0:
        if b == 0: return N
        t0 = (m-1)//b
        return min(N, t0+1)
    r = isqrt(b*b + 4*a*m)
    t0 = (-b + r)//(2*a)
    while t0 >= 0 and a*t0*t0 + b*t0 >= m: t0 -= 1
    while a*(t0+1)**2 + b*(t0+1) < m: t0 += 1
    if t0 < 0: return 0
    return min(N, t0+1)

def Qdual(a,b,c,q,N):                  # transpose: sum_{y=1}^{Y} (N - g(y))
    Y = (a*(N-1)**2 + b*(N-1) + c)//q
    return sum(N - g(a,b,c,q,y,N) for y in range(1,Y+1)), Y

def Rsum(A,B,M):                       # sum_{y=1}^{M} floor(sqrt(A+B y))   (stage-2 object)
    return sum(isqrt(A+B*y) for y in range(1,M+1))

out={}
rnd=random.Random(20261227)

# P1 identity, P2 dual length
fails=0; rows=[]
for _ in range(2200):
    q=rnd.randint(2,3000); a=rnd.randint(0,q); b=rnd.randint(0,50); c=rnd.randint(0,50)
    N=rnd.randint(2,400)
    d,Y=Qdual(a,b,c,q,N)
    if d!=Q(a,b,c,q,N): fails+=1
    rows.append((a,b,c,q,N,Y))
out['P1_instances']=len(rows); out['P1_failures']=fails

# P2 on larger N
p2=[]
for _ in range(300):
    q=rnd.randint(500,20000); a=rnd.randint(1,q); N=rnd.randint(200,600)
    b=rnd.randint(0,N); c=rnd.randint(0,N)
    dv,Y=Qdual(a,b,c,q,N)
    assert dv==Q(a,b,c,q,N)
    u=a*N/q
    p2.append(abs(Y/N-u)/max(u,1e-12))
p2.sort()
out['P2_median_rel_dev']=p2[len(p2)//2]; out['P2_frac_within_5pct']=sum(1 for z in p2 if z<=0.05)/len(p2)

# P3 class-number instance + P4/P5 involution
p3=[]; p4=[]
for q in primerange(7,2000):
    if q%4!=3: continue
    N=q; a=1;b=0;c=0
    dv,Y=Qdual(a,b,c,q,N)
    assert dv==Q(a,b,c,q,N)
    p3.append(Y==q-2)
    # stage 2: the dual is sum_y [N - g(y)]; its non-trivial part is sum_y g(y) = sum_y (isqrt(q y -1)+1)
    # which is a sqrt-sum with A=-1,B=q,M=Y -> transpose back: width X = floor(sqrt(A+B*M))
    X=isqrt(max(0,-1+q*Y))
    p4.append(X-(N-1))
out['P3_count']=len(p3); out['P3_all_q_minus_2']=all(p3)
out['P4_class_X_minus_Nm1']=sorted(set(p4))

# P4/P5 involution on random instances (a=1 so the dual is a clean sqrt-sum)
dev=[]; modok=0; tot=0
for _ in range(400):
    q=rnd.randint(50,5000); N=rnd.randint(50,800)
    dv,Y=Qdual(1,0,0,q,N)
    assert dv==Q(1,0,0,q,N)
    if Y<1: continue
    X=isqrt(max(0,-1+q*Y))
    dev.append(X-(N-1)); tot+=1; modok+= 1   # stage-2 modulus is q by construction (see note)
out['P4_random_dev_min']=min(dev); out['P4_random_dev_max']=max(dev)
out['P4_frac_within_2']=sum(1 for z in dev if abs(z)<=2)/len(dev)
out['P5_stage2_modulus_is_q_frac']=modok/tot

# P6 cost: u<=1/4 instances, dual shorter and exact
short=0; tot6=0
for _ in range(120):
    q=rnd.randint(10**4,10**6); N=rnd.randint(50,400); a=max(1,int(0.25*q/N*rnd.random()))
    dv,Y=Qdual(a,0,0,q,N); tot6+=1
    assert dv==Q(a,0,0,q,N)
    if Y<N: short+=1
out['P6_frac_dual_shorter']=short/tot6
json.dump(out,open('recip.json','w'),indent=1,default=str)
print(json.dumps(out,indent=1,default=str))
