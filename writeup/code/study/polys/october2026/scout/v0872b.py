import sys, time, gmpy2
from gmpy2 import mpz, is_prime, isqrt
from sympy import factorint
t0=time.time()
DMAX=int(sys.argv[1]); LO=mpz(10)**int(sys.argv[2]); HI=mpz(10)**int(sys.argv[3])
def squarefree(n):
    return all(e==1 for e in factorint(n).values())
cands=0; eqs=0; best=None
for D in range(2,DMAX+1):
    if time.time()-t0>75: print("time cap at D",D); break
    r=isqrt(D)
    if r*r==D or not squarefree(D): continue
    m,d,a=0,1,int(r); a0=int(r)
    p0,p1=1,int(a); q0,q1=0,1
    unit=None; found={}
    steps=0
    while steps<1500:
        N=p1*p1-D*q1*q1
        if abs(N)==1 and unit is None: unit=(p1,q1)
        if abs(N)>1 and D%abs(N)==0 and p1%abs(N)==0:
            Q=abs(N); found.setdefault(Q,(p1//Q,q1))
        if unit is not None and steps>0 and a==2*a0: break
        m=d*a-m; d=(D-m*m)//d; a=(a0+m)//d
        p0,p1=p1,a*p1+p0; q0,q1=q1,a*q1+q0; steps+=1
    if unit is None: continue
    u,v=mpz(unit[0]),mpz(unit[1])
    for Q,(x,y) in found.items():
        Qp=D//Q; x,y=mpz(x),mpz(y); eqs+=1
        while x<HI:
            if x>=LO:
                cands+=1
                if is_prime(x) and is_prime(y):
                    n1=Q*x*x; n2=Qp*y*y
                    assert abs(n1-n2)==1
                    lo=min(n1,n2); print("HIT D=%d Q=%d Q'=%d x digits %d y digits %d n digits %d"%(D,Q,Qp,len(str(x)),len(str(y)),len(str(lo))))
                    print("x=",x); print("y=",y)
                    if best is None or lo>best[0]: best=(lo,Q,Qp,x,y)
            x,y=x*u+Qp*y*v,y*u+Q*x*v
print("equations",eqs,"candidates",cands,"time",round(time.time()-t0,1))
if best: print("best n digits",len(str(best[0])),"n =",best[0])
