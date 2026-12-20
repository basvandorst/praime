import sys,json,time,math
import gmpy2
from gmpy2 import mpz,powmod,gcd,is_prime
m=int(sys.argv[1]); t0=int(sys.argv[2]); tmax=int(sys.argv[3])
ch={int(k):v for k,v in json.load(open('h0398_cover.json')).items()}
P=math.prod(ch); res=[]; mods=[]
for p,b in ch.items():
    res.append(((b-1)*pow(10,-(m+1),p))%p); mods.append(p)
from sympy.ntheory.modular import crt
A0=int(crt(mods,res)[0])
SP=mpz(1)
for q in range(2,200000):
    if gmpy2.is_prime(q): SP*=q
def composite(x):
    g=gcd(x,SP)
    if g>1 and g<x: return True
    return powmod(2,x-1,x)!=1
T=mpz(10)**m; T1=T*10
start=time.time()
for t in range(t0,tmax):
    if time.time()-start>100: print('timeout at t',t); break
    A=A0+t*P
    N=A*T+1
    if not composite(N) is False: 
        if composite(N): continue
    sA=str(A)
    B=A*T1+1
    bad=None
    if not composite(B): bad='c0'
    if bad is None:
        for k in range(1,m+1):
            pk=mpz(10)**k
            for c in range(1,10):
                x=B+c*pk
                if not composite(x): bad=('zero',k,c); break
            if bad: break
    if bad is None:
        for i in range(1,len(sA)):
            for c in '0123456789':
                x=mpz(sA[:i]+c+sA[i:])*T+1
                if not composite(x): bad=('A',i,c); break
            if bad: break
    print('t',t,'Nprp digits',len(str(N)),'bad',bad,round(time.time()-start,1),flush=True)
    if bad is None:
        print('FOUND t=',t); print('A=',A); break
