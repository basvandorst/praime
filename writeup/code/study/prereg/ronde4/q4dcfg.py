import sys
from itertools import product

def deg(a):
    return a.bit_length()-1

def pmul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1; b>>=1
    return r

def pmod(a,b):
    db=deg(b)
    while a and deg(a)>=db:
        a^=b<<(deg(a)-db)
    return a

def irred(f):
    d=deg(f)
    if d<1: return False
    g=2
    while 2*deg(g)<=d:
        if pmod(f,g)==0: return False
        g+=1
    return True

m=int(sys.argv[1])
primes=[f for d in range(2,m) for f in range(1<<d,1<<(d+1)) if irred(f)]

def s1(d):
    return 128/81 if d==2 else 2/(2**d-4)
def s2(d):
    return -192/81 if d==2 else -3/(2**d-4)

def countstar(p,r,u,w):
    P=deg(p)+deg(w); R=deg(r)+deg(w); U=deg(u)
    tot=0
    for h in range(1,1<<m):
        if pmod(h,pmul(p,w))!=0: continue
        for k in range(1,1<<m):
            if k==h: continue
            if pmod(k,pmul(r,w))!=0: continue
            if pmod(h^k,u)!=0: continue
            tot+=1
    return tot

def formula(P,R,U,W):
    mp=m-W
    S=P+R+U
    e=sorted([P,R,U])
    if e[0]+e[1]<=mp:
        Ns=2**(2*mp-S)
    else:
        dmax=min(e[0]+e[1], S//2)
        Ns=2**max(0,mp-dmax)
    degen=2**max(0,mp-R-U)+2**max(0,mp-P-U)+2**max(0,mp-P-R)-2
    return Ns-degen, Ns

tot=0.0
nbad=0
cfgs=0
def rec(i,p,r,u,w,wt):
    global tot,nbad,cfgs
    P=deg(p)+deg(w); R=deg(r)+deg(w); U=deg(u); W=deg(w)
    if max(P,R,U)+0 > m-1: return
    if i==len(primes):
        mp=m-W
        if max(P-W,R-W,U) > mp-1: return
        f,Ns=formula(P-W,R-W,U,W)
        ex=countstar(p,r,u,w)
        cfgs+=1
        if ex!=f:
            nbad+=1
            if nbad<=20: print("MISMATCH p,r,u,w=",p,r,u,w,"P,R,U,W=",P-W,R-W,U,W,"formula",f,"exact",ex)
        tot+=wt*ex
        return
    f=primes[i]; d=deg(f)
    if d>=3:
        rec(i+1,p,r,u,w,wt)
    rec(i+1,pmul(p,f),r,u,w,wt*s1(d))
    rec(i+1,p,pmul(r,f),u,w,wt*s1(d))
    rec(i+1,p,r,pmul(u,f),w,wt*s1(d))
    rec(i+1,p,r,u,pmul(w,f),wt*s2(d))

rec(0,1,1,1,1,1.0)
print("m",m,"configs",cfgs,"mismatches",nbad,"sum",tot)
