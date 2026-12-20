import sys
DD='/home/bas/tien-experimenten/nacht/w1b_discovery/data'
def deg(a): return a.bit_length()-1
def pmod(a,p):
    dp=deg(p)
    while a and deg(a)>=dp: a^=p<<(deg(a)-dp)
    return a
def primes_of(n):
    M=1<<(n-2); raw=open('%s/D_%d.bin'%(DD,n),'rb').read()
    out=[]
    for u in range(M):
        if raw[u>>3]>>(u&7)&1: out.append((1<<n)^3^(u<<1)^(u<<2))
    return out
P={n:primes_of(n) for n in (17,18,19,20)}
def X(f,a,b):
    ca={}; cb={}
    for p in P[a]: r=pmod(p,f); ca[r]=ca.get(r,0)+1
    for p in P[b]: r=pmod(p,f); cb[r]=cb.get(r,0)+1
    return sum(v*cb.get(k,0) for k,v in ca.items())
lines=[l.split() for l in open('z10.txt')]
bad=0; cnt=0
for L in lines:
    d=int(L[0]); D=int(L[1]); Phi=int(L[2]); r=int(L[4])
    if D>6: continue
    if r==1: facs=[d]
    else:
        facs=[q for q in (7,11,13,19,25,31,37,41,47,55,59,61) if pmod(d,q)==0]
    bar=L.index('|',L.index('|')+1)
    C=[float(x) for x in L[bar+1:]]
    for a in (17,18,19):
        for l in (0,1,2,3):
            b=a+l
            if b>20: continue
            tot=0
            from itertools import combinations
            for k in range(len(facs)+1):
                for sub in combinations(facs,k):
                    f=1
                    for q in sub:
                        g=0;x=f
                        while q:
                            if q&1: g^=x
                            q>>=1; x<<=1
                        f=g
                    ph=1
                    for q in sub: ph*=(1<<deg(q))-1
                    sign=(-1)**(len(facs)-k)
                    tot+=sign*ph*(X(f,a,b) if f>1 else len(P[a])*len(P[b]))
            z=C[(a-17)*4+l]; cnt+=1
            if abs(z-tot)>1e-6*max(1,abs(tot)): bad+=1; print('MISMATCH',d,a,b,z,tot)
print('gate checked',cnt,'bad',bad)
