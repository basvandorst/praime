import sys,itertools
q=int(sys.argv[1]); n=int(sys.argv[2]); S0=float(sys.argv[3]); N=q**n
def dig(x,L): 
    r=[]
    for _ in range(L): r.append(x%q); x//=q
    return r
def undig(d): 
    v=0
    for c in reversed(d): v=v*q+c
    return v
def mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%q
    return r
# monic polys of degree d as digit lists (low first)
def monics(d): 
    for low in itertools.product(range(q),repeat=d): yield list(low)+[1]
irr={}
comp=set()
for d in range(1,n+1):
    irr[d]=[]
    for p in monics(d):
        if tuple(p) not in comp: irr[d].append(p)
    for e in range(1,n-d+1):
        if e>d: break
        for a in irr.get(e,[]) if e<=d else []:
            pass
    # mark products of this degree's irreducibles and all monics up to total degree n
    for p in irr[d]:
        for e in range(d,n-d+1):
            for m in monics(e): comp.add(tuple(mul(p,m)))
P=[undig(p[:n]) for p in irr[n]]; I=len(P); base=I*I/N
A=[0]*N
PD=[dig(x,n) for x in P]
for a in PD:
    for b in PD:
        g=undig([(y-x)%q for x,y in zip(a,b)]); A[g]+=1
S=[S0]*N
for d in range(1,n):
    f=(q**d-1)/(q**d-2)
    for p in irr[d]:
        for e in range(0,n-d):
            for m in itertools.product(range(q),repeat=e+1):
                if m[-1]==0: continue
                g=undig((mul(p,list(m))+[0]*n)[:n]); S[g]*=f
def ev(x,a):
    v=0
    for c in reversed(dig(x,n)): v=(v*a+c)%q
    return v
print("q",q,"n",n,"I",I,"sum S",sum(S[1:]),"pred",N-n-q/(q-1),"sum E/base",(sum(A[1:])-base*sum(S[1:]))/base)
for a in range(min(q,2)):
    cl=[0.0]*q
    for g in range(1,N): cl[ev(g,a)]+=A[g]-base*S[g]
    print("prime t-%d: class sums of E / base:"%a," ".join("%.4f"%(x/base) for x in cl)," | predicted zero class %.4f, others %.4f"%((2*q-1)/(q*(q-1)),1/q))
