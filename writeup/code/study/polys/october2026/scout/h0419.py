import sys,random,time,math
from sympy import isprime
MINV2=int(sys.argv[4]) if len(sys.argv)>4 else 0
P=int(sys.argv[1]); L=int(float(sys.argv[2])); seed=int(sys.argv[3]); random.seed(seed)
PR=[2,3,5,7]
def val(n,p):
    e=0
    while n%p==0: n//=p; e+=1
    return e
cands=[]
sm=[1]
for p in PR:
    new=[]
    for s in sm:
        x=s
        while x<=L+1: new.append(x); x*=p
    sm=new
for s in sorted(set(sm)):
    q=s-1
    if q>=2 and isprime(q) and val(q+1,2)>=MINV2: cands.append(q)
vec={q:(q,val(q+1,2)-P,val(q+1,3),val(q+1,5),val(q+1,7)) for q in cands}
print(len(cands),'candidates',file=sys.stderr)
Ss=sorted(s for s in set(sm) if L//20<=s<=L)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def subsets(items):
    d={(0,0,0,0,0):[]}
    for q in items:
        v=vec[q]
        nd={}
        for k,lst in d.items():
            nk=add(k,v)
            if nk[0]>Lcur: continue
            if nk not in d and nk not in nd: nd[nk]=lst+[q]
        d.update(nd)
    return d
start=time.time()
while time.time()-start<100:
    S=random.choice(Ss)
    tgt=(S,P*val(S,2),P*val(S,3),P*val(S,5),P*val(S,7))
    Lcur=S
    pool=[q for q in cands if q<S]
    if len(pool)<20: continue
    random.shuffle(pool)
    nb=random.randint(0,max(0,len(pool)-34))
    base=pool[:nb]
    bv=(0,0,0,0,0)
    for q in base: bv=add(bv,vec[q])
    if bv[0]>S: continue
    R=sub(tgt,bv)
    rest=pool[nb:nb+34]
    Lcur=R[0]
    h1=subsets(rest[:17]); h2=subsets(rest[17:])
    for k,l1 in h1.items():
        need=sub(R,k)
        if need in h2:
            Q=sorted(base+l1+h2[need])
            N=math.prod(Q); s=sum(Q)
            sig=math.prod(q+1 for q in Q)
            ok= sig==(s*2**len(Q))**P
            print('FOUND P',P,'S',S,'k',len(Q),'ok',ok); print(Q); print('N=',N); sys.exit()
print('none')
