import numpy as np, sys, random
N=int(sys.argv[1]); S=int(sys.argv[2]); NP=int(sys.argv[3]); random.seed(1)
isp=np.ones(N+1,bool); isp[:2]=False
for i in range(2,int(N**.5)+1):
    if isp[i]: isp[i*i::i]=False
# sopfr table up to S
sop=np.zeros(S+1,np.int64); rem=np.arange(S+1)
for p in range(2,S+1):
    if isp[p]:
        k=p
        while k<=S:
            m=np.arange(k,S+1,k); sop[m]+=p; k*=p
s=np.arange(2,S+1); sp=sop[2:]
def preds(T):
    r=T-sp; ok=(r>0)&(r%(s+1)==0)
    q=r[ok]//(s[ok]+1); ss=s[ok]
    g=(q>=2)&isp[np.minimum(q,N)]&(q<=N)
    return list(map(int,ss[g]*q[g]))
primes=np.nonzero(isp[N//2:])[0]+N//2
best=(0,)
for t in range(NP):
    P=int(random.choice(primes))
    stack=[(P,0,[P])]
    while stack:
        T,d,path=stack.pop()
        if d>0:
            rg=P/T/d
            if rg>best[0]: best=(rg,d,T,P,path)
        if len(path)>400: continue
        for C in preds(T):
            stack.append((C,d+1,path+[C]))
print(best[:4]); print(best[4][::-1][:50])
