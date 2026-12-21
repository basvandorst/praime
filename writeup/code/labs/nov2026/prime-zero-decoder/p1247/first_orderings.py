# Smallest prime p at which the counts of primes <= p ending in 1, 3, 7, 9 are strictly decreasing in a given order.
import numpy as np, math, sys, time, itertools
LIMIT=int(float(sys.argv[1])) if len(sys.argv)>1 else 700_000_000
SEG=20_000_000
base=np.ones(int(math.isqrt(LIMIT))+2,dtype=bool); base[:2]=False
for i in range(2,int(math.isqrt(len(base)))+1):
    if base[i]: base[i*i::i]=False
bp=np.nonzero(base)[0]
cnt=np.zeros(4,dtype=np.int64); DIG=np.array([1,3,7,9]); idx={1:0,3:1,7:2,9:3}
first={}; t0=time.time()
lo=0
while lo<LIMIT:
    hi=min(lo+SEG,LIMIT); seg=np.ones(hi-lo,dtype=bool)
    if lo==0: seg[:2]=False
    for p in bp:
        if p*p>=hi: break
        st=max(p*p,((lo+p-1)//p)*p); seg[st-lo::p]=False
    pr=np.nonzero(seg)[0]+lo
    pr=pr[(pr!=2)&(pr!=5)]
    d=pr%10
    C=np.empty((len(pr),4),dtype=np.int64)
    for j,dg in enumerate(DIG): C[:,j]=cnt[j]+np.cumsum(d==dg)
    cnt=C[-1].copy()
    order=np.argsort(-C,axis=1,kind="stable"); srt=np.take_along_axis(C,order,axis=1)
    strict=(srt[:,0]>srt[:,1])&(srt[:,1]>srt[:,2])&(srt[:,2]>srt[:,3])
    code=(DIG[order]*np.array([1000,100,10,1])).sum(axis=1)
    for cd in np.unique(code[strict]):
        if int(cd) not in first:
            k=np.nonzero(strict&(code==cd))[0][0]; first[int(cd)]=(int(pr[k]),tuple(int(v) for v in C[k]))
    lo=hi
print(f"sieved to {LIMIT:.3e} in {time.time()-t0:.0f}s; counts (1,3,7,9) at the end: {tuple(int(v) for v in cnt)}")
for cd,(p,c) in sorted(first.items(),key=lambda kv:kv[1][0]): print(cd,p,*c)
print("orderings not seen:",sorted(int("".join(map(str,q))) for q in itertools.permutations((1,3,7,9)) if int("".join(map(str,q))) not in first))
