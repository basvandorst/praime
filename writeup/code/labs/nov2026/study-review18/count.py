import numpy as np, sys, json, time, math, gmpy2
A=int(float(sys.argv[1])); N=int(float(sys.argv[2])); SEG=min(10**8,N)
lim=int(math.isqrt(A+N))+2
s=np.ones(lim+1,bool); s[:2]=False
for i in range(2,int(lim**.5)+1):
    if s[i]: s[i*i::i]=False
P=np.nonzero(s)[0][1:]  # odd primes
cnt={}; ng=0; last=None; t0=time.time(); first=None
for a in range(A,A+N,SEG):
    # odd numbers a+1, a+3, ... (a even)
    assert a%2==0
    m=SEG//2; arr=np.ones(m,bool)   # arr[i] <-> a+1+2i
    for p in P.tolist():
        # smallest odd multiple of p >= a+1, not p itself (p<<a)
        r=(-(a+1))%p
        if r%2: r+=p
        arr[r//2::p]=False
    idx=np.nonzero(arr)[0].astype(np.int64)*2+a+1
    if first is None: first=int(idx[0])
    if last is not None: idx=np.concatenate([[last],idx])
    last=int(idx[-1]); g=np.diff(idx); ng+=len(g)
    v,c=np.unique(g[g>=200],return_counts=True)
    for x,y in zip(v.tolist(),c.tolist()): cnt[x]=cnt.get(x,0)+y
    print(a, ng, round(time.time()-t0,1), flush=True)
# spot-check endpoints
assert gmpy2.is_prime(first) and gmpy2.is_prime(last)
json.dump({'A':A,'N':N,'gaps':ng,'first':first,'last':last,'counts':cnt},open(sys.argv[3],'w'))
