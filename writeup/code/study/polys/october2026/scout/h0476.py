import gmpy2, sys, time
from gmpy2 import mpz
def chain(seed):
    x=mpz(seed); c=0; best=0
    while x>1:
        if x%2:
            if gmpy2.is_prime(x,25): c+=1
            else: best=max(best,c); c=0
        x = 3*x+1 if x%2 else x//2
    return max(best,c)
top=mpz(711868714549)
print("base chain", chain(top))
W=int(sys.argv[1]); K=int(sys.argv[2]); levels=int(sys.argv[3])
front=[top]
t0=time.time()
deep=None
for lev in range(levels):
    if time.time()-t0>90: break
    cand=[]
    for p in front:
        for k in range(1,K+1):
            v=p*(mpz(1)<<k)-1
            if v%3: continue
            q=v//3
            if q%2==0: continue
            if gmpy2.is_prime(q,2): cand.append(q)
    cand=sorted(set(cand))[:W]
    if not cand: print("dead"); break
    front=cand; deep=(17+lev,cand[0])
    print("level",17+lev,"n",len(cand),"min bits",cand[0].bit_length(),"max bits",cand[-1].bit_length(),"t=%.1f"%(time.time()-t0),flush=True)
best=deep[1]; print("level",deep[0])
print("seed",best)
print("chain",chain(best))
