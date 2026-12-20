import sys, random, gmpy2
sys.setrecursionlimit(10000)
n=int(sys.argv[1]); seed=int(sys.argv[2]); LO=int(sys.argv[3]); HI=int(sys.argv[4])
random.seed(seed)
CAP=int(sys.argv[6]) if len(sys.argv)>6 else 40
cells=[(i,j) for i in range(n) for j in range(i+1)]
idx={c:k for k,c in enumerate(cells)}
W={}
for i in range(n):
    for j in range(i+1): W[(n,i,j)]={idx[(i,j)]:1}
for lev in range(n-1,0,-1):
    for i in range(lev):
        for j in range(i+1):
            d={}
            for (a,b) in [(i,j),(i+1,j),(i+1,j+1)]:
                for k,v in W[(lev+1,a,b)].items(): d[k]=d.get(k,0)+v
            W[(lev,i,j)]=d
uppers=[(k,W[k]) for k in W if k[0]<n]
def pattern(p,tries=20000):
    best=None
    for t in range(tries):
        r=[random.randrange(1,p) for _ in cells]
        for it in range(200):
            bad=[u for u in uppers if sum(v*r[k] for k,v in u[1].items())%p==0]
            if not bad: return r
            k=random.choice(list(random.choice(bad)[1].keys())); r[k]=random.randrange(1,p)
    return None
mods=[int(x) for x in sys.argv[5].split(",")]
pats={}
for p in mods:
    r=pattern(p)
    if r: pats[p]=r
print("patterns found for",list(pats), flush=True)
M=1
for p in pats: M*=p
pool={}
primes=[q for q in range(LO,HI) if gmpy2.is_prime(q)]
for k in range(len(cells)):
    pool[k]=[q for q in primes if all(q%p==pats[p][k] for p in pats)]
print("min pool",min(len(v) for v in pool.values()), flush=True)
order=list(range(len(cells)))
trig={}
done_at={}
for key,d in uppers: done_at.setdefault(max(d.keys()),[]).append((key,d))
val=[0]*len(cells); used=set(); nodes=[0]
def dfs(pos):
    nodes[0]+=1
    if nodes[0]>4_000_000: raise SystemExit("node limit")
    if pos==len(cells): return True
    cand=pool[pos][:]; random.shuffle(cand)
    for q in cand[:CAP]:
        if q in used: continue
        val[pos]=q; ok=True; newv=[]
        for key,d in done_at.get(pos,[]):
            s=sum(v*val[k] for k,v in d.items())
            if s in used or s in newv or not gmpy2.is_prime(s): ok=False;break
            newv.append(s)
        if not ok: continue
        used.add(q); used.update(newv)
        if dfs(pos+1): return True
        used.discard(q); used.difference_update(newv)
    return False
if dfs(0):
    print("SOLUTION n=",n,"nodes",nodes[0])
    for lev in range(1,n+1):
        print("level",lev,[[ sum(v*val[k] for k,v in W[(lev,i,j)].items()) for j in range(i+1)] for i in range(lev)])
    print("BOTTOM",[[val[idx[(i,j)]] for j in range(i+1)] for i in range(n)])
