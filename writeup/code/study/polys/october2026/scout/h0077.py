import sys, random, gmpy2
R=int(sys.argv[1]); seed=int(sys.argv[2]); M=int(sys.argv[3]); a=int(sys.argv[4]); CAP=int(sys.argv[5]); SCAN=int(sys.argv[6]); TOPS=int(sys.argv[7])
random.seed(seed)
isp=gmpy2.is_prime
nodes=[0]; D={}; WN={}
def extend(row,used):
    r=len(row); c=[0]*(r+1); s=[0]*(r+1); s[0]=1
    for i in range(r): c[i+1]=2*row[i]-c[i]; s[i+1]=-s[i]
    lo=3; hi=None
    for i in range(1,r+1):
        if s[i]==1: lo=max(lo,-c[i]+3)
        else: hi=c[i]-3 if hi is None else min(hi,c[i]-3)
    if hi is None or lo>hi: return []
    m2=2*M
    start=lo+((a-lo)%m2)
    n=(hi-start)//m2+1
    WN.setdefault(r,[]).append(max(n,0))
    if n<=0: return []
    ks=range(n) if n<=SCAN else random.sample(range(n),SCAN)
    out=[]
    for k in ks:
        x0=start+k*m2
        xs=[s[i]*x0+c[i] for i in range(r+1)]
        if all(isp(x) for x in xs) and len(set(xs))==r+1 and not (set(xs)&used):
            out.append(xs)
            if len(out)>=4*CAP: break
    out.sort(key=lambda xs:-wsize(xs))
    return out[:CAP]
def wsize(row):
    r=len(row); c=[0]*(r+1); s=[0]*(r+1); s[0]=1
    for i in range(r): c[i+1]=2*row[i]-c[i]; s[i+1]=-s[i]
    lo=3; hi=None
    for i in range(1,r+1):
        if s[i]==1: lo=max(lo,-c[i]+3)
        else: hi=c[i]-3 if hi is None else min(hi,c[i]-3)
    return -1 if hi is None else hi-lo
def dfs(rows,used):
    nodes[0]+=1
    D[len(rows)]=D.get(len(rows),0)+1
    if len(rows)==R: return rows
    for xs in extend(rows[-1],used):
        res=dfs(rows+[xs],used|set(xs))
        if res: return res
    return None
B=int(sys.argv[8]) if len(sys.argv)>8 else 0
B=B-(B-a)%(2*M)
tops=[t for t in range(B,B+2*M*TOPS,2*M) if isp(t)]
for t in tops:
    res=dfs([[t]],{t})
    if res:
        for r in res: print(r)
        print("TOTAL",sum(map(sum,res)),"MAX",max(map(max,res)),"nodes",nodes[0]); break
else: print("none, nodes",nodes[0],sorted(D.items()), {k:(len(v),sum(v)//len(v),sorted(v)[len(v)//2]) for k,v in sorted(WN.items())})
