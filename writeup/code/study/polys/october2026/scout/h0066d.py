import gmpy2, sys
from sympy import factorint
def sopfr(n): return sum(p*e for p,e in factorint(n).items())
start=int(sys.argv[1]); S=int(sys.argv[2])
chain=[start]
while not gmpy2.is_prime(chain[-1]): chain.append(chain[-1]+sopfr(chain[-1]))
P=chain[-1]; L=len(chain)-1
print("start",start,"L",L,"P",P,"RG",P/start/L)
sop=[0,0]+[sopfr(s) for s in range(2,S+1)]
def preds(T):
    out=[]
    for s in range(2,S+1):
        r=T-sop[s]
        if r<=0: break
        if r%(s+1): continue
        q=r//(s+1)
        if q>=2 and gmpy2.is_prime(q): out.append(s*q)
    return out
best=(P/start/L,start,L)
seen=0
for k,T in enumerate(chain[:-1]):
    depth=L-k
    stack=[(T,depth)]
    while stack:
        t,d=stack.pop(); seen+=1
        for C in preds(t):
            if C==(chain[k-1] if k>0 and t==T else -1): continue
            rg=P/C/(d+1)
            if rg>best[0]: best=(rg,C,d+1); print("better",best,flush=True)
            if P/C/(d+1)*1.5**3 > best[0]*0.2: stack.append((C,d+1))
print(best,seen)
