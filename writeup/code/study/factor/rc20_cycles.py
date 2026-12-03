"""
RC20: passive large-prime CYCLE yield / percolation. As partials accumulate, track the cyclomatic number
(= usable full relations from large-prime cancellation) for 1LP vs 2LP, and whether the per-candidate yield
multiplier is a CONSTANT or grows with N.
Graph: nodes = large primes + special '1'. partial with large primes S (|S| in {1,2}) is an edge (S u {'1'} if
|S|==1). cyclomatic = edges - nodes + components (union-find). usable relations = #full + cyclomatic.
"""
import math, random
from math import isqrt
from sympy import factorint, isprime

def make_N(bits, seed):
    rng=random.Random(seed)
    def rp(b):
        while True:
            x=rng.getrandbits(b)|(1<<(b-1))|1
            if isprime(x): return x
    return rp(bits)*rp(bits)

class DSU:
    def __init__(s): s.p={}; s.comp=0
    def find(s,x):
        s.p.setdefault(x,x);
        while s.p[x]!=x: s.p[x]=s.p[s.p[x]]; x=s.p[x]
        return x
    def add(s,x):
        if x not in s.p: s.p[x]=x; s.comp+=1
    def union(s,a,b):
        s.add(a); s.add(b); ra,rb=s.find(a),s.find(b)
        if ra!=rb: s.p[ra]=rb; s.comp-=1; return False
        return True   # union within same comp => a new independent cycle

def measure(N, B, lp_bound, maxLP, ncand):
    """scan ncand QS candidates, classify by #large primes, track usable relations (full + cycles)."""
    m=isqrt(N)+1
    dsu=DSU(); dsu.add('1')
    nfull=0; cycles=0; nedge=0; checkpoints={}
    cps=set(int(ncand*f) for f in (0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0))
    for i in range(1,ncand+1):
        Q=(i+m)**2 - N
        if Q>1:
            f=factorint(Q)
            large=sorted([p for p in f if p>B])
            if len(large)==0:
                nfull+=1
            elif len(large)<=maxLP and max(large)<=lp_bound:
                nodes = large if len(large)==2 else [large[0],'1']
                if dsu.union(nodes[0],nodes[1]): cycles+=1
                nedge+=1
        if i in cps:
            checkpoints[i]=nfull+cycles
    return checkpoints, nfull, cycles

def slope_loglog(cp):
    xs=sorted(cp); ys=[cp[x] for x in xs]
    xs=[x for x,y in zip(xs,ys) if y>0]; ys=[y for y in ys if y>0]
    if len(xs)<3: return float('nan')
    lx=[math.log(x) for x in xs]; ly=[math.log(y) for y in ys]
    n=len(lx);mx=sum(lx)/n;my=sum(ly)/n
    num=sum((lx[i]-mx)*(ly[i]-my) for i in range(n)); den=sum((lx[i]-mx)**2 for i in range(n))
    return num/den

if __name__=="__main__":
    print("== RC20: usable-relation yield (full+cycles) per candidate; 1LP vs 2LP; constant or growing in N? ==")
    for bits,B,lpb,nc in [(24,150,1<<18,120000),(30,400,1<<20,120000),(36,900,1<<22,160000)]:
        N=make_N(bits,200+bits)
        cp1,fu1,cy1=measure(N,B,lpb,1,nc)
        cp2,fu2,cy2=measure(N,B,lpb,2,nc)
        y1=cp1[max(cp1)]; y2=cp2[max(cp2)]
        mult = y2/y1 if y1>0 else float('inf')
        print(f"  {2*bits}-bit B={B}: 1LP usable={y1} (full={fu1},cyc={cy1})  2LP usable={y2} "
              f"(full={fu2},cyc={cy2})  2LP/1LP multiplier={mult:.2f}  [slopes 1LP={slope_loglog(cp1):.2f} "
              f"2LP={slope_loglog(cp2):.2f}]", flush=True)
    print("  P20-2 test: is the 2LP/1LP multiplier FLAT across N (constant) or GROWING (exponent)?")
