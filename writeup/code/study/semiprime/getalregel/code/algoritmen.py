# Zes algoritmen voor f(n) (oneven n): tijd en piekgeheugen. A sequentieel (set) | B incrementeel r+=2k+1 (set) | C geheugenvrij (kwadraattest vanaf ceil sqrt)
# D sprong (zeef mod 720720) | E voorspellend (wortel-c, Jacobi, kubus) | F parallel (C verdeeld over 4 processen in restklassen mod 4).
import math, time, tracemalloc, sys
from multiprocessing import Pool
def issq(x):
    if x<0: return False
    r=math.isqrt(x); return r*r==x
def A(n):
    seen=set()
    for k in range(1,n):
        r=k*k%n
        if r in seen: return k
        seen.add(r)
def B(n):
    seen=set(); r=0
    for k in range(1,n):
        r+=2*k-1
        if r>=n: r-=n
        if r>=n: r%=n
        if r in seen: return k
        seen.add(r)
def C(n):
    k=math.isqrt(n); k+=(k*k<n)
    while 6*k<=n+9:
        if issq(k*k-n): return k
        k+=1
    return (n+1)//2
M=720720
SQ=bytearray(M)
for x in range(M): SQ[x*x%M]=1
def D(n):
    nm=n%M; ok=[k for k in range(M) if SQ[(k*k-nm)%M]]
    k0=math.isqrt(n); k0+=(k0*k0<n); kmax=(n+9)//6
    base=(k0//M)*M
    while base<=kmax:
        for r in ok:
            k=base+r
            if k<k0: continue
            if k>kmax: return (n+1)//2
            if issq(k*k-n): return k
        base+=M
    return (n+1)//2
def jacobi(a,n):
    a%=n; r=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5): r=-r
        a,n=n,a
        if a%4==3 and n%4==3: r=-r
        a%=n
    return r if n==1 else 0
def E(n):
    C13=[c for c in range(-13,14) if c not in (0,1) and abs(c) not in (4,9) and jacobi(c%n,n)==1]
    inv={c:pow(c%n,-1,n) for c in C13}; A_={}; rels={c:[] for c in inv}; cubes={}
    K=min(n//2,30*math.isqrt(n)+1000)
    for k in range(1,K+1):
        r=k*k%n
        if r in A_:
            m=A_[r]
            for g in (math.gcd(k-m,n),math.gcd(k+m,n)):
                if 1<g<n: return (g+n//g)//2
        r3=r*k%n
        for rr in (r3,(n-r3)%n):
            if rr in cubes:
                m=cubes[rr]
                for g in (math.gcd(k-m,n),math.gcd(k+m,n)):
                    if 1<g<n: return (g+n//g)//2
        cubes.setdefault(r3,k)
        for c,ic in inv.items():
            t=r*ic%n
            if t in A_:
                m=A_[t]
                for (k2,m2) in rels[c]:
                    g=math.gcd(k*m2-k2*m,n)
                    if 1<g<n: return (g+n//g)//2
                rels[c].append((k,m))
        A_.setdefault(r,k)
    return D(n)
def C_part(args):
    n,a,P=args; k=math.isqrt(n); k+=(k*k<n)
    while k%P!=a: k+=1
    while 6*k<=n+9:
        if issq(k*k-n): return k
        k+=P
    return None
def F(n):
    with Pool(4) as pool:
        for x in pool.imap_unordered(C_part,[(n,a,4) for a in range(4)]):
            if x: pool.terminate(); return x
    return (n+1)//2
def meet(fn,n):
    tracemalloc.start(); t=time.time(); v=fn(n); dt=time.time()-t; _,peak=tracemalloc.get_traced_memory(); tracemalloc.stop()
    return v,dt,peak/1e6
if __name__=='__main__':
    tests=[(3*333331,'3·333331 (p klein)'),(1009*1013,'1009·1013 (gebalanceerd)'),(3*33333331,'3·33333331'),(99991*100003,'99991·100003'),(3*999999937,'3·999999937')]
    if len(sys.argv)>1 and sys.argv[1]=='F':
        for n,desc in tests[3:]:
            f=(min(d for d in range(3,int(n**.5)+1,2) if n%d==0)); f=(f+n//f)//2
            v,dt,mem=meet(F,n); print(f"F (eerste treffer stopt de rest) {n} {desc}: {dt:.2f}s {mem:.1f}MB {'✓' if v==f else '✗'}",flush=True)
        sys.exit()
    print(f"{'n':>12} {'type':>22} | " + " | ".join(f"{a:>16}" for a in 'ABCDEF'))
    for n,desc in tests:
        cells=[]
        for name,fn in (('A',A),('B',B),('C',C),('D',D),('E',E),('F',F)):
            f=(min(d for d in range(3,int(n**.5)+1,2) if n%d==0)); f=(f+n//f)//2
            if name in 'AB' and n>3_000_000: cells.append(f"{'—':>16}"); continue
            if name=='C' and n>300_000_000: cells.append(f"{'—':>16}"); continue
            v,dt,mem=meet(fn,n); cells.append(f"{dt:7.2f}s {mem:5.1f}MB{'✓' if v==f else '✗'}")
        print(f"{n:>12} {desc:>22} | "+" | ".join(cells),flush=True)
