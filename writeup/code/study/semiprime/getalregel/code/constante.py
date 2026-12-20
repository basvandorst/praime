# Constante factoren van de wortel-c-botsing. Varianten:
#  V1 C=±{2..13} (21 c's)          V2 + Jacobi-filter (c/n)=+1          V3 V2 + GF(2)-combinatie over exponentvectoren
#  V4 V2 + derdemachtsbotsing in lockstep        V5 V2 met C=±{2..30} Jacobi-gefilterd
import math, random, time
random.seed(77)
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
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
B=[-1,2,3,5,7,11,13]
def vec_of(c):
    v=0; x=c
    if x<0: v|=1; x=-x
    for i,b in enumerate(B[1:],1):
        e=0
        while x%b==0: x//=b; e+=1
        if e&1: v|=1<<i
    return v if x==1 else None
def run(n,C,kmax,gf2=False,cubes=False):
    """return (steps, ops) ; ops = aantal hash-lookups+machten als maat voor werk"""
    inv={c:pow(c%n,-1,n) for c in C if math.gcd(c,n)==1}
    A={}; rels={c:[] for c in inv}; piv={}; ops=0
    Cb={} ; cubes_seen={}
    for k in range(1,kmax+1):
        r=k*k%n; ops+=1
        if r in A:
            m=A[r]
            for g in (math.gcd(k-m,n),math.gcd(k+m,n)):
                if 1<g<n: return k,ops
        for c,ic in inv.items():
            t=r*ic%n; ops+=1
            if t in A:
                m=A[t]
                if k*k==c*m*m: continue
                for (k2,m2) in rels[c]:
                    if 1<math.gcd(k*m2-k2*m,n)<n: return k,ops
                rels[c].append((k,m))
                if gf2:
                    v=vec_of(c); combo=[(k,m,c)]
                    while v:
                        hb=v.bit_length()-1
                        if hb in piv: pv,pc=piv[hb]; v^=pv; combo=combo+pc
                        else: piv[hb]=(v,combo); break
                    if v==0 and len(combo)>1:
                        X=1;Y=1;cp=1
                        for (kk,mm,cc) in combo: X=X*kk%n; Y=Y*mm%n; cp*=cc
                        sc=math.isqrt(abs(cp))
                        if sc*sc==abs(cp):
                            Y=Y*sc%n
                            for g in (math.gcd(X-Y,n),math.gcd(X+Y,n)):
                                if 1<g<n: return k,ops
        if cubes:
            r3=pow(k,3,n); ops+=1
            for rr in (r3,(n-r3)%n):
                if rr in cubes_seen:
                    m=cubes_seen[rr]
                    for g in (math.gcd(k-m,n),math.gcd(k+m,n)):
                        if 1<g<n: return k,ops
            cubes_seen.setdefault(r3,k)
        A.setdefault(r,k)
    return None,ops
Pq=[q for q in primes(300000) if q>20000]
tests=[(random.choice([3,5,7,11,13]),random.choice(Pq)) for _ in range(100)]
C13=[c for c in range(-13,14) if c not in (0,1) and abs(c) not in (4,9)]
C30=[c for c in range(-30,31) if c not in (0,1) and abs(c) not in (4,9,16,25)]
variants={'V1 ±{2..13}':(C13,False,False,False),'V2 +Jacobi':(C13,True,False,False),'V3 V2+GF(2)':(C13,True,True,False),
          'V4 V2+kubus':(C13,True,False,True),'V5 Jacobi ±{2..30}':(C30,True,False,False),'V6 Jacobi ±{2..7}':([c for c in range(-7,8) if c not in (0,1,4,-4)],True,False,False)}
print(f"100 semipriemen p<=13, q in [2e4,3e5]. steps en werk (hash-lookups) per √n; tijd totaal")
print(f"{'variant':>20} {'|C| gem':>7} {'k/√n med':>9} {'k/√n 90%':>9} {'werk/√n med':>12} {'werk/√n 90%':>12} {'tijd':>6} {'mislukt':>7}")
for name,(C,jac,gf2,cub) in variants.items():
    ks=[];ws=[];fails=0;csz=0;t0=time.time()
    for p,q in tests:
        n=p*q; root=math.isqrt(n)
        Cn=[c for c in C if not jac or jacobi(c%n,n)==1]; csz+=len(Cn)
        k,ops=run(n,Cn,60*root,gf2,cub)
        if k is None: fails+=1
        else: ks.append(k/root); ws.append(ops/root)
    ks.sort(); ws.sort()
    print(f"{name:>20} {csz/100:7.1f} {ks[len(ks)//2]:9.2f} {ks[int(.9*len(ks))]:9.2f} {ws[len(ws)//2]:12.1f} {ws[int(.9*len(ws))]:12.1f} {time.time()-t0:5.1f}s {fails:>7}")
