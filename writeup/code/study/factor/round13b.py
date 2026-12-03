"""
Round 13 ESCALATION (gate tripped: cesaro theta=0.69, converges to L).
Question: is the Cesaro-accelerated class-number Euler product a ROBUST theta>1/2 preparation
(=> N^(1/6) via the theta law), or does it regress to theta=1/2 with more N and larger B?

Pre-registered (escalation): I predict cesaro theta -> 1/2 as B grows (the running mean of a convergent
oscillating sequence still carries the B^(-1/2) prime-sum fluctuation; round-13 N0's B^(-1) was a fluke).
If instead the LOCAL exponent stays >= 0.8 across decades for most N => REAL acceleration, escalate to N^(1/6).

Exact ground truth L = 2*pi*h/(w*sqrt|D|). Fast chi via gmpy2.kronecker. Local exponent at B:
   loc(B) = log( relerr(B) / relerr(2B) ) / log 2.
"""
import math, statistics
from sympy import primerange
import gmpy2
from gmpy2 import mpz, kronecker
import cypari2
pari = cypari2.Pari()

def fdisc(N): return -N if N%4==3 else -4*N
def Lh(D):
    h=int(pari.qfbclassno(D)); return 2*math.pi*h/(2*math.sqrt(abs(D))), h

def curves(D, primes, L):
    """single P and cesaro running-mean error, recorded at log-spaced prime INDICES i (=X, the cost).
       Returns dict X(=i) -> (single_relerr, cesaro_relerr)."""
    P=1.0; cum=0.0; out={}
    Dm=mpz(D)
    npr=len(primes)
    checkI=set()
    b=1000
    while b<=npr:
        checkI.add(b); checkI.add(2*b); checkI.add(5*b); b*=2
    checkI.add(npr)
    for i,p in enumerate(primes, start=1):
        c=kronecker(Dm, p)
        if c!=0: P*= 1.0/(1.0-c/p)
        cum+=P
        if i in checkI:
            mean=cum/i
            out[i]=(abs(P-L)/L, abs(mean-L)/L)
    return out

def local_exps(series):
    """series: dict B->err. return list of (B, local exponent to 2B) where available."""
    Bs=sorted(series); res=[]
    for B in Bs:
        if 2*B in series and series[2*B]>0 and series[B]>0:
            res.append((B, math.log(series[B]/series[2*B])/math.log(2)))
    return res

def tail_theta(series):
    Bs=sorted(series); pts=[(B,series[B]) for B in Bs if series[B]>0 and B>=10**5]
    if len(pts)<3: pts=[(B,series[B]) for B in Bs if series[B]>0]
    xs=[math.log(b) for b,_ in pts]; ys=[math.log(e) for _,e in pts]
    n=len(xs);mx=sum(xs)/n;my=sum(ys)/n
    num=sum((xs[i]-mx)*(ys[i]-my) for i in range(n));den=sum((xs[i]-mx)**2 for i in range(n))
    return -num/den

if __name__=="__main__":
    import random
    from sympy import isprime
    rr=random.Random(77)
    def rp(bits):
        while True:
            x=rr.getrandbits(bits)|(1<<(bits-1))|1
            if isprime(x): return x
    Bmax=10**7
    primes=list(primerange(2,Bmax+1))
    print(f"pi(Bmax)={len(primes)}  Bmax={Bmax:.0e}\n")
    Ns=[860510113795463]+[rp(b)*rp(b) for b in (18,18,22,22,26,26,28)]
    sing=[]; ces=[]; loctrend={B:[] for B in (10000,40000,160000,320000)}
    for i,N in enumerate(Ns):
        D=fdisc(N); L,h=Lh(D)
        ser=curves(D,primes,L)
        single={B:v[0] for B,v in ser.items()}
        cesaro={B:v[1] for B,v in ser.items()}
        ts=tail_theta(single); tc=tail_theta(cesaro); sing.append(ts); ces.append(tc)
        le=dict(local_exps(cesaro))
        print(f"N[{i}]={N}  h={h}: single_theta={ts:.3f}  cesaro_theta={tc:.3f}  "
              f"cesaro_local@[1e4,4e4,1.6e5,3.2e5]="
              f"{[round(le.get(B,float('nan')),2) for B in (10000,40000,160000,320000)]}")
        for B in loctrend:
            if B in le: loctrend[B].append(le[B])
    print(f"\n=== ensemble ({len(Ns)} N) ===")
    print(f"  single theta: median={statistics.median(sing):.3f}  mean={statistics.mean(sing):.3f} +-{statistics.pstdev(sing):.3f}")
    print(f"  cesaro theta: median={statistics.median(ces):.3f}  mean={statistics.mean(ces):.3f} +-{statistics.pstdev(ces):.3f}")
    print("  cesaro LOCAL exponent by B (regression to 0.5 = artifact; stays ~1.0 = real B^-1):")
    for B in sorted(loctrend):
        v=loctrend[B]
        if v: print(f"    B={B:>9}: median loc={statistics.median(v):+.2f}  mean={statistics.mean(v):+.2f} (n={len(v)})")
    mc=statistics.median(ces)
    print(f"\nVERDICT: {'REAL candidate theta>1/2 -> ESCALATE to N^(1/6)!' if mc>=0.8 and statistics.median(loctrend[320000])>=0.8 else 'cesaro regresses toward 1/2 -> artifact (running-mean trivial 1/B bias + B^-1/2 fluctuation); NO theta>1/2'}")
