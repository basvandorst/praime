"""
Round 13 clean close: ENVELOPE decay exponent of the truncation error (oscillating sign -> use
max|relerr| per half-decade, the standard way to read an oscillating signal's decay).
theta_env for single and cesaro estimators of L(1,chi_{-N}).  Predict: both ~ 0.5 (=> theta=1/2, N^(1/5)).
"""
import math, statistics, random
from sympy import primerange, isprime
import gmpy2; from gmpy2 import mpz, kronecker
import cypari2; pari=cypari2.Pari()

def fdisc(N): return -N if N%4==3 else -4*N
def Lh(D):
    h=int(pari.qfbclassno(D)); return 2*math.pi*h/(2*math.sqrt(abs(D))), h

def errs(D, primes, L, idxs):
    P=1.0; cum=0.0; Dm=mpz(D); out={}
    idxset=set(idxs)
    for i,p in enumerate(primes, start=1):
        c=kronecker(Dm,p)
        if c!=0: P*=1.0/(1.0-c/p)
        cum+=P
        if i in idxset:
            out[i]=(abs(P-L)/L, abs(cum/i-L)/L)
    return out

def envelope_theta(series, which):
    # series: i -> (single,cesaro); bin i into half-decades, take MAX rel err per bin, fit.
    bins={}
    for i,v in series.items():
        key=round(math.log10(i)*2)/2.0   # half-decade bin
        e=v[which]
        if e>0: bins.setdefault(key,[]).append(e)
    pts=sorted((10**k, max(es)) for k,es in bins.items())
    pts=[(x,e) for x,e in pts if x>=3000]   # asymptotic bins only
    if len(pts)<3: return float('nan')
    xs=[math.log(x) for x,_ in pts]; ys=[math.log(e) for _,e in pts]
    n=len(xs);mx=sum(xs)/n;my=sum(ys)/n
    num=sum((xs[i]-mx)*(ys[i]-my) for i in range(n));den=sum((xs[i]-mx)**2 for i in range(n))
    return -num/den

if __name__=="__main__":
    rr=random.Random(321)
    def rp(b):
        while True:
            x=rr.getrandbits(b)|(1<<(b-1))|1
            if isprime(x): return x
    Bmax=10**7; primes=list(primerange(2,Bmax+1)); npr=len(primes)
    idxs=sorted(set(int(10**(2+0.1*j)) for j in range(0,int((math.log10(npr)-2)/0.1)+1)) | {npr})
    idxs=[i for i in idxs if 1<=i<=npr]
    Ns=[860510113795463]+[rp(b)*rp(b) for b in (18,20,24,26)]
    es=[]; ec=[]
    for i,N in enumerate(Ns):
        D=fdisc(N); L,h=Lh(D); ser=errs(D,primes,L,idxs)
        ts=envelope_theta(ser,0); tc=envelope_theta(ser,1); es.append(ts); ec.append(tc)
        print(f"N[{i}]={N} h={h}: envelope theta  single={ts:.3f}  cesaro={tc:.3f}")
    print(f"\nENSEMBLE envelope theta (asymptotic bins, {len(Ns)} N):")
    print(f"  single: mean={statistics.mean(es):.3f} +-{statistics.pstdev(es):.3f}   median={statistics.median(es):.3f}")
    print(f"  cesaro: mean={statistics.mean(ec):.3f} +-{statistics.pstdev(ec):.3f}   median={statistics.median(ec):.3f}")
    print(f"\n  [random sqrt-cancellation predicts 0.500 for both; cesaro NOT > single => no acceleration]")
    print(f"  single vs 0.5: {'~1/2' if abs(statistics.mean(es)-0.5)<0.12 else 'DEVIATES'}")
    print(f"  cesaro beats single by exponent? {'YES -> investigate' if statistics.mean(ec)>statistics.mean(es)+0.15 else 'NO'}")
