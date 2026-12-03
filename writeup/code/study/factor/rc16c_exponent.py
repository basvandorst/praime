"""
RC16c: the exponent attack. Smooth-density is set by the SIZE Y of tested numbers: p_smooth = rho(ln Y/ln B).
Measure, at fixed N and B, the geometric-mean |Y| and empirical smooth-density for:
  CONTROL  random integers of a chosen size Y  (must match rho(u) -> validates measurement)
  QS       (a x + b)^2 - N  values            (|Y| ~ M*sqrt(N/2), L[1/2])
  NEARSQ   s_k = round(sqrt(4kN))^2 - 4kN      (round-12 family; relation m^2==s_k mod N)
The question: does any cheap family beat rho at its own size, or give u < u_QS cheaply?
"""
import math, random, time
from math import isqrt, gcd
import sys
sys.path.insert(0,'.')
from measure import build_rho_grid, rho_lookup
from siqs import params, legendre, tonelli, modinv, primes_upto, randprime

def smooth_cofactor(val, primes):
    val=abs(val)
    if val==0: return False
    for p in primes:
        if val%p==0:
            while val%p==0: val//=p
        if val==1: return True
    return val==1

def measure_family(name, values, B, primes, rhogrid):
    """values: iterable of integers tested for B-smoothness. Report geomean|Y|, u, emp density, rho(u)."""
    lnB=math.log(B); logs=[]; smooth=0; n=0
    for v in values:
        a=abs(v)
        if a<2: continue
        logs.append(math.log(a)); n+=1
        if smooth_cofactor(a, primes): smooth+=1
    if n==0:
        print(f"  {name:10s}: no values"); return
    mean_ln=sum(logs)/n; u=mean_ln/lnB
    gY=math.exp(mean_ln)
    p_emp=smooth/n
    rho=rho_lookup(rhogrid,u)
    ratio=p_emp/rho if rho>0 else float('inf')
    print(f"  {name:10s}: n={n:6d}  geomean|Y|~2^{math.log2(gY):5.1f}  u={u:5.2f}  "
          f"emp_dens={p_emp:.3e}  rho(u)={rho:.3e}  emp/rho={ratio:5.2f}")
    return (u, p_emp, rho, ratio)

if __name__=="__main__":
    rng=random.Random(1234)
    bits=30                      # 60-bit N
    p=randprime(bits,rng); q=randprime(bits,rng); N=p*q
    B,M,s=params(N)
    primes=[pp for pp in primes_upto(B)]        # ALL primes <=B for an honest smoothness test
    rhogrid=build_rho_grid(umax=16.0)
    print(f"N={N} ({N.bit_length()}-bit)  B={B}  |primes<=B|={len(primes)}  M={M}")
    print(f"sqrt(N)~2^{math.log2(isqrt(N)):.1f}\n")

    NS=20000   # samples per family

    # CONTROL: random integers of size ~ sqrt(N) (same ballpark as QS) -> must sit on rho curve
    ctrl=[rng.randrange(isqrt(N)//2, isqrt(N)*2) for _ in range(NS)]
    measure_family("CONTROL", ctrl, B, primes, rhogrid)

    # QS: one SIQS polynomial, scan x, record g(x)=Q/a values (the numbers QS actually tests)
    fb=[]; tr=[]
    for pp in primes:
        if pp==2: continue
        if legendre(N,pp)==1: fb.append(pp); tr.append(tonelli(N,pp))
    target_a=max(1,isqrt(2*N)//M); per=target_a**(1.0/s)
    pool=[i for i in range(len(fb)) if per/3<=fb[i]<=per*3]
    if len(pool)<s:
        center=min(range(len(fb)), key=lambda i: abs(math.log(max(fb[i],2))-math.log(per)))
        pool=list(range(max(0,center-40),min(len(fb),center+40)))
    aidx=rng.sample(pool,min(s,len(pool))); a=1
    for i in aidx: a*=fb[i]
    Bv=[]
    for i in aidx:
        qq=fb[i]; aq=a//qq; gm=(tr[i]*modinv(aq%qq,qq))%qq
        if gm>qq//2: gm=qq-gm
        Bv.append(aq*gm)
    b=sum(Bv)%a; c=(b*b-N)//a
    xs=rng.sample(range(-M,M), min(NS,2*M))
    qsvals=[a*x*x+2*b*x+c for x in xs]
    measure_family("QS(g=Q/a)", qsvals, B, primes, rhogrid)
    # also the FULL Q=(ax+b)^2-N (size ~N) for contrast: QS wins by dividing out a
    measure_family("QS(Q full)", [a*v for v in qsvals], B, primes, rhogrid)

    # NEARSQ: round-12 family s_k = m^2 - 4kN
    nsvals=[]
    for k in range(1, NS+1):
        fkN=4*k*N; m=isqrt(fkN)
        # nearest square: compare m^2 and (m+1)^2
        s1=m*m-fkN; s2=(m+1)*(m+1)-fkN
        sk = s1 if abs(s1)<=abs(s2) else s2
        nsvals.append(sk)
    measure_family("NEARSQ", nsvals, B, primes, rhogrid)
    # how many near-square s_k are 'small' (<sqrt(N))? the resonances
    sq=isqrt(N); small=sum(1 for v in nsvals if abs(v)<sq)
    print(f"\n  NEARSQ |s_k| distribution: {small}/{len(nsvals)} have |s_k|<sqrt(N); "
          f"min|s_k|=2^{math.log2(max(1,min(abs(v) for v in nsvals))):.1f}  "
          f"median|s_k|~2^{math.log2(sorted(abs(v) for v in nsvals)[len(nsvals)//2]):.1f}")
    print("\nGATE: any family with emp/rho>>1 at its size, or usable u<u_QS cheaply? else WALL confirmed.")
