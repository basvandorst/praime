"""
Round 14: infrastructure/regulator preparation for the real field Q(sqrt N). Does it give theta>1/2,
or is it the real-field MIRROR of the closed doors (round 13 L-truncation; rounds 2-11 additive energy)?

Factoring link: the factor sits at the palindrome-center (distance R/2) of the principal CF cycle; SQUFOF
walks it in O(N^(1/4)) = O(sqrt(cycle length)). Beating N^(1/5) needs R estimated with a theta>1/2 preparation.
  Route (A) analytic: truncate L(1,chi_D), D>0  -> SAME L-truncation as round 13, expect theta=1/2.
  Route (B) non-analytic: exploit the CF/infrastructure's own 'distance' structure. Its BSGS over a cycle of
            length L costs sqrt(L); beating sqrt needs additive/difference-set structure in the step distances
            = real-field mirror of the Lehman-offset additive energy (rounds 3-7, found random -> theta=1/2).

PRE-REGISTERED PREDICTIONS:
 P14-1 (A) real-field L(1,chi_D) envelope theta = 0.5 +- 0.1 (mirror of round 13; sqrt-cancellation, D>0 too).
 P14-2 (B) regulator R scales ~ N^(1/2) in geometric mean (log R ~ 0.5 log N + noise): principal cycle length
          Theta(sqrt N) generically -> no structural shortcut shrinking the cycle below the sqrt-BSGS law.
 P14-3 (B) CF partial quotients follow Gauss-Kuzmin (max-entropy): no exploitable additive structure, so
          infrastructure BSGS is sqrt-optimal -> theta ceiling 1/2 (reachable only via the analytic R-estimate).
 P14-4 GATE: escalate only if (A) theta>=0.6 robustly, OR R generically << sqrt N (short-cycle shortcut),
          OR partial-quotient additive energy >> random (difference-set structure).
 Expected verdict: MIRROR -- theta=1/2, door (ii)-via-infrastructure closed.
"""
import math, statistics, random
from math import isqrt
from sympy import primerange, isprime
import gmpy2; from gmpy2 import mpz, kronecker
import cypari2; pari=cypari2.Pari(); pari.allocatemem(1<<30)

def fund_disc_pos(N):
    # N squarefree semiprime: fundamental real disc = N if N%4==1 else 4N
    return N if N % 4 == 1 else 4*N

def Ltrue_real(D):
    h = int(pari.qfbclassno(D)); R = float(pari.quadregulator(D))
    return 2*h*R/math.sqrt(D), h, R     # L(1,chi_D) = 2 h R / sqrt(D)

def Lenvelope_theta(D, primes, L, idxs):
    P=1.0; Dm=mpz(D); errs={}
    idxset=set(idxs)
    for i,p in enumerate(primes, start=1):
        c=kronecker(Dm,p)
        if c!=0: P*=1.0/(1.0-c/p)
        if i in idxset: errs[i]=abs(P-L)/L
    bins={}
    for i,e in errs.items():
        k=round(math.log10(i)*2)/2.0
        if e>0: bins.setdefault(k,[]).append(e)
    pts=sorted((10**k,max(es)) for k,es in bins.items() if 10**k>=3000)
    if len(pts)<3: return float('nan')
    xs=[math.log(x) for x,_ in pts]; ys=[math.log(e) for _,e in pts]
    n=len(xs);mx=sum(xs)/n;my=sum(ys)/n
    num=sum((xs[i]-mx)*(ys[i]-my) for i in range(n));den=sum((xs[i]-mx)**2 for i in range(n))
    return -num/den

def cf_period(D):
    """CF of sqrt(D): return (period length L, partial quotients list). D not a perfect square."""
    a0=isqrt(D)
    if a0*a0==D: return 0, []
    m,q,a=0,1,a0; qs=[]
    L=0
    while True:
        m=a*q-m
        q=(D-m*m)//q
        a=(a0+m)//q
        qs.append(a); L+=1
        if q==1:  # period ends (complete quotient returns; a would be 2 a0 next)
            break
        if L>5_000_000: break
    return L, qs

def gauss_kuzmin_stat(qs):
    """compare empirical P(a=k) to Gauss-Kuzmin for k=1..4; return max abs deviation."""
    n=len(qs)
    if n<50: return float('nan')
    from collections import Counter
    c=Counter(qs)
    dev=0.0
    for k in range(1,5):
        emp=c.get(k,0)/n
        gk=math.log2(1+1/(k*(k+2)))
        dev=max(dev, abs(emp-gk))
    return dev

if __name__=="__main__":
    rr=random.Random(1414)
    def rp(b):
        while True:
            x=rr.getrandbits(b)|(1<<(b-1))|1
            if isprime(x): return x

    # ---- (A) real-field L-truncation theta ----
    print("== (A) real-field L(1,chi_D) truncation theta (D>0, ground truth 2hR/sqrtD from PARI) ==")
    Bmax=10**6; primes=list(primerange(2,Bmax+1)); npr=len(primes)
    idxs=sorted(set(int(10**(2+0.1*j)) for j in range(0,int((math.log10(npr)-2)/0.1)+1)) | {npr})
    thetas=[]
    for _ in range(6):
        N=rp(18)*rp(18)
        D=fund_disc_pos(N)
        try:
            L,h,R=Ltrue_real(D)
        except Exception as e:
            print(f"  N={N} D={D}: PARI skip ({str(e)[:30]})"); continue
        th=Lenvelope_theta(D,primes,L,idxs)
        if th==th: thetas.append(th)
        print(f"  N={N} D={D} h={h} R={R:.3f} L={L:.4f}: envelope theta={th:.3f}")
    print(f"  --> (A) mean envelope theta = {statistics.mean(thetas):.3f} +- {statistics.pstdev(thetas):.3f}  [predict 0.5]")

    # ---- (B) regulator/period scaling + Gauss-Kuzmin ----
    print("\n== (B) infrastructure: regulator R, CF period L, partial-quotient randomness ==")
    print(f"  {'N':>16} {'D':>16} {'R':>10} {'logR/ (0.5 logN)':>16} {'period L':>10} {'L/sqrt(period?)':>8} {'GKdev':>7}")
    rr2=random.Random(99)
    def rp2(b):
        while True:
            x=rr2.getrandbits(b)|(1<<(b-1))|1
            if isprime(x): return x
    logratio=[]; periods=[]; Ns=[]
    for bits in (14,16,18,20,22):          # N ~ 1e8 .. 1e13, CF period feasible
        N=rp2(bits)*rp2(bits)
        D=fund_disc_pos(N)
        R=float(pari.quadregulator(D)); h=int(pari.qfbclassno(D))
        Lp,qs=cf_period(D)
        gk=gauss_kuzmin_stat(qs)
        lr=math.log(R)/(0.5*math.log(N))
        logratio.append(lr); periods.append((N,Lp)); Ns.append(N)
        print(f"  {N:>16} {D:>16} {R:>10.3f} {lr:>16.3f} {Lp:>10} {'':>8} {gk:>7.3f}")
    # period scaling exponent: log(period) ~ c log N
    xs=[math.log(N) for N,_ in periods]; ys=[math.log(Lp) for _,Lp in periods if Lp>0]
    if len(ys)==len(xs) and len(xs)>=3:
        n=len(xs);mx=sum(xs)/n;my=sum(ys)/n
        c=sum((xs[i]-mx)*(ys[i]-my) for i in range(n))/sum((xs[i]-mx)**2 for i in range(n))
        print(f"  CF period scaling: L(D) ~ N^{c:.3f}   [predict ~0.5: cycle length Theta(sqrt N), SQUFOF=sqrt(L)=N^1/4]")
    gkall=[gauss_kuzmin_stat(cf_period(fund_disc_pos(N))[1]) for N,_ in periods]
    print(f"  Gauss-Kuzmin deviation mean = {statistics.mean([g for g in gkall if g==g]):.3f}  [small => partial quotients maximally random, sqrt-BSGS optimal]")

    print("\nVERDICT (gate P14-4): see whether (A)theta>=0.6 / R<<sqrtN / GK structured; else MIRROR theta=1/2.")
