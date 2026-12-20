import gmpy2, sys, time, math
from gmpy2 import mpz, isqrt
g=int(sys.argv[1]); K0=int(sys.argv[2]); K1=int(sys.argv[3]); B0=int(sys.argv[4]); B1=int(sys.argv[5])
SP=mpz(1)
for q in range(3,300000,2):
    if gmpy2.is_prime(q): SP*=q
t0=time.time(); cands=0; tested=0; found=[]
P=B1+10; TP=mpz(10)**(2*P)
for K in range(K0,K1):
    D=1+4*K*10**g
    if gmpy2.is_square(D): continue
    S=gmpy2.digits(isqrt(D*TP)); n0=len(S)-P
    m=max(0,int(math.floor(math.log10(math.sqrt(D)/2)))-0)
    pat='9'*m
    pos=n0+B0
    while True:
        j=S.find(pat,pos) if m>0 else pos
        if j<0 or j>=n0+B1: break
        b=j-n0
        pos=j+1
        if b<B0: continue
        if int(S[j-1])%2==0: continue
        tb=mpz(10)**b
        r=mpz(S[:n0+b])
        p=(tb+r)//2
        ok=None
        for pp in (p,p+1):
            Bv=pp*pp-K*mpz(10)**(g+2*b)-pp*tb
            if 0<=Bv<tb: ok=pp; break
        if ok is None: continue
        pp=ok; cands+=1
        if pp%2==0 or gmpy2.gcd(pp,SP)!=1: continue
        tested+=1
        if gmpy2.is_strong_prp(pp,3):
            print('PRP',g,K,b,len(str(pp)),flush=True); found.append((g,K,b))
print('done',cands,tested,round(time.time()-t0,1),found)
