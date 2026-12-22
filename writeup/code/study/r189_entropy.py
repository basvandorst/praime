"""Round 189 (d): the exact 1D gap entropy of the discrete law at large lambda against ln lam + 1 - K, with the pieces ln Z, <d>/lam and K - <ln S>; and (e) the transition of the per-prime logarithmic reduction as p approaches lambda."""
import numpy as np, math
D=1_200_000; C2=0.66016181584686957393
sieve=np.ones(D+1,bool); sieve[:2]=False
for i in range(2,int(D**0.5)+1):
    if sieve[i]: sieve[i*i::i]=False
pr=np.nonzero(sieve)[0]; S=np.full(D+1,2*C2); S[1::2]=0
for p in pr[1:]: S[p::p]*=(p-1)/(p-2)
ev=np.arange(2,D+1,2); S=S[ev]
K=math.log(2*C2)+sum(math.log((p-1)/(p-2))/(p-1) for p in pr[1:])   # round 57's constant, truncated at D (tail ~ 1/(D ln D))
print('K = %.6f (round 57: 0.762747)'%K)
def T(x):  # the predicted ln-coefficient sum, cut at primes <= x
    return 0.5*sum(((p-2)/(p-1))*math.log((p-1)/(p-2)) for p in pr[1:] if p<=x)
rows=[]
for lam in (100,300,1000,3000,10000,30000):
    w=S*np.exp(-ev/lam); Z=w.sum(); P=w/Z; k=P>0
    H=float(-(P[k]*np.log(P[k])).sum()); lnS=float((P[k]*np.log(S[k])).sum()); md=float((P*ev).sum())
    excess=H-(math.log(lam)+1-K)
    print('lam %6d: H - (ln lam + 1 - K) = %+.6f; lam*that = %+.4f; parts: ln Z - ln lam = %+.5f, <d>/lam - 1 = %+.5f, -(<ln S> + K) = %+.5f; lam*(-(<ln S>+K))/ln lam = %.4f; T(lam) = %.4f, T(lam/4) = %.4f'%(lam,excess,lam*excess,math.log(Z)-math.log(lam),md/lam-1,-(lnS+K),lam*(-(lnS+K))/math.log(lam),T(lam),T(lam/4)))

import numpy as np, math
D=1_200_000; C2=0.66016181584686957393
sieve=np.ones(D+1,bool); sieve[:2]=False
for i in range(2,int(D**0.5)+1):
    if sieve[i]: sieve[i*i::i]=False
pr=np.nonzero(sieve)[0]; S=np.full(D+1,2*C2); S[1::2]=0
for p in pr[1:]: S[p::p]*=(p-1)/(p-2)
ev=np.arange(2,D+1,2); S=S[ev]
for lam in (3000,30000):
    w=S*np.exp(-ev/lam); Z=w.sum()
    print('lambda %d: per prime p, the reduction r_p = lam * (P_inf(0 mod p) - P_lam(0 mod p)) / ln lam, rule (1/2)(p-2)/(p-1); printed as ratio to the rule'%lam)
    out=[]
    for p in [3,5,7,11,13,17,23,31,47,67,97,151,211,307,401,503,701,1009,1511,2003,3001,5003,7001,10007]:
        if p>D: break
        P0=float(w[ev%p==0].sum())/Z; r=lam*(1/(p-1)-P0)/math.log(lam); rule=0.5*(p-2)/(p-1)
        out.append('p=%d: %.3f (p/lam=%.4f)'%(p,r/rule,p/lam))
    print('   '+'  '.join(out))
