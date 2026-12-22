"""Round 189 (a): the ln-lambda coefficient of sum_{d = a mod q} S(d) e^(-d/lam) per class a mod q (q = 3, 5, 7, 15), exact 1D singular series by a multiplicative sieve to 1.2e6, lambda 3e3-3e4 (cutoff 40 lambda). Output quoted in consec/LNLAMBDA_22DEC.md."""
import numpy as np, math
D=1_200_000; C2=0.66016181584686957393
sieve=np.ones(D+1,bool); sieve[:2]=False
for i in range(2,int(D**0.5)+1):
    if sieve[i]: sieve[i*i::i]=False
pr=np.nonzero(sieve)[0]; S=np.full(D+1,2*C2); S[1::2]=0
for p in pr[1:]: S[p::p]*=(p-1)/(p-2)
ev=np.arange(2,D+1,2); S=S[ev]
for q in (3,5,7,15):
    print('classes mod %d, beta_a (ln-coefficient of Z_a = sum_{d = a mod q} S(d) e^(-d/lam) = m_a lam - beta_a ln lam + c), m_a measured at lam = 1e4..3e4:'%q)
    rows=[]
    for a in range(q):
        sel=ev%q==a; e=ev[sel]; s=S[sel]
        z=[float((s*np.exp(-e/l)).sum()) for l in (1000,3000,10000,30000)]
        # solve m, beta from the three largest: Z = m lam - beta ln lam + c  (3 unknowns, 3 equations at 1e4,3e4,1e5)
        A=np.array([[l,-math.log(l),1] for l in (3000,10000,30000)]); m,b,c=np.linalg.solve(A,np.array(z[1:]))
        rows.append((a,m,b)); 
    print('   '+'  '.join('a=%d: m %.5f beta %+.4f'%r for r in rows)+'   sum beta %.4f'%sum(r[2] for r in rows))
