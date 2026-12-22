"""Round 191 (theory check): the zero-class constant c_0(q) of the exact 1D gap law against -1/2 ln(2 pi) + 1/2 <ln cond(chi)>_chi for q = 3..45 (numbers quoted in consec/CONDUCTOR_22DEC.md)."""
import numpy as np, math
from sympy import factorint, totient, divisors
D=1_200_000; C2=0.66016181584686957393
sieve=np.ones(D+1,bool); sieve[:2]=False
for i in range(2,int(D**0.5)+1):
    if sieve[i]: sieve[i*i::i]=False
pr=np.nonzero(sieve)[0]; S=np.full(D+1,2*C2); S[1::2]=0
for p in pr[1:]: S[p::p]*=(p-1)/(p-2)
ev=np.arange(2,D+1,2); S=S[ev]
c=-0.5*math.log(2*math.pi)
def nprim(f):  # number of primitive characters mod f
    return sum(mu_(f//d)*int(totient(d)) for d in divisors(f))
def mu_(n):
    f=factorint(n); return 0 if any(e>1 for e in f.values()) else (-1)**len(f)
def mean_logcond(q):
    return sum(nprim(f)*math.log(f) for f in divisors(q))/int(totient(q))
print('zero-class constant c_0(q) = Z_0 - lam/phi(q) + 1/2 ln lam, exact law at lam = 3e4 (and 1e4), against c + 1/2 <ln cond chi>_chi with c = -1/2 ln 2pi')
for q in (3,5,7,9,11,13,15,21,25,27,33,35,45):
    sel=ev%q==0; e=ev[sel]; s=S[sel]; phi=int(totient(q))
    cs=[float((s*np.exp(-e/l)).sum())-l/phi+0.5*math.log(l) for l in (1e4,3e4)]
    pred=c+0.5*mean_logcond(q)
    print('q=%2d phi=%2d: c_0 = %+.4f (%+.4f at 1e4)  prediction %+.4f  diff %+.4f   [mean log-conductor %.4f]'%(q,phi,cs[1],cs[0],pred,cs[1]-pred,mean_logcond(q)))
