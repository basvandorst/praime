"""Round 190 (theory part): the exact rescaling identity of the zero class, Z_0(q; lam) = (q-1)/(q-2) Z(lam/q) - Z_0(q; lam/q)/(q-2), and the closed forms Z = lam - 1/2 ln(2 pi lam), Z_0 = lam/(q-1) - 1/2 ln(2 pi lam) + 1/2 (q-2)/(q-1) ln q, on the exact 1D singular series to 1.2e6 (numbers quoted in consec/LNLAMBDA_22DEC.md)."""
import numpy as np, math
D=1_200_000; C2=0.66016181584686957393
sieve=np.ones(D+1,bool); sieve[:2]=False
for i in range(2,int(D**0.5)+1):
    if sieve[i]: sieve[i*i::i]=False
pr=np.nonzero(sieve)[0]; S=np.full(D+1,2*C2); S[1::2]=0
for p in pr[1:]: S[p::p]*=(p-1)/(p-2)
ev=np.arange(2,D+1,2); S=S[ev]
def Z(l,q=None): 
    sel = np.ones(len(ev),bool) if q is None else ev%q==0
    return float((S[sel]*np.exp(-ev[sel]/l)).sum())
print('recursion Z_0(q;lam) = (q-1)/(q-2) Z(lam/q) - Z_0(q;lam/q)/(q-2): max abs error over q=3,5,7,11,13 and lam=1e3,1e4,3e4:',
  max(abs(Z(l,q)-((q-1)/(q-2)*Z(l/q)-Z(l/q,q)/(q-2))) for q in (3,5,7,11,13) for l in (1e3,1e4,3e4)))
for l in (1e3,1e4,3e4):
    print('lam %g: Z - (lam - 1/2 ln(2 pi lam)) = %+.5f'%(l, Z(l)-(l-0.5*math.log(2*math.pi*l))), end=';  ')
    print('  zero-class residuals Z_0 - [lam/(q-1) - 1/2 ln(2 pi lam) + 1/2 (q-2)/(q-1) ln q]:', ' '.join('q=%d %+.5f'%(q, Z(l,q)-(l/(q-1)-0.5*math.log(2*math.pi*l)+0.5*(q-2)/(q-1)*math.log(q))) for q in (3,5,7,11,13)))
