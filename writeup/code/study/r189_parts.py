"""Round 189 (c): decomposition of the discrete information law into Z1, Z2 and W = <ln(S3/(S1 S2))> (cutoff 12 lambda) and the per-prime parts W_p; shows Z1 = lam - ln(lam)/2 + c, Z2 = lam^2 - lam ln lam + O(lam), ln(Z1^2/Z2) = O(1/lam), and the ln-lambda growth sitting in W_3."""
import numpy as np, theory2 as T2, json, math, sys, os
out={}
for lam in (20,30,50,70,100,140,200,300):
    G=int(12*lam)//2*2; ev=np.arange(2,G+1,2)
    S1=T2.S_many(np.stack([np.zeros_like(ev),ev],1)); w1=np.exp(-ev/lam); Z1=float((S1*w1).sum())
    A,B=np.meshgrid(ev,ev,indexing='ij'); A=A.ravel(); B=B.ravel(); m=A+B<=G; A,B=A[m],B[m]
    S3=T2.S_many(np.stack([np.zeros_like(A),A,A+B],1)); w=S3*np.exp(-(A+B)/lam); Z2=float(w.sum()); P=w/Z2
    Sa=S1[(A//2-1)]; Sb=S1[(B//2-1)]; k=S3>0
    W=float((P[k]*np.log(S3[k]/(Sa[k]*Sb[k]))).sum())
    I=W+math.log(Z1*Z1/Z2)
    # mean gap under P
    mg=float((P*(A+B)).sum())/2
    out[lam]=dict(Z1=Z1,Z2=Z2,W=W,I_nats=I,I_bits=I/math.log(2))
    print('lam %4d: Z1 - lam = %.4f (+0.5 ln lam = %.4f); (lam^2 - Z2)/lam = %.4f (/ln lam = %.4f); W = %.6f; I = %.5f bits; ln(Z1^2/Z2) = %.6f; mean gap/lam %.4f'%(lam,Z1-lam,Z1-lam+0.5*math.log(lam),(lam*lam-Z2)/lam,(lam*lam-Z2)/lam/math.log(lam),W,I/math.log(2),math.log(Z1*Z1/Z2),mg/lam), flush=True)
json.dump(out, open('/dev/null','w'), indent=1)

import numpy as np, theory2 as T2, math
PR=(3,5,7,11,13,17,19,23,29,31)
def Lp_arrays(A,B,p):
    a=A%p; b=(A+B)%p; n3=1+(a!=0)+((b!=0)&(b!=a)); na=1+(a!=0); nb=1+((B%p)!=0)
    with np.errstate(divide='ignore'): return np.log((1-n3/p)*(1-1/p)/((1-na/p)*(1-nb/p)))
def Ip(p):
    a,b=np.meshgrid(np.arange(p),np.arange(p),indexing='ij'); a=a.ravel(); b=b.ravel()   # a = g1 mod p, b = g1+g2 mod p
    n3=1+(a!=0)+((b!=0)&(b!=a)); f3=(1-n3/p)/(1-1/p)**3; k=f3>0
    na=1+(a!=0); nb=1+(((b-a)%p)!=0); L=np.log((1-n3[k]/p)*(1-1/p)/((1-na[k]/p)*(1-nb[k]/p)))
    return float((f3[k]*L).sum()/p**2)
IP={p:Ip(p) for p in PR}; print('I_p:', {p:round(v,6) for p,v in IP.items()}, 'sum p<=31: %.6f'%sum(IP.values()))
rows={}
for lam in (20,30,50,70,100,140,200,300):
    G=int(12*lam)//2*2; ev=np.arange(2,G+1,2)
    A,B=np.meshgrid(ev,ev,indexing='ij'); A=A.ravel(); B=B.ravel(); m=A+B<=G; A,B=A[m],B[m]
    S3=T2.S_many(np.stack([np.zeros_like(A),A,A+B],1)); w=S3*np.exp(-(A+B)/lam); P=w/w.sum(); k=S3>0
    r={}
    for p in PR:
        L=Lp_arrays(A,B,p); r[p]=float((P[k]*L[k]).sum())
    rows[lam]=r
    print('lam %4d: '%lam+' '.join('p%d %+.5f'%(p,lam*(r[p]-IP[p])) for p in PR), flush=True)
print('slope of lam*(W_p - I_p) in ln lam between 100 and 300 (= b_p, nats):')
for p in PR:
    b=(300*(rows[300][p]-IP[p])-100*(rows[100][p]-IP[p]))/math.log(3); b2=(300*(rows[300][p]-IP[p])-200*(rows[200][p]-IP[p]))/math.log(1.5)
    print('  p %2d: b_p %.5f (200-300: %.5f)   b_p*p^2 %.4f  b_p*p %.4f'%(p,b,b2,b*p*p,b*p))
