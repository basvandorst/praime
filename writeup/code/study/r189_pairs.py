"""Round 189 (b): 2D checks with cutoff 16 lambda: ln-slopes of lam * (P(g1 = 0 mod q) - pi), of the joint zero class, and of W_p = <L_p> against the rule (marginal -(1/2 - m0/2), joint 2 pi(0,0) eps(0), W_p slope = I_p)."""
import numpy as np, theory2 as T2, math
def Lp_arrays(A,B,p):
    a=A%p; b=(A+B)%p; n3=1+(a!=0)+((b!=0)&(b!=a)); na=1+(a!=0); nb=1+((B%p)!=0)
    with np.errstate(divide='ignore'): return np.log((1-n3/p)*(1-1/p)/((1-na/p)*(1-nb/p)))
IP={3:math.log(2)/4, 5:0.009772, 7:0.002644}
res={}
for lam in (40,80,160):
    G=16*lam; ev=np.arange(2,G+1,2)
    A,B=np.meshgrid(ev,ev,indexing='ij'); A=A.ravel(); B=B.ravel(); m=A+B<=G; A,B=A[m],B[m]
    S3=T2.S_many(np.stack([np.zeros_like(A),A,A+B],1)); w=S3*np.exp(-(A+B)/lam); P=w/w.sum(); k=S3>0
    r={}
    for q in (3,5,7):
        r[q]={'g1':float(P[A%q==0].sum()),'both':float(P[(A%q==0)&(B%q==0)].sum()),'W':float((P[k]*Lp_arrays(A,B,q)[k]).sum())}
    res[lam]=r; print('lam',lam,'done',flush=True)
for q in (3,5,7):
    m0=1/(q-1); pi_both=None
    a,b=np.meshgrid(np.arange(q),np.arange(q),indexing='ij'); a=a.ravel(); b=b.ravel()
    n3=1+(a!=0)+((b!=0)&(b!=a)); f3=(1-n3/q)/(1-1/q)**3; f3=f3/f3.sum(); pi_both=float(f3[(a==0)&(((b-a)%q)==0)].sum())
    eps0=-(1/(2*m0)-0.5)
    print('mod %d: pi(g1=0) %.5f (rule slope %.4f), pi(both) %.5f (rule slope %.4f), I_p %.6f (rule slope = I_p)'%(q,m0,m0*eps0,pi_both,2*pi_both*eps0,IP[q]))
    for l1,l2 in ((40,80),(80,160)):
        s=lambda key,pi: (l2*(res[l2][q][key]-pi)-l1*(res[l1][q][key]-pi))/math.log(l2/l1)
        print('   %d-%d: slope g1=0 %+.4f  both %+.4f  W_p %+.5f'%(l1,l2,s('g1',m0),s('both',pi_both),s('W',IP[q])))
