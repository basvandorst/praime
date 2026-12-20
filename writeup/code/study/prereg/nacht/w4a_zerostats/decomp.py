import sys, math
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
import hl, wcue
from ana import Fpair
for D in (10,12):
    N=D-2; Phi=2**D-1; mm=25
    full,_=hl.mean_K(D,mm)
    def var(S2mode,ODmode):
        out=[]
        for m in range(1,mm+1):
            psi0=2**m
            S2=sum(e*e*hl.npi(e) for e in range(1,m+1) if m%e==0) if S2mode=='true' else m*2**m
            j=m-D
            if ODmode=='cramer':
                OD=2**m*(2**max(m-D,0)-1) if m>D else 0
                A1=2**j if j>=1 else 0
            elif ODmode=='hl':
                OD=None
            else:
                OD=0;A1=0
            if ODmode=='hl':
                out.append(full[m-1]+( (Phi*(S2-sum(e*e*hl.npi(e) for e in range(1,m+1) if m%e==0)))/((Phi-1)*2**m) )); continue
            out.append((Phi*(S2+OD+2*A1+1)-(psi0+1)**2)/((Phi-1)*2**m))
        return out
    _,_,kw=wcue.wcue(N,M=128)
    V={'CUE':[min(m,N) for m in range(1,mm+1)],'WCUE (trivial zero charge)':list(kw)+[N]*(mm-len(kw)),
       'arith, Cramer pairs (S=1), no prime powers':var('cramer_pp','cramer'),
       'arith, Cramer pairs (S=1), true prime powers':var('true','cramer'),
       'arith, HL pairs, no prime powers':var('mm','hl'),
       'arith, HL pairs, true prime powers (=L2)':full}
    print('D',D,'N',N)
    for k,K in V.items():
        f=Fpair(K,N,0.3/N); p=(N-1)/2*Fpair(K,N,0.4/N)
        print('  %-48s F(0.3/N) %.5f  P_NN(s<0.4) %.4f  K(D-1..D+3) %s'%(k,f,p,' '.join('%.2f'%K[m-1] for m in range(D-1,D+4))))
