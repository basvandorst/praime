import sys, math
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
from ana import *
import hl, wcue
s=load('/home/bas/tien-experimenten/nacht/w4a_zerostats/cue300k.txt')
for D in (11,12,13,14):
    N=D-2; Phi=2**D-1
    khl,npr=hl.mean_K(D)
    _,Esw,kw=wcue.wcue(N,M=128)
    print('### D=%d N=%d primes=%d Phi=%d'%(D,N,npr,Phi))
    print('E|s1|^2 exact %.6f ; E|s1|^4 exact %.6f ; E|s1|^6 exact %.6f'%((3*Phi-9)/(2*(Phi-1)),(15*Phi-81)/(4*(Phi-1)),(93*Phi-729)/(8*(Phi-1))))
    print('E s_m exact (m=1..5): '+' '.join('%.6f'%(-2**(-m/2)+2**(m/2)/(Phi-1)) for m in range(1,6)))
    print('K_pred m=1..25: '+' '.join('%d:%.4f'%(m,khl[m-1]) for m in range(1,26)))
    print('K_CUE=min(m,N); K_WCUE m=1..25: '+' '.join('%.4f'%x for x in kw))
    for f in (0.3,0.6,1.0):
        b=round(f/N/0.005); dl=b*0.005
        print('F(delta=%d bins=%.3f, delta*N=%.3f): HL %.5f CUE %.5f WCUE %.5f'%(b,dl,dl*N,Fpair(khl,N,dl),Fpair([min(m,N) for m in range(1,26)],N,dl),Fpair(kw,N,dl)))
    for sv in (0.2,0.4,0.6):
        print('P_NN(s<%.1f): HLpair %.5f'%(sv,(N-1)/2*Fpair(khl,N,sv/N)),end='; ')
    W=summ(s,N,1); Cu=summ(s,N,0)
    print('\nCUE sim P_NN(s<0.4) %.5f WCUE sim %.5f'%(sum(Cu['nn'][:10])/sum(Cu['nn']),sum(W['nn'][:10])/sum(W['nn'])))
    hw=holestats(W,N); hc=holestats(Cu,N)
    print('hole mean (N*dist nearest zero to angle 0, clipped 2): WCUE %.4f (sd %.4f, neff %.0f) CUE %.4f'%(hw[0],hw[1],W['neff'],hc[0]))
