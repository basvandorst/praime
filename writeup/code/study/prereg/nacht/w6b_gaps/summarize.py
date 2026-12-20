import math
from laws import *
for l in open('pred/mobius_counts.txt'):
    n,cnt=map(int,l.split()); rho=cnt/2**n
    print('== n=%d count=%d rho=%.8f'%(n,cnt,rho))
    print('A1 V_al/(H rho):',' '.join('k%d:%.5f'%(k,V_al(n,cnt,k)/(2**k*rho)) for k in range(3,n-9)))
    print('A2 V_sl/(H rho):',' '.join('H%d:%.5f'%(H,V_sl(n,cnt,H)/(H*rho)) for H in HS))
    print('A3 (V_sl-V_al)/(H rho^2):',' '.join('k%d:%.4f'%(k,(V_sl(n,cnt,2**k)-V_al(n,cnt,k))/(2**k*rho*rho)) for k in CARRY_KS if k<=n-10))
    for D in (10,11,8,1):
        m=parse('pred/m%d_D%d.txt'%(n,D)); c1,v=corr(m)
        c2=corr2(m) if D!=1 else float('nan')
        h=m['hist']; ng=m['ng']
        def q(P):
            for G in sorted(h,reverse=True):
                E=tail(h,G)
                if 1-math.exp(-E)>=P: return G
        print('D%d gapvar %.3f corr1 %.5f corr2 %.5f maxgap q0.005>=%s median %s q0.995 %s'%(D,v,c1,c2,q(0.995),q(0.5),q(0.005)))
        if D!=1:
            sm=[]
            for key,K in (('t2',2),('t4',4),('t8',8),('tq',3)):
                e=m[key]; sm.append('%s same %.5f'%(key,sum(e[i*K+i] for i in range(K))/sum(e)))
            print('   ',' '.join(sm))
            W=wmodel('pred/m%d_D%d.txt'%(n,D))
            print('    shape',' '.join('H%d skew %.4f exkurt %.4f'%((H,)+shape(*W[H])) for H in SHAPE_HS))
