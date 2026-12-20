import sys,math
from gapcmp import parse
d=parse(sys.argv[1]);
for mf in sys.argv[2:]:
    m=parse(mf)
    for key,K in (('t2',2),('t4',4),('t8',8),('tq',3)):
        o=d[key];e=m[key];so=sum(o);se=sum(e)
        z=[(x-y*so/se)/math.sqrt(y*so/se) if y>0 else 0 for x,y in zip(o,e)]
        chi=sum(v*v for v in z)
        # same-class rate
        same_o=sum(o[i*K+i] for i in range(K))/so; same_e=sum(e[i*K+i] for i in range(K))/se
        # uniform-independent baseline: row/col marginals product
        rows=[sum(o[i*K:(i+1)*K]) for i in range(K)]
        same_ind=sum(rows[i]**2 for i in range(K))/so**2
        print(mf,key,'chi2 %.1f/%d maxz %.1f same: data %.5f model %.5f indep %.5f'%(chi,K*K,max(abs(v) for v in z),same_o,same_e,same_ind))
