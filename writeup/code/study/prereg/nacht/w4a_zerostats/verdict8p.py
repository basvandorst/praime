import sys, math
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
from ana import *
import l8p
args=sys.argv[1:]
for i in range(0,len(args),2):
    fn=args[i]; D=int(args[i+1]); a=load(fn); N=D-2
    A=mergecls(a,N,[0,1]); n=A['w']/2; p=l8p.pred8p(D)
    zs=[(m,A['Es'][m-1][0],p[m],(A['Es'][m-1][0]-p[m])/math.sqrt(A['E2'][m-1]/2/n)) for m in range(D+2,26)]
    chi=sum(z*z for *_,z in zs)/len(zs); mz=max(abs(z) for *_,z in zs)
    print(('PASS' if chi<=2 and mz<=4 else 'FAIL')+" L8' D=%d chi2/dof %.2f max|z| %.2f"%(D,chi,mz))
    print('   '+' '.join('%d:%+.5f/%+.5f(%+.1f)'%(m,v,q,z) for m,v,q,z in zs))
