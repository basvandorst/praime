import sys, math
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
from ana import *
import hl
args=sys.argv[1:]
pairs=[(args[i],int(args[i+1])) for i in range(0,len(args),2)]
comb_num=0; comb_den=0; comb_naive=0
for fn,D in pairs:
    a=load(fn); N=D-2; Phi=2**D-1
    A=mergecls(a,N,[0,1]); n=A['w']/2
    def pred(m):
        psi0=2**m-(D if m%D==0 else 0)
        A1=2**(m-D)*(Phi+1)/Phi if m-D>=2 else 0.0
        return -(Phi*A1+Phi-psi0-1)/((Phi-1)*2**(m/2))
    def se(m): return math.sqrt(A['E2'][m-1]/2/n)
    z=[(m,(A['Es'][m-1][0]-pred(m))/se(m)) for m in range(D,26)]
    ok1=abs(z[0][1])<=3 and abs(z[1][1])<=3
    rest=[zz for m,zz in z if m>=D+2]
    chi=sum(x*x for x in rest)/len(rest) if rest else 0
    m=D+1; v=A['Es'][m-1][0]; s=se(m)
    comb_num+=v/s**2; comb_den+=1/s**2; comb_naive+=(-2**(-m/2))/s**2
    print('D=%d chars %d: m=D %.5f pred %.5f (z %+.1f); m=D+1 %.5f pred %.5f se %.5f (z %+.1f); m>=D+2 chi2/dof %.2f (dof %d) -> (i) %s (iii) %s'%(D,A['w'],A['Es'][D-1][0],pred(D),z[0][1],v,pred(m),s,z[1][1],chi,len(rest),'ok' if ok1 else 'X','ok' if chi<=2 else 'X'))
    print('   '+' '.join('%d:%+.5f/%+.5f(%+.1f)'%(mm,A['Es'][mm-1][0],pred(mm),zz) for mm,zz in z))
cm=comb_num/comb_den; cs=1/math.sqrt(comb_den); naive=comb_naive/comb_den
print('combined m=D+1: %.5f +- %.5f ; z vs 0 = %.1f ; z vs naive trivial-zero value (%.5f) = %.1f'%(cm,cs,cm/cs,naive,(cm-naive)/cs))
