import sys, math
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
from ana import *
import hlc
fn=sys.argv[1]; Ds=[int(x) for x in sys.argv[2:]]
a=load(fn)
for D in Ds:
    N=D-2; mm=D+4
    k,nm,W=hlc.mean_Kc(D,mm)
    A=summ(a,N,2); n=A['w']/2
    zs=[]; chiC=0
    for m in range(1,mm+1):
        se=math.sqrt((A['E4'][m-1]-A['E2'][m-1]**2)/n); z=(A['E2'][m-1]-k[m-1])/se; zs.append(z)
        chiC+=((A['E2'][m-1]-min(m,N))/se)**2
    chi=sum(z*z for z in zs)
    ok=chi/mm<=2 and max(abs(z) for z in zs)<=4 and chiC>=10*chi
    print(('PASS' if ok else 'FAIL')+' L7 D=%d moduli %d chars eng %d pred %d chi2/dof %.2f max|z| %.2f chi2 HL %.1f CUE %.1f'%(D,nm,A['w'],W,chi/mm,max(abs(z) for z in zs),chi,chiC))
    print('   '+' '.join('%d:%.4f/%.4f(%+.1f)'%(m+1,A['E2'][m],k[m],zs[m]) for m in range(mm)))
