import sys, math; sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w2a_twinlag')
from predict import *
mods=load('z12.txt')+load('z13.txt')
SIG_MODEL={1:0.0059,2:0.0030,3:0.0031}
B2={1:-1.728,2:-1.185,3:-0.776}
for (a,b) in [(26,27),(25,27),(24,27)]:
    m=b-a; p,T=pred(mods,a,b); pa,Ta=pred(mods,a,b,'a/2')
    ssamp=(1-p*p)/math.sqrt(2**(a-2)-1); sv=abs(p)*0.5*(0.007/V(27))
    tol=3*math.sqrt(SIG_MODEL[m]**2+ssamp**2+sv**2)
    b1=-2**(-m/2)/(a/2-2); b2=B2[m]/(a+0.5)
    print('| (%d,%d) | %d | %.4f | %.4f | [%.4f, %.4f] | %.4f (T=%.1f) | %.4f | %.4f |'%(a,b,m,p,tol,p-tol,p+tol,pa,Ta,b1,b2))
pd=perdeg(mods,26,27); print('per-degree Z_D(26,27):',' '.join('%d:%.4e'%(D,pd[D]) for D in sorted(pd)))
for (a,b) in [(25,26),(24,26),(23,26)]:
    p,T=pred(mods,a,b); print('retro (%d,%d) %.4f'%(a,b,p))
