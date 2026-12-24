# Referee: size of modular terms at n=5,7; epsilon_6 at n=7 vs -3/7 - 2/(7q^2); d=1 kernel units.
from fractions import Fraction as F
import re
def sig(k,n): return sum(d**k for d in range(1,n+1) if n%d==0)
def tau(n): return (65*sig(11,n)+691*sig(5,n)-691*252*sum(sig(5,k)*sig(5,n-k) for k in range(1,n)))//756
for q in (3,5,7,11):
    I=(q**5-q)//5; t=tau(q)
    f=F((q+1)*(2*q**6-2*q**5+6*q**4-6*q**3+8*q*q-4*q+5)+q*t,(q-1)*(q*q+1)*(q**5-q-5))
    smooth=F((q+1)*(2*q**6-2*q**5+6*q**4-6*q**3+8*q*q-4*q+5),(q-1)*(q*q+1)*(q**5-q-5))
    print('n=5 q=%2d: f=%.4f smooth=%.4f modular=%.4f  tau/q^7=%.4f  tau/q^6=%.4f'%(q,f,smooth,f-smooth,F(t,q**7),F(t,q**6)))
rows={}
for l in open('/home/bas/praime/writeup/code/study/knots/fq_selfdual/n7/pi77_exact.log'):
    m=re.match(r'q=(\d+): Pi\(7,3\) (-?\d+) True \| Pi\(7,5\) (-?\d+) True \| Pi\(7,6\) (-?\d+) True \| Pi\(7,7\) (-?\d+)',l)
    if m: rows[int(m.group(1))]=tuple(int(x) for x in m.groups()[1:])
for q,(P3,P5,P6,P7) in rows.items():
    I=(q**7-q)//7
    e6=F(P6,(q-1)*q**5*I); e5=F(P5,(q-1)*q**4*I); e3=F(P3,(q-1)*q**2*I)
    print('n=7 q=%2d: eps_3=%.5f (KS -5/7=%.5f) eps_5=%.5f (KS -3/7) eps_6=%.5f, q^2(eps_6+3/7)=%.4f (claim -2/7=%.4f), q^2(eps_5+3/7)=%.4f'%(q,e3,-5/7,e5,e6,q*q*(e6+F(3,7)),-2/7,q*q*(e5+F(3,7))))
