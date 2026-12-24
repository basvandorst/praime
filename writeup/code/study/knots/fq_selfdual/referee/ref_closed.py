# Referee: closed forms (Thm 3, 5, Corollary), own tau and a18, series expansions, readout/epsilon structure.
import re
from fractions import Fraction as F
from sympy import symbols, series, Rational, simplify, factor, Poly, cancel, oo
N=130
def sig(k,n): return sum(d**k for d in range(1,n+1) if n%d==0)
# tau via Ramanujan: tau(n) = (65 sigma_11 + 691 sigma_5 - 691*252 sum_{k=1}^{n-1} sigma_5(k) sigma_5(n-k)) / 756
def tau(n): return (65*sig(11,n)+691*sig(5,n)-691*252*sum(sig(5,k)*sig(5,n-k) for k in range(1,n)))//756
assert tau(2)==-24 and tau(3)==252 and tau(5)==4830 and tau(7)==-16744
# Delta coefficients via Jacobi's formula: Delta = q prod(1-q^n)^24 -> use tau above; E6 = 1 - 504 sum sigma_5 q^n ; a18 = coeff of Delta*E6
def a18(n): return tau(n) - 504*sum(sig(5,k)*tau(n-k) for k in range(1,n))
# cross-check a18 against known: a18(2) = -528, a18(3) = -4284
print('a18(2), a18(3) =', a18(2), a18(3), '(expected -528, -4284)')
q=symbols('q')
# --- Theorem 3
rows5={}
for l in open('/home/bas/praime/writeup/code/study/knots/fq_selfdual/fq_n5_numpy.log'):
    m=re.match(r'q=\s*(\d+): Pi\(5,3\)=(-?\d+) Pi\(5,4\)=(-?\d+) Pi\(5,5\)=(-?\d+) \| kernel units (-?[\d.]+) \| f = ([\d.]+)',l)
    if m: rows5[int(m.group(1))]=(int(m.group(2)),int(m.group(3)),int(m.group(4)),float(m.group(5)),float(m.group(6)))
bad=0
for p,(P3,P4,P5,kuf,ff) in rows5.items():
    t=tau(p); I=(p**5-p)//5
    f3=F(-(p*p*(p-1)*(p+1)*(3*p**4-3*p**3+3*p*p-3*p-1)+p*(p-1)*t),25)
    f5=F(-p*(p-1)*(p+1)*((p**7-3*p**6+p**5-5*p**4-p**3-6*p*p-5)-t),25)
    ku=F(P5*p,(p-1)*I*(I-1)); fstated=F((p+1)*(2*p**6-2*p**5+6*p**4-6*p**3+8*p*p-4*p+5)+p*t,(p-1)*(p*p+1)*(p**5-p-5))
    ok=(f3==P3 or p==3, P4==p*P3, f5==P5, 1+ku==fstated, abs(float(ku)-kuf)<1e-5)
    if not all(ok): bad+=1; print('Thm3 mismatch at q=%d: %s'%(p,ok))
print('Theorem 3: %d primes checked, %d mismatches (Pi(5,3) formula exempt at q=3)'%(len(rows5),bad))
# series of f(5;q)
I5=(q**5-q)/5; f5s=((q+1)*(2*q**6-2*q**5+6*q**4-6*q**3+8*q**2-4*q+5))/((q-1)*(q**2+1)*(q**5-q-5))
print('f(5;q) smooth part series:', series(f5s.subs(q,1/q),q,0,6))
print('tau coefficient B(q) ~', series((q/((q-1)*(q**2+1)*(q**5-q-5))).subs(q,1/q),q,0,9))
# Corollary n=3
I3=(q**3-q)/3; f3s=1+q*(q**2+1-I3)/((q-1)*(I3-1)); print('f(3;q) =', factor(cancel(f3s)), ' series:', series(cancel(f3s).subs(q,1/q),q,0,6))
# Theorem 5
R={}
for l in open('/home/bas/praime/writeup/code/study/knots/fq_selfdual/n7/RESULT_n7_exact.md'):
    m=re.search(r'\|\s*(\d+)\s*\|\s*(-?\d+)\s*\|',l)
    if m and int(m.group(1)) in (3,5,7,11,13,17): R.setdefault(int(m.group(1)),int(m.group(2)))
print('Pi(7,7) values read from RESULT_n7_exact.md:', R)
known77={3:11760,5:-49749840,7:-7754074848,11:-5635545513840,13:-61500562783920,17:-2831638617471168}
for p,v in known77.items():
    t=tau(p); a=a18(p); P=F(-p**14+3*p**13+4*p**11-2*p**10+4*p**8+p**7-p**5-p**4-7*p+(p**6-p**4)*t+2*p*(p*p-1)*a,49)
    I7=(p**7-p)//7; ku=F(v*p,(p-1)*I7*(I7-1)); fst=F(2*p**11+6*p**9-2*p**8+6*p**7+2*p**5+7*p**4+p**3+6*p*p+p+7+p**4*t+2*p*a,(p-1)*(p*p-p+1)*(p*p+p+1)*(p**7-p-7))
    print('Thm5 q=%d: Pi formula %s, f formula %s'%(p, P==v, 1+ku==fst))
f7s=(2*q**11+6*q**9-2*q**8+6*q**7+2*q**5+7*q**4+q**3+6*q**2+q+7)/((q-1)*(q**2-q+1)*(q**2+q+1)*(q**7-q-7))
print('f(7;q) smooth series:', series(f7s.subs(q,1/q),q,0,6))
print('tau coeff n=7 ~', series((q**4/((q-1)*(q**2-q+1)*(q**2+q+1)*(q**7-q-7))).subs(q,1/q),q,0,10))
print('a18 coeff n=7 ~', series((2*q/((q-1)*(q**2-q+1)*(q**2+q+1)*(q**7-q-7))).subs(q,1/q),q,0,13))
# Deligne sizes: |tau| <= 2 q^5.5, |a18| <= 2 q^8.5 -> absolute orders of the modular terms
print('absolute order of modular terms: n=5: tau*B ~ 2 q^(5.5-7) = q^-1.5 ; n=7: tau q^-8 ~ q^-2.5, a18 2q^-11 ~ q^-2.5')
# readout: epsilon_4 for n=5 from Theorem 3: Pi(5,4) = q Pi(5,3); #g_4 = (q-1) q^3; eps_4 = Pi(5,4)/(#g_4 I_5)
eps4=(q*(-(q*q*(q-1)*(q+1)*(3*q**4-3*q**3+3*q*q-3*q-1))/25))/((q-1)*q**3*I5)
print('eps_4(n=5) smooth part series in 1/q:', series(cancel(eps4).subs(q,1/q),q,0,4), ' (KS value -3/5)')
