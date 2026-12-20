import sys, zpred, longrun as L
from fractions import Fraction as Fr
def kappa(fn,ksr,s2=None):
    w=open(fn).read().split(); d={w[i]:w[i+1] for i in range(0,len(w)-1,2)}
    n=int(d['n']); I=int(d['I']); sumA2=(int(d['sumA2_hi'])<<64)+int(d['sumA2_lo'])
    q=2**n; N=2**(n-2); nadm=N-1
    base=Fr(I*I,q); S2=Fr(s2 if s2 is not None else L.sumS2(n))
    sumSA=base*S2*(1+Fr(ksr)/q)
    E2=sumA2-2*base*sumSA+base*base*S2
    return n,I,float(E2/(nadm*base))
if __name__=='__main__':
    print("n=28 with ksr_zero 1.9584038316, exact sumS2:",kappa('test/w4_28.txt',1.9584038316,1.121286238737982560964607085156e+09),"(measured kappa(28) 2.7015185230)")
    print("n=28 with ksr_meas 1.957343, exact sumS2:",kappa('test/w4_28.txt',1.957346139169764676932520289459,1.121286238737982560964607085156e+09))
    print("n=28 with ksr_zero, asymptotic sumS2:",kappa('test/w4_28.txt',1.9584038316))
