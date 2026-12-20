from sympy import factorint
from math import prod
blocks=[2,3,7**2,17,37,  3,31,3137]
def sig3(pe):
    (p,e),=factorint(pe).items(); return sum(p**(3*i) for i in range(e+1))
fy={}
for b in blocks:
    s=sig3(b); print(b,s,factorint(s))
    for p,e in factorint(s).items(): fy[p]=fy.get(p,0)+e
print('y factorization',fy,'divisor count',prod(e+1 for e in fy.values()))
