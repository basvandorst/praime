import sys
sys.dont_write_bytecode = True
from eng import *
for n in [3,4,8,12,15,16,24,40,255]:
    P = Place(n)
    zn = P.z
    one = P.wpow(zn, P.n1)
    print(n, P.k, P.e, P.f, 'z^n1==1', one == [1]+[0]*(P.f-1), 'val(1-zeta)', P.val([1,MODP-1]+[0]*(n-2)), 'val(2)', P.val([2]+[0]*(n-1)), 'val(sum all)', P.val([1]*n))
