import gmpy2, time
from gmpy2 import mpz
F=gmpy2.fac(1477); y=F+1
t=time.time(); print(gmpy2.is_strong_prp(y,3), len(str(y)), time.time()-t)
z=F*F//2+12345|1
t=time.time(); gmpy2.is_strong_prp(z,3); print(len(str(z)), time.time()-t)
