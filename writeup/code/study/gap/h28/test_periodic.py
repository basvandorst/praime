# Check of the periodic-flat theorem on a toy family: N(n) = #{(x,y) in Z^2: 0<=x<=floor(n/7), 0<=y<=floor((3n+1)/5)} is a quasi-polynomial in n with period 35.
import numpy as np
def N(n): return (n//7+1)*((3*n+1)//5+1)
# verify: on each class r mod 35, N(n) is a quadratic polynomial in n (second differences constant)
ok=True
for r in range(35):
    ns=np.arange(r, r+35*12, 35); v=np.array([N(int(n)) for n in ns],dtype=object)
    d2=np.diff(v,2); ok &= all(d==d2[0] for d in d2)
print("quasi-polynomial of period 35 on every class:", ok)
