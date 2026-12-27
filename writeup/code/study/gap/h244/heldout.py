import json
from math import isqrt
from sympy import isprime
out={}
# (a) held-out P9: q ~ 1e6 prime = 3 mod 4, a=1, N=q
q=10**6+3
while not (isprime(q) and q%4==3): q+=1
N=q
S=sum((t*t)//q for t in range(N))
Y=((N-1)**2)//q
dual=0
for y in range(1,Y+1):
    m=q*y
    t0=isqrt(m-1)                       # #{t>=0: t^2 < m} = t0+1
    dual += N - min(N,t0+1)
X=isqrt(max(0,-1+q*Y))
out['heldout_q']=q; out['heldout_identity_ok']=(S==dual); out['heldout_Y']=Y
out['heldout_Y_eq_q_minus_2']=(Y==q-2); out['heldout_X_minus_Nm1']=X-(N-1)
out['heldout_S']=S
# (b) ladder demonstration: an actual degree-2 band piece, exact rationals via integer scaling
from fractions import Fraction as Fr
dem=[]
for Yv,x0 in ((10**10,10**5),(10**12,10**6)):
    l=int((x0**4/Yv)**(1/3.))
    # Taylor of Y/x at x0: Y/x0 - Y t/x0^2 + Y t^2/x0^3 ; keep the quadratic piece exactly
    a,qq = Yv, x0**3                    # alpha = a/qq
    b_num = -Yv*x0                      # beta = -Y/x0^2 = (-Y x0)/x0^3
    c_num = Yv*x0*x0                    # gamma = Y/x0 = Y x0^2/x0^3
    direct=sum((a*t*t + b_num*t + c_num)//qq for t in range(l))
    Yd=(a*(l-1)**2 + b_num*(l-1) + c_num)//qq - ((c_num)//qq) # height above the piece's own floor
    dem.append((Yv,l,round(a*l/qq,6),abs(Yd),direct))
out['ladder_pieces']=[(f"{y:.0e}",l,u,int(h),str(d)[:14]+'...') for y,l,u,h,d in dem]
json.dump(out,open('heldout.json','w'),indent=1,default=str)
print(json.dumps(out,indent=1,default=str))
