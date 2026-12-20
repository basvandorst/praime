import numpy as np, math, time
t=time.time()
N=3_000_000
tau=np.zeros(N+1,dtype=np.int32); sig=np.zeros(N+1,dtype=np.int64)
for k in range(1,N+1):
    tau[k::k]+=1; sig[k::k]+=k
# sigma(x) can exceed N: compute tau(sigma(x)) via trial division for the few x where needed
from sympy import divisor_count, divisor_sigma
x=np.arange(1,N+1)
sx=sig[1:]; tx=tau[1:]
# sigma(tau(x)) for tau<=N
stx=sig[tx]
# tau(sigma(x)) where sigma<=N use table, else sympy
small=sx<=N
rhs=np.zeros(N,dtype=np.int64)
rhs[small]=tau[sx[small]]*stx[small]
idx=np.nonzero(~small)[0]
for i in idx:
    rhs[i]=int(divisor_count(int(sx[i])))*int(stx[i])
roots=x[rhs==x]
print('roots <=',N,':',roots.tolist(),'time',round(time.time()-t,1))
# explicit bound: tau(y) <= y^(1.5379 ln2 / lnln y) for y>=3 (Nicolas-Robin), sigma(y)/y <= e^gamma lnln y + 0.6483/lnln y for y>=3 (Robin unconditional)
g=0.5772156649
def tau_b(y): return y**(1.5379*math.log(2)/math.log(math.log(y)))
def ab_b(y): return math.exp(g)*math.log(math.log(y))+0.6483/math.log(math.log(y))
def rhs_b(xv):
    S=xv*ab_b(xv)          # sigma(x) <= S
    T=tau_b(xv)            # tau(x) <= T
    return tau_b(S)*T*ab_b(T)
for e in [6,7,8,9,10,12,15,20,30,50,100]:
    xv=10.0**e; print('x=1e%d  bound/x = %.4g'%(e,rhs_b(xv)/xv))
# find crossing
lo=10.0**5
xv=lo
while rhs_b(xv)>=xv: xv*=1.05
print('bound < x from about x =',"%.3g"%xv,'(then check monotone decrease of bound/x beyond)')
