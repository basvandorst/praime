import mpmath as mp
mp.mp.dps=40
def Psi(p): return mp.cos(2*mp.pi*(p*p-p-mp.mpf(1)/16))/mp.cos(2*mp.pi*p)
def C2(p): return mp.diff(Psi,p,2)/(64*mp.pi**2)+mp.diff(Psi,p,6)/(18432*mp.pi**4)
def C1(p): return -mp.diff(Psi,p,3)/(96*mp.pi**2)
def fitc(f,deg,parity):
    N=60;zs=[mp.cos(mp.pi*(k+0.5)/N)*0.999999 for k in range(N)]
    pows=[i for i in range(deg+1) if i%2==parity]
    A=mp.matrix(N,len(pows));b=mp.matrix(N,1)
    for r,z in enumerate(zs):
        b[r]=f((z+1)/2)
        for c,i in enumerate(pows):A[r,c]=z**i
    x=mp.lu_solve(A.T*A,A.T*b) if False else mp.qr_solve(A,b)[0]
    return pows,[x[i] for i in range(len(pows))]
for name,f,par in [('C1',C1,1),('C2',C2,0)]:
    pows,cs=fitc(f,27,par)
    print(name,[float(c) for c in cs])
    err=max(abs(sum(c*z**i for i,c in zip(pows,cs))-f((z+1)/2)) for z in [mp.mpf(k)/37-1 for k in range(75)] if abs(mp.cos(mp.pi*(z+1)/2))>1e-6)
    print(name,'max fit error',float(err))
